// SPDX-License-Identifier: MIT
// Adding particles: spawning in shapes, and emitters.
#include "fluid_internal.h"

#include "aabb.h"
#include "body.h"
#include "core.h"
#include "physics_world.h"
#include "recording.h"
#include "shape.h"

#include <float.h>
#include <string.h>

// Liquid spawns its spawnSpacing of the solver's spacings apart, 1.09 by default, which is 0.97 of particleSpacing. A
// settled pool is that much tighter than liquid at rest on average, from its own weight: spawned at particleSpacing,
// 10 and 25 m pools sank by 3 and 5%, and spawned at 1.09 they rise by 3 and 1%. Much tighter than this holds
// pressure, which a free blob releases all at once, tearing open a void in its middle.
static float SpawnSpacing( const b2fFluid* f, int liquid )
{
	return f->liquids[liquid].def.tuning.spawnSpacing * f->spacing;
}

static bool AddParticle( b2fFluid* f, int liquid, b2fCoord x, b2fCoord y, float size, b2Vec2 velocity )
{
	if ( f->count == f->capacity && b2fGrow( f, f->count + 1 ) == false )
	{
		return false;
	}
	int i = f->count++;
	f->world->fluidChanges += 1;
	f->gridStale = true;
	b2fClearParticle( f, i );
	f->pos[i].x = x;
	f->pos[i].y = y;
	f->vx[i] = velocity.x;
	f->vy[i] = velocity.y;
	f->id[i] = f->nextParticleId++;
	f->size[i] = size;
	f->liquid[i] = (unsigned char)liquid;
	if ( ( f->porousLiquids >> liquid & 1u ) != 0 )
	{
		b2fSetWetness( f, i, f->liquids[liquid].def.wetness );
	}
	return true;
}

// With adaptive sizes, the particles a spawn adds from here on take their sizes at the start of the next step, before
// they move. Ids only grow, so every particle of this liquid from the next id on is new.
static void CoarsenFromHere( b2fFluid* f, int liquid )
{
	if ( f->liquids[liquid].def.tuning.adaptiveRatio <= 1.0f )
	{
		return;
	}
	b2fLiquidSet bit = b2fLiquidBit( liquid );
	if ( ( f->coarsenLiquids & bit ) == 0 )
	{
		f->coarsenFrom[liquid] = f->nextParticleId;
	}
	f->coarsenLiquids |= bit;
}

static bool SpawnCalled( b2LiquidId liquidId )
{
	b2World* world = b2GetWorld( liquidId.world0 );
	B2_ASSERT( world->locked == false );
	return world->locked == false;
}

// A lattice at the finest size over the shape's bounds, centred on a point near the shape, keeping the points inside
// it, edges included. The test takes points relative to that centre, in float. Every shape spawns this way. With
// adaptive sizes the new particles take their sizes, and settle into place, at the start of the next step.
typedef struct b2fSpawnShape
{
	b2ShapeType type;
	b2Circle circle;
	b2Capsule capsule;
	b2Polygon polygon;
	b2Rot rotation;
	b2Pos center;
	// Half the size of the bounds, about the centre
	float halfWidth, halfHeight;
	// An outline's corners, about the centre, and room for what a row crosses. Null for the other shapes. The spawn frees
	// them.
	b2Vec2* corners;
	struct b2fCrossing* crossings;
	int cornerCount;
} b2fSpawnShape;

static bool InsideSpawnShape( const b2fSpawnShape* s, b2Vec2 p )
{
	switch ( s->type )
	{
		case b2_circleShape:
			return b2PointInCircle( &s->circle, p );
		case b2_capsuleShape:
			return b2PointInCapsule( &s->capsule, p );
		default:
			return b2PointInPolygon( &s->polygon, b2InvRotateVector( s->rotation, p ) );
	}
}

// How far past each other an outline's lines may reach and still only touch, and how far from a line a point is still on
// it. Rounding puts apart what was drawn together.
#define B2F_OUTLINE_TOUCH ( 0.1f * B2_LINEAR_SLOP )

// Where a row of the lattice crosses a line of an outline, and whether that line goes up or down
typedef struct b2fCrossing
{
	float x;
	int turn;
} b2fCrossing;

// The outline's lines that cross height y, from left to right. Each line is taken from its lower end, so neither the
// corner the outline starts at nor its direction matters.
static int CrossOutline( const b2fSpawnShape* s, float y, b2fCrossing* crossings )
{
	int count = 0;
	b2Vec2 a = s->corners[s->cornerCount - 1];
	for ( int i = 0; i < s->cornerCount; ++i )
	{
		b2Vec2 b = s->corners[i];
		bool belowA = a.y < y, belowB = b.y < y;
		if ( belowA != belowB )
		{
			b2Vec2 low = belowA ? a : b, high = belowA ? b : a;
			b2fCrossing c = { low.x + ( y - low.y ) / ( high.y - low.y ) * ( high.x - low.x ), belowA ? 1 : -1 };
			int k = count++;
			for ( ; k > 0 && crossings[k - 1].x > c.x; --k )
			{
				crossings[k] = crossings[k - 1];
			}
			crossings[k] = c;
		}
		a = b;
	}
	return count;
}

// The parts of a row inside an outline are between its first and second crossing, its third and fourth, and so on. They
// are taken just below the row and just above it, so that a level line at the row's height is inside from either side.
typedef struct b2fOutlineRow
{
	const b2fCrossing* crossings[2];
	int counts[2];
} b2fOutlineRow;

static b2fOutlineRow CrossOutlineRow( const b2fSpawnShape* s, float y )
{
	b2fCrossing* second = s->crossings + s->cornerCount;
	return ( b2fOutlineRow ){
		.crossings = { s->crossings, second },
		.counts = { CrossOutline( s, y - B2F_OUTLINE_TOUCH, s->crossings ), CrossOutline( s, y + B2F_OUTLINE_TOUCH, second ) },
	};
}

static bool InsideOutlineRow( const b2fOutlineRow* row, float x )
{
	for ( int side = 0; side < 2; ++side )
	{
		const b2fCrossing* c = row->crossings[side];
		for ( int k = 0; k + 1 < row->counts[side] && c[k].x - B2F_OUTLINE_TOUCH <= x; k += 2 )
		{
			if ( x <= c[k + 1].x + B2F_OUTLINE_TOUCH )
			{
				return true;
			}
		}
	}
	return false;
}

// A spawn is recorded with how many particles it added, unless the world was locked and it did nothing
#define B2_REC_SPAWN( liquidId, Name, added, ... )                                                                             \
	do                                                                                                                         \
	{                                                                                                                          \
		b2World* recWorld_ = b2GetWorld( ( liquidId ).world0 );                                                               \
		if ( recWorld_->locked == false )                                                                                      \
		{                                                                                                                      \
			B2_REC_CREATE( recWorld_, Name, added, __VA_ARGS__ );                                                              \
		}                                                                                                                      \
	}                                                                                                                          \
	while ( 0 )

// New liquid wakes what is asleep within the coarsest reach of where it goes, of the liquids it pushes on; the new
// particles themselves start awake. A spawn or emitter that adds none, as into a full fluid, wakes nothing.
static void WakeAround( b2fFluid* f, int liquid, b2Pos center, float halfWidth, float halfHeight )
{
	float w = halfWidth + 2.0f * f->maxRadius, h = halfHeight + 2.0f * f->maxRadius;
	b2fWakeBox( f, f->liquidSees[liquid], center.x - w, center.y - h, center.x + w, center.y + h );
}

// The lattice of a spawn, and which of its points a shape leaves out
typedef struct b2fSpawnLattice
{
	b2fFluid* f;
	const b2fSpawnShape* s;
	const b2DynamicTree* tree;
	b2fLiquidSet liquid;
	float spacing, rowSpacing, clearance;
	int rows, columns;
	// One for each point, row by row from -rows, each from column -columns - 1 to columns; null until a shape is found
	bool* blocked;
} b2fSpawnLattice;

static size_t LatticeBytes( const b2fSpawnLattice* lattice )
{
	return (size_t)( 2 * lattice->rows + 1 ) * (size_t)( 2 * lattice->columns + 2 ) * sizeof( bool );
}

static int LatticeIndex( const b2fSpawnLattice* lattice, int row, int column )
{
	return ( row + lattice->rows ) * ( 2 * lattice->columns + 2 ) + column + lattice->columns + 1;
}

// Leaves out the points inside a shape the liquid collides with, or within the clearance of it, as the liquid's
// collision takes shapes: not sensors, nor shapes the liquid's filter and the shape's keep apart, and of a chain
// segment only its front. Only the points within the shape's broadphase bounds, grown by the clearance, are tested.
static bool BlockLattice( int proxyId, uint64_t userData, void* context )
{
	b2fSpawnLattice* lattice = context;
	b2World* world = lattice->f->world;
	const b2Shape* source = b2Array_Get( world->shapes, (int)userData );
	b2fShape shape = { 0 };
	if ( source->sensorIndex != B2_NULL_INDEX || ( b2fLiquidsCollidingWith( lattice->f, source->filter ) & lattice->liquid ) == 0 ||
		 b2fShapeOutline( source, &shape ) == false )
	{
		return true;
	}

	if ( lattice->blocked == NULL )
	{
		lattice->blocked = b2Alloc( LatticeBytes( lattice ) );
		memset( lattice->blocked, 0, LatticeBytes( lattice ) );
	}

	b2WorldTransform transform = b2GetBodyTransform( world, source->bodyId );
	b2AABB bounds = b2DynamicTree_GetProxyBounds( lattice->tree, proxyId );
	b2Pos center = lattice->s->center;
	float c = lattice->clearance;
	float x0 = (float)( bounds.lowerBound.x - center.x ) - c, x1 = (float)( bounds.upperBound.x - center.x ) + c;
	float y0 = (float)( bounds.lowerBound.y - center.y ) - c, y1 = (float)( bounds.upperBound.y - center.y ) + c;
	int row0 = (int)b2MaxFloat( (float)-lattice->rows, floorf( y0 / lattice->rowSpacing ) );
	int row1 = (int)b2MinFloat( (float)lattice->rows, ceilf( y1 / lattice->rowSpacing ) );
	for ( int row = row0; row <= row1; ++row )
	{
		float y = (float)row * lattice->rowSpacing, shift = row & 1 ? 0.5f * lattice->spacing : 0.0f;
		int column0 = (int)b2MaxFloat( (float)( -lattice->columns - 1 ), floorf( ( x0 - shift ) / lattice->spacing ) );
		int column1 = (int)b2MinFloat( (float)lattice->columns, ceilf( ( x1 - shift ) / lattice->spacing ) );
		for ( int column = column0; column <= column1; ++column )
		{
			int k = LatticeIndex( lattice, row, column );
			b2Pos p = b2OffsetPos( center, ( b2Vec2 ){ (float)column * lattice->spacing + shift, y } );
			b2Vec2 local = b2InvRotateVector( transform.q, b2SubPos( p, transform.p ) );
			float distance;
			b2Vec2 normal;
			if ( lattice->blocked[k] == false && b2fShapeDistance( &shape, local, &distance, &normal ) && distance < c )
			{
				lattice->blocked[k] = true;
			}
		}
	}
	return true;
}

// Walks the lattice of a spawn of this liquid in this shape, row by row from the bottom, up to the fluid's limit. A
// spawn passes a velocity and adds a particle at each point left in. A preview passes null and changes nothing: it
// writes the first capacity points to positions. Returns how many points there were.
static int WalkLattice( b2LiquidId liquidId, const b2fSpawnShape* s, const b2Vec2* velocity, b2Pos* positions, int capacity )
{
	b2fFluid* f;
	int liquid = b2fGetLiquid( liquidId, &f );
	if ( SpawnCalled( liquidId ) == false )
	{
		return 0;
	}

	float spacing = SpawnSpacing( f, liquid ), rowSpacing = 0.8660254f * spacing;
	int rows = (int)( s->halfHeight / rowSpacing ) + 1, columns = (int)( s->halfWidth / spacing ) + 1;
	// Points inside a solid shape, or within half a particleSpacing of one, are left out, as the liquid would push
	// particles there out at once. Liquid already there is not looked at.
	b2fSpawnLattice lattice = {
		.f = f,
		.s = s,
		.liquid = b2fLiquidBit( liquid ),
		.spacing = spacing,
		.rowSpacing = rowSpacing,
		.clearance = 0.5f * f->def.particleSpacing,
		.rows = rows,
		.columns = columns,
	};
	float w = s->halfWidth + lattice.clearance, h = s->halfHeight + lattice.clearance;
	b2AABB box = b2OffsetAABB( ( b2AABB ){ { -w, -h }, { w, h } }, s->center );
	for ( int t = 0; t < b2_bodyTypeCount; ++t )
	{
		lattice.tree = f->world->broadPhase.trees + t;
		b2DynamicTree_OverlapAABB( lattice.tree, box, B2_DEFAULT_MASK_BITS, BlockLattice, &lattice );
	}

	int count = 0, room = f->def.maxCapacity - f->count;
	bool full = false;
	for ( int row = -rows; row <= rows && full == false; ++row )
	{
		float y = (float)row * rowSpacing, shift = row & 1 ? 0.5f * spacing : 0.0f;
		b2fOutlineRow outlineRow = { 0 };
		if ( s->corners != NULL )
		{
			outlineRow = CrossOutlineRow( s, y );
		}
		for ( int column = -columns - 1; column <= columns; ++column )
		{
			b2Vec2 p = { (float)column * spacing + shift, y };
			bool blocked = lattice.blocked != NULL && lattice.blocked[LatticeIndex( &lattice, row, column )];
			if ( blocked || ( s->corners != NULL ? InsideOutlineRow( &outlineRow, p.x ) : InsideSpawnShape( s, p ) ) == false )
			{
				continue;
			}
			if ( count == room )
			{
				full = true;
				break;
			}
			b2Pos world = b2OffsetPos( s->center, p );
			if ( velocity != NULL )
			{
				if ( count == 0 )
				{
					CoarsenFromHere( f, liquid );
				}
				AddParticle( f, liquid, world.x, world.y, f->def.particleSpacing, *velocity );
			}
			else if ( count < capacity )
			{
				positions[count] = world;
			}
			count += 1;
		}
	}
	if ( velocity != NULL && count > 0 )
	{
		WakeAround( f, liquid, s->center, s->halfWidth, s->halfHeight );
	}
	b2Free( lattice.blocked, LatticeBytes( &lattice ) );
	return count;
}

static int SpawnLattice( b2LiquidId liquidId, const b2fSpawnShape* s, b2Vec2 velocity )
{
	return WalkLattice( liquidId, s, &velocity, NULL, 0 );
}

static int PreviewLattice( b2LiquidId liquidId, const b2fSpawnShape* s, b2Pos* positionArray, int capacity )
{
	return WalkLattice( liquidId, s, NULL, positionArray, positionArray != NULL ? capacity : 0 );
}

// What the spawns and previews take: finite places, and sizes under B2_HUGE, which also keeps NaN out
static bool IsSpawnBox( b2Pos lower, b2Pos upper )
{
	float width = (float)( upper.x - lower.x ), height = (float)( upper.y - lower.y );
	return b2IsValidPos( lower ) && b2IsValidPos( upper ) && 0.0f < width && width < B2_HUGE && 0.0f < height && height < B2_HUGE;
}

static bool IsSpawnRadius( float radius )
{
	return 0.0f <= radius && radius < B2_HUGE;
}

static bool IsSpawnCapsule( b2Pos center1, b2Pos center2, float radius )
{
	return b2IsValidPos( center1 ) && b2IsValidPos( center2 ) && b2Length( b2SubPos( center2, center1 ) ) < B2_HUGE &&
		   IsSpawnRadius( radius );
}

static bool IsSpawnPolygon( b2Pos origin, b2Rot rotation, const b2Polygon* polygon )
{
	if ( b2IsValidPos( origin ) == false || b2IsValidRot( rotation ) == false || polygon->count < 1 ||
		 polygon->count > B2_MAX_POLYGON_VERTICES || IsSpawnRadius( polygon->radius ) == false )
	{
		return false;
	}
	for ( int i = 0; i < polygon->count; ++i )
	{
		if ( ( b2Length( polygon->vertices[i] ) < B2_HUGE ) == false )
		{
			return false;
		}
	}
	return true;
}

static b2fSpawnShape SpawnBoxShape( b2Pos lower, b2Pos upper )
{
	float halfWidth = 0.5f * (float)( upper.x - lower.x ), halfHeight = 0.5f * (float)( upper.y - lower.y );
	return ( b2fSpawnShape ){
		.type = b2_polygonShape,
		.polygon = b2MakeBox( halfWidth, halfHeight ),
		.rotation = b2Rot_identity,
		.center = { 0.5f * ( lower.x + upper.x ), 0.5f * ( lower.y + upper.y ) },
		.halfWidth = halfWidth,
		.halfHeight = halfHeight,
	};
}

static b2fSpawnShape SpawnCircleShape( b2Pos center, float radius )
{
	return ( b2fSpawnShape ){
		.type = b2_circleShape,
		.circle = { b2Vec2_zero, radius },
		.center = center,
		.halfWidth = radius,
		.halfHeight = radius,
	};
}

static b2fSpawnShape SpawnCapsuleShape( b2Pos center1, b2Pos center2, float radius )
{
	b2Vec2 half = b2MulSV( 0.5f, b2SubPos( center2, center1 ) );
	return ( b2fSpawnShape ){
		.type = b2_capsuleShape,
		.capsule = { b2Neg( half ), half, radius },
		.center = b2OffsetPos( center1, half ),
		.halfWidth = b2AbsFloat( half.x ) + radius,
		.halfHeight = b2AbsFloat( half.y ) + radius,
	};
}

static b2fSpawnShape SpawnPolygonShape( b2Pos origin, b2Rot rotation, const b2Polygon* polygon )
{
	b2fSpawnShape s = { .type = b2_polygonShape, .polygon = *polygon, .rotation = rotation, .center = origin };
	for ( int i = 0; i < polygon->count; ++i )
	{
		b2Vec2 v = b2RotateVector( rotation, polygon->vertices[i] );
		s.halfWidth = b2MaxFloat( s.halfWidth, b2AbsFloat( v.x ) + polygon->radius );
		s.halfHeight = b2MaxFloat( s.halfHeight, b2AbsFloat( v.y ) + polygon->radius );
	}
	return s;
}

// Which side of the line from a to b a point is on, or zero if it is as good as on it
static int OutlineSide( b2Vec2 a, b2Vec2 b, b2Vec2 p )
{
	double dx = (double)b.x - a.x, dy = (double)b.y - a.y;
	double cross = dx * ( (double)p.y - a.y ) - dy * ( (double)p.x - a.x );
	double touch = (double)B2F_OUTLINE_TOUCH * sqrt( dx * dx + dy * dy );
	return ( cross > touch ? 1 : 0 ) - ( cross < -touch ? 1 : 0 );
}

// Whether any two lines of an outline cross. Two that only touch, or run along each other, do not.
static bool OutlineCrossesItself( const b2fSpawnShape* s )
{
	const b2Vec2* p = s->corners;
	int count = s->cornerCount;
	for ( int i = 0, i2 = count - 1; i < count; i2 = i++ )
	{
		b2Vec2 a = p[i2], b = p[i], lower = b2Min( a, b ), upper = b2Max( a, b );
		for ( int j = 0, j2 = count - 1; j < i; j2 = j++ )
		{
			b2Vec2 c = p[j2], d = p[j];
			if ( b2MaxFloat( c.x, d.x ) < lower.x || b2MinFloat( c.x, d.x ) > upper.x || b2MaxFloat( c.y, d.y ) < lower.y ||
				 b2MinFloat( c.y, d.y ) > upper.y )
			{
				continue;
			}
			if ( OutlineSide( a, b, c ) * OutlineSide( a, b, d ) < 0 && OutlineSide( c, d, a ) * OutlineSide( c, d, b ) < 0 )
			{
				return true;
			}
		}
	}

	// Lines can also cross at a corner of either. Then the outline goes round some part of the plane twice, or round one
	// part clockwise and another not. With no other crossings each part reaches between some two corners' heights.
	int way = 0;
	for ( int i = 0; i < count; ++i )
	{
		float y = p[i].y, next = FLT_MAX;
		for ( int j = 0; j < count; ++j )
		{
			next = p[j].y > y ? b2MinFloat( next, p[j].y ) : next;
		}
		if ( next == FLT_MAX || next - y < 2.0f * B2F_OUTLINE_TOUCH )
		{
			continue;
		}
		int crossings = CrossOutline( s, 0.5f * ( y + next ), s->crossings ), turns = 0;
		for ( int k = 0; k + 1 < crossings; ++k )
		{
			turns += s->crossings[k].turn;
			if ( turns == 0 || s->crossings[k + 1].x - s->crossings[k].x < 2.0f * B2F_OUTLINE_TOUCH )
			{
				continue;
			}
			way = way == 0 ? turns : way;
			if ( turns != way || b2AbsInt( turns ) != 1 )
			{
				return true;
			}
		}
	}
	return false;
}

static size_t OutlineBytes( int count )
{
	return (size_t)count * ( sizeof( b2Vec2 ) + 2 * sizeof( b2fCrossing ) );
}

static void FreeOutlineShape( b2fSpawnShape* s )
{
	b2Free( s->corners, OutlineBytes( s->cornerCount ) );
}

// Makes the shape to free later, or returns false if this is no outline
static bool MakeOutlineShape( const b2Pos* points, int count, b2fSpawnShape* s )
{
	if ( points == NULL || count < 3 || count > B2_MAX_OUTLINE_POINTS )
	{
		return false;
	}
	b2Pos lower = points[0], upper = points[0];
	for ( int i = 0; i < count; ++i )
	{
		b2Pos p = points[i];
		if ( b2IsValidPos( p ) == false )
		{
			return false;
		}
		lower = ( b2Pos ){ p.x < lower.x ? p.x : lower.x, p.y < lower.y ? p.y : lower.y };
		upper = ( b2Pos ){ p.x > upper.x ? p.x : upper.x, p.y > upper.y ? p.y : upper.y };
	}
	if ( IsSpawnBox( lower, upper ) == false )
	{
		return false;
	}

	*s = SpawnBoxShape( lower, upper );
	s->cornerCount = count;
	s->corners = b2Alloc( OutlineBytes( count ) );
	s->crossings = (b2fCrossing*)( s->corners + count );
	for ( int i = 0; i < count; ++i )
	{
		s->corners[i] = b2SubPos( points[i], s->center );
	}
	if ( OutlineCrossesItself( s ) )
	{
		FreeOutlineShape( s );
		return false;
	}
	return true;
}

int b2Liquid_SpawnBox( b2LiquidId liquidId, b2Pos lower, b2Pos upper, b2Vec2 velocity )
{
	B2_CHECK_INPUT_RETURN( IsSpawnBox( lower, upper ), 0 );
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( velocity ), 0 );
	b2fSpawnShape s = SpawnBoxShape( lower, upper );
	int added = SpawnLattice( liquidId, &s, velocity );
	B2_REC_SPAWN( liquidId, LiquidSpawnBox, added, liquidId, lower, upper, velocity );
	return added;
}

int b2Liquid_SpawnCircle( b2LiquidId liquidId, b2Pos center, float radius, b2Vec2 velocity )
{
	B2_CHECK_INPUT_RETURN( b2IsValidPos( center ) && IsSpawnRadius( radius ), 0 );
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( velocity ), 0 );
	b2fSpawnShape s = SpawnCircleShape( center, radius );
	int added = SpawnLattice( liquidId, &s, velocity );
	B2_REC_SPAWN( liquidId, LiquidSpawnCircle, added, liquidId, center, radius, velocity );
	return added;
}

int b2Liquid_SpawnCapsule( b2LiquidId liquidId, b2Pos center1, b2Pos center2, float radius, b2Vec2 velocity )
{
	B2_CHECK_INPUT_RETURN( IsSpawnCapsule( center1, center2, radius ), 0 );
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( velocity ), 0 );
	b2fSpawnShape s = SpawnCapsuleShape( center1, center2, radius );
	int added = SpawnLattice( liquidId, &s, velocity );
	B2_REC_SPAWN( liquidId, LiquidSpawnCapsule, added, liquidId, center1, center2, radius, velocity );
	return added;
}

int b2Liquid_SpawnPolygon( b2LiquidId liquidId, b2Pos origin, b2Rot rotation, const b2Polygon* polygon, b2Vec2 velocity )
{
	B2_CHECK_INPUT_RETURN( IsSpawnPolygon( origin, rotation, polygon ), 0 );
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( velocity ), 0 );
	b2fSpawnShape s = SpawnPolygonShape( origin, rotation, polygon );
	int added = SpawnLattice( liquidId, &s, velocity );
	B2_REC_SPAWN( liquidId, LiquidSpawnPolygon, added, liquidId, origin, rotation, *polygon, velocity );
	return added;
}

bool b2IsValidOutline( const b2Pos* points, int count )
{
	b2fSpawnShape s;
	bool valid = MakeOutlineShape( points, count, &s );
	if ( valid )
	{
		FreeOutlineShape( &s );
	}
	return valid;
}

int b2Liquid_SpawnOutline( b2LiquidId liquidId, const b2Pos* points, int count, b2Vec2 velocity )
{
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( velocity ), 0 );
	b2fSpawnShape s;
	bool isValidOutline = MakeOutlineShape( points, count, &s );
	B2_CHECK_INPUT_RETURN( isValidOutline, 0 );
	int added = SpawnLattice( liquidId, &s, velocity );
	FreeOutlineShape( &s );
	b2RecOutline outline = { count, points };
	B2_REC_SPAWN( liquidId, LiquidSpawnOutline, added, liquidId, velocity, outline );
	return added;
}

int b2Liquid_PreviewBox( b2LiquidId liquidId, b2Pos lower, b2Pos upper, b2Pos* positionArray, int capacity )
{
	B2_CHECK_INPUT_RETURN( IsSpawnBox( lower, upper ), 0 );
	b2fSpawnShape s = SpawnBoxShape( lower, upper );
	return PreviewLattice( liquidId, &s, positionArray, capacity );
}

int b2Liquid_PreviewCircle( b2LiquidId liquidId, b2Pos center, float radius, b2Pos* positionArray, int capacity )
{
	B2_CHECK_INPUT_RETURN( b2IsValidPos( center ) && IsSpawnRadius( radius ), 0 );
	b2fSpawnShape s = SpawnCircleShape( center, radius );
	return PreviewLattice( liquidId, &s, positionArray, capacity );
}

int b2Liquid_PreviewCapsule( b2LiquidId liquidId, b2Pos center1, b2Pos center2, float radius, b2Pos* positionArray,
							 int capacity )
{
	B2_CHECK_INPUT_RETURN( IsSpawnCapsule( center1, center2, radius ), 0 );
	b2fSpawnShape s = SpawnCapsuleShape( center1, center2, radius );
	return PreviewLattice( liquidId, &s, positionArray, capacity );
}

int b2Liquid_PreviewPolygon( b2LiquidId liquidId, b2Pos origin, b2Rot rotation, const b2Polygon* polygon,
							 b2Pos* positionArray, int capacity )
{
	B2_CHECK_INPUT_RETURN( IsSpawnPolygon( origin, rotation, polygon ), 0 );
	b2fSpawnShape s = SpawnPolygonShape( origin, rotation, polygon );
	return PreviewLattice( liquidId, &s, positionArray, capacity );
}

int b2Liquid_PreviewOutline( b2LiquidId liquidId, const b2Pos* points, int count, b2Pos* positionArray, int capacity )
{
	b2fSpawnShape s;
	bool isValidOutline = MakeOutlineShape( points, count, &s );
	B2_CHECK_INPUT_RETURN( isValidOutline, 0 );
	int added = PreviewLattice( liquidId, &s, positionArray, capacity );
	FreeOutlineShape( &s );
	return added;
}

// Particles from the next id on, count of them, that came with sizes of their own: the coarsening at the start of the
// next step leaves them out, if their liquid has a spawn waiting for it. One made after them starts past their ids.
static void KeepSizesFromHere( b2fFluid* f, int liquid, int count )
{
	if ( ( f->coarsenLiquids >> liquid & 1u ) == 0 )
	{
		return;
	}
	int first = f->nextParticleId, ranges = f->coarsenNot.count;
	if ( ranges > 0 && f->coarsenNot.data[ranges - 1].end == first )
	{
		f->coarsenNot.data[ranges - 1].end = first + count;
		return;
	}
	b2fIdRange range = { first, first + count };
	b2Array_Push( f->coarsenNot, range );
}

b2ParticleSpawnDef b2DefaultParticleSpawnDef( void )
{
	b2ParticleSpawnDef def = { 0 };
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

// What came with particles read from a fluid before: the springs to make, and what is wrong with them if anything is
typedef struct b2fGivenSprings
{
	// The springs with both ends among the particles, in the order given, their ends as indices into the arrays
	b2FluidSpring* springs;
	size_t bytes;
	int count;
	bool idsDiffer, pairsDiffer, fewEnough;
} b2fGivenSprings;

// Where an id is in a table of slots, a power of two, or the empty slot, of index -1, where it would go
static b2fIdSlot* FindGivenId( b2fIdSlot* slots, int bits, int id )
{
	unsigned int slot = ( (unsigned int)id * 2654435769u ) >> ( 32 - bits );
	while ( slots[slot].index != -1 && slots[slot].id != id )
	{
		slot = ( slot + 1 ) & ( ( 1u << bits ) - 1u );
	}
	return slots + slot;
}

// Finds the ends of the springs, in time linear in the particles and springs. Each spring hangs on a list at its lower
// end, which the most springs a particle takes part in keeps short, so looking for a pair given twice is too.
static b2fGivenSprings ReadGivenSprings( const b2ParticleSpawnDef* def )
{
	int count = def->count, bits = 1;
	while ( ( (size_t)1 << bits ) < 2 * (size_t)count )
	{
		bits += 1;
	}
	size_t slotBytes = ( (size_t)1 << bits ) * sizeof( b2fIdSlot ), n = (size_t)count, m = (size_t)def->springCount;
	size_t scratchBytes = slotBytes + ( n + m ) * sizeof( int ) + n;
	b2fIdSlot* slots = b2Alloc( scratchBytes );
	int* lists = (int*)( (char*)slots + slotBytes );
	int* next = lists + n;
	unsigned char* taken = (unsigned char*)( next + m );
	memset( slots, 0xFF, slotBytes + n * sizeof( int ) );
	memset( taken, 0, n );

	b2fGivenSprings given = { .idsDiffer = true, .pairsDiffer = true, .fewEnough = true };
	for ( int i = 0; i < count && given.idsDiffer; ++i )
	{
		b2fIdSlot* slot = FindGivenId( slots, bits, def->ids[i] );
		given.idsDiffer = slot->index == -1;
		*slot = ( b2fIdSlot ){ def->ids[i], i };
	}

	if ( m > 0 )
	{
		given.bytes = m * sizeof( b2FluidSpring );
		given.springs = b2Alloc( given.bytes );
	}
	for ( int s = 0; s < def->springCount && given.idsDiffer && given.pairsDiffer && given.fewEnough; ++s )
	{
		int a = FindGivenId( slots, bits, def->springs[s].idA )->index, b = FindGivenId( slots, bits, def->springs[s].idB )->index;
		if ( a < 0 || b < 0 )
		{
			continue;
		}
		int low = b2MinInt( a, b ), high = b2MaxInt( a, b );
		for ( int k = lists[low]; k != -1; k = next[k] )
		{
			const b2FluidSpring* other = given.springs + k;
			given.pairsDiffer = given.pairsDiffer && b2MaxInt( other->idA, other->idB ) != high;
		}
		given.fewEnough = taken[a] < B2F_SPRINGS_PER_PARTICLE && taken[b] < B2F_SPRINGS_PER_PARTICLE;
		taken[a] += 1;
		taken[b] += 1;
		given.springs[given.count] = ( b2FluidSpring ){ a, b, def->springs[s].restLength };
		next[given.count] = lists[low];
		lists[low] = given.count;
		given.count += 1;
	}
	b2Free( slots, scratchBytes );
	return given;
}

// Particles from arrays go in and are recorded in blocks of at most this many, each as a call of its own, since a
// record holds under 16 MB and a particle takes up to 41 bytes of it, 29 without sand in the fluid, in a build for large worlds. Their springs follow, 12
// bytes each, in blocks of their own, so that one may join particles of two blocks.
#define B2F_SPAWN_BLOCK ( 3 << 17 )
#define B2F_SPRING_BLOCK ( 1 << 20 )

static int AddParticles( b2LiquidId liquidId, const b2ParticleSpawnDef* def )
{
	b2fFluid* f;
	int liquid = b2fGetLiquid( liquidId, &f ), count = def->count;
	const b2Pos* positions = def->positions;
	const float *velocitiesX = def->velocitiesX, *velocitiesY = def->velocitiesY, *sizes = def->sizes;
	const bool* springsFormed = def->springsFormed;
	const b2Vec2* shearStresses = f->liquids[liquid].def.frictionAngle > 0.0f ? def->shearStresses : NULL;
	const float* wetness = f->wetness != NULL ? def->wetness : NULL;
	B2_CHECK_INPUT_RETURN( count >= 0, 0 );
	B2_CHECK_INPUT_RETURN( count == 0 || positions != NULL, 0 );

	// The sizes the size pass itself gives a liquid's particles, and a little more for rounding. The passes of uniform
	// sizes read no particle's size, and a grid's cells to search grow with the largest one.
	float fineSize = f->def.particleSpacing, ratio = f->liquids[liquid].def.tuning.adaptiveRatio;
	float smallest = 0.9999f * fineSize * ( ratio > 1.0f ? sqrtf( B2F_REMOVE_FLOOR ) : 1.0f );
	float largest = 1.0001f * fineSize * ratio;
	for ( int i = 0; i < count; ++i )
	{
		B2_CHECK_INPUT_RETURN( b2IsValidPos( positions[i] ), 0 );
		B2_CHECK_INPUT_RETURN( velocitiesX == NULL || b2IsValidFloat( velocitiesX[i] ), 0 );
		B2_CHECK_INPUT_RETURN( velocitiesY == NULL || b2IsValidFloat( velocitiesY[i] ), 0 );
		B2_CHECK_INPUT_RETURN( sizes == NULL || ( smallest <= sizes[i] && sizes[i] <= largest ), 0 );
		B2_CHECK_INPUT_RETURN( def->shearStresses == NULL || b2IsValidVec2( def->shearStresses[i] ), 0 );
		B2_CHECK_INPUT_RETURN( def->wetness == NULL || ( 0.0f <= def->wetness[i] && def->wetness[i] <= 1.0f ), 0 );
	}
	if ( SpawnCalled( liquidId ) == false )
	{
		return 0;
	}

	int room = f->def.maxCapacity - f->count;
	int total = count < room ? count : room;
	if ( total <= 0 )
	{
		return 0;
	}

	// The arrays may be the fluid's own, from b2Fluid_GetParticles, which growing frees, so they are copied first
	b2Pos* copy = NULL;
	size_t copyBytes = (size_t)total * ( sizeof( b2Pos ) + 4 * sizeof( float ) + sizeof( b2Vec2 ) + sizeof( bool ) );
	if ( f->count + total > f->capacity )
	{
		size_t n = (size_t)total;
		copy = b2Alloc( copyBytes );
		float* floats = (float*)( copy + n );
		const float** arrays[3] = { &velocitiesX, &velocitiesY, &sizes };
		positions = memcpy( copy, positions, n * sizeof( b2Pos ) );
		for ( int k = 0; k < 3; ++k )
		{
			if ( *arrays[k] != NULL )
			{
				*arrays[k] = memcpy( floats + (size_t)k * n, *arrays[k], n * sizeof( float ) );
			}
		}
		if ( shearStresses != NULL )
		{
			shearStresses = memcpy( floats + 3 * n, shearStresses, n * sizeof( b2Vec2 ) );
		}
		if ( wetness != NULL )
		{
			wetness = memcpy( floats + 5 * n, wetness, n * sizeof( float ) );
		}
		if ( springsFormed != NULL )
		{
			springsFormed = memcpy( floats + 6 * n, springsFormed, n * sizeof( bool ) );
		}
		b2fGrow( f, f->count + total );
	}

	for ( int start = 0; start < total; start += B2F_SPAWN_BLOCK )
	{
		int n = b2MinInt( total - start, B2F_SPAWN_BLOCK ), first = f->count;
		KeepSizesFromHere( f, liquid, n );
		b2Pos lower = positions[start], upper = lower;
		float coarsest = fineSize;
		for ( int i = start; i < start + n; ++i )
		{
			b2Pos p = positions[i];
			b2Vec2 velocity = { velocitiesX != NULL ? velocitiesX[i] : 0.0f, velocitiesY != NULL ? velocitiesY[i] : 0.0f };
			float size = sizes != NULL ? sizes[i] : fineSize;
			AddParticle( f, liquid, p.x, p.y, size, velocity );
			if ( f->springFormed != NULL )
			{
				f->springFormed[f->count - 1] = springsFormed != NULL ? springsFormed[i] : def->ids != NULL;
			}
			if ( shearStresses != NULL )
			{
				f->shear[f->count - 1] = shearStresses[i];
			}
			if ( wetness != NULL )
			{
				b2fSetWetness( f, f->count - 1, wetness[i] );
			}
			lower.x = p.x < lower.x ? p.x : lower.x;
			lower.y = p.y < lower.y ? p.y : lower.y;
			upper.x = p.x > upper.x ? p.x : upper.x;
			upper.y = p.y > upper.y ? p.y : upper.y;
			coarsest = size > coarsest ? size : coarsest;
		}

		// The next step gathers shapes within the coarsest reach before a sort works it out again
		if ( f->adaptive )
		{
			f->maxRadius = b2MaxFloat( f->maxRadius, 2.0f * b2fLatticeSize( coarsest ) );
		}
		float reach = 2.0f * f->maxRadius;
		b2fWakeBox( f, f->liquidSees[liquid], lower.x - reach, lower.y - reach, upper.x + reach, upper.y + reach );
		const bool* formed = f->springFormed != NULL ? f->springFormed + first : NULL;
		b2RecParticles added = { n, f->pos + first, f->vx + first, f->vy + first, f->size + first, formed, shearStresses != NULL ? f->shear + first : NULL, wetness != NULL ? f->wetness + first : NULL };
		B2_REC_SPAWN( liquidId, LiquidSpawnParticles, n, liquidId, added );
	}
	if ( copy != NULL )
	{
		b2Free( copy, copyBytes );
	}
	return total;
}

void b2fSpawnSprings( b2LiquidId liquidId, const b2FluidSpring* springs, int count )
{
	b2fFluid* f;
	int liquid = b2fGetLiquid( liquidId, &f );
	if ( f->liquids[liquid].def.springStiffness <= 0.0f )
	{
		return;
	}
	int first = f->springs.count;
	b2fArray_ResizeGrow( f->springs, first + count );
	for ( int start = 0; start < count; start += B2F_SPRING_BLOCK )
	{
		b2RecSprings added = { b2MinInt( count - start, B2F_SPRING_BLOCK ), springs + start };
		memcpy( f->springs.data + first + start, added.springs, (size_t)added.count * sizeof( b2FluidSpring ) );
		B2_REC( f->world, LiquidSpawnSprings, liquidId, added );
	}
}

int b2Liquid_SpawnParticles( b2LiquidId liquidId, const b2ParticleSpawnDef* def )
{
	b2fFluid* f;
	b2fGetLiquid( liquidId, &f );
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( def->count >= 0 && def->springCount >= 0, 0 );
	B2_CHECK_INPUT_RETURN( def->springCount == 0 || ( def->springs != NULL && def->ids != NULL ), 0 );
	if ( def->ids == NULL )
	{
		return AddParticles( liquidId, def );
	}

	for ( int s = 0; s < def->springCount; ++s )
	{
		B2_CHECK_INPUT_RETURN( def->springs[s].idA != def->springs[s].idB, 0 );
		B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->springs[s].restLength ) && def->springs[s].restLength >= 0.0f, 0 );
	}

	// This copies them, so the array may be the fluid's own, which adding springs to it may free
	b2fGivenSprings given = ReadGivenSprings( def );
	int added = 0;
	if ( given.idsDiffer && given.pairsDiffer && given.fewEnough )
	{
		// The new particles take the next ids, in the order given
		int firstId = f->nextParticleId, made = 0;
		added = AddParticles( liquidId, def );
		for ( int s = 0; s < given.count; ++s )
		{
			b2FluidSpring spring = given.springs[s];
			if ( spring.idA < added && spring.idB < added )
			{
				given.springs[made] = ( b2FluidSpring ){ firstId + spring.idA, firstId + spring.idB, spring.restLength };
				made += 1;
			}
		}
		b2fSpawnSprings( liquidId, given.springs, made );
	}
	b2Free( given.springs, given.bytes );
	B2_CHECK_INPUT_RETURN( given.idsDiffer, 0 );
	B2_CHECK_INPUT_RETURN( given.pairsDiffer, 0 );
	B2_CHECK_INPUT_RETURN( given.fewEnough, 0 );
	return added;
}

b2EmitterDef b2DefaultEmitterDef( void )
{
	b2EmitterDef def = { 0 };
	def.point2 = (b2Pos){ b2_lengthUnitsPerMeter, 0.0f };
	def.enabled = true;
	def.supply = FLT_MAX;
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

// A body must be in the emitter's own world
static bool IsValidEmitterDef( const b2EmitterDef* def, uint16_t world0 )
{
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( B2_IS_NULL( def->bodyId ) || ( def->bodyId.world0 == world0 && b2Body_IsValid( def->bodyId ) ), false );
	B2_CHECK_INPUT_RETURN( b2IsValidPos( def->point1 ) && b2IsValidPos( def->point2 ), false );
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( def->velocity ), false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->supply ) && def->supply >= 0.0f, false );
	return true;
}

static void EndEmitter( b2fFluid* f, b2fEmitter* emitter )
{
	emitter->alive = false;
	while ( f->emitterCount > 0 && f->emitters[f->emitterCount - 1].alive == false )
	{
		f->emitterCount -= 1;
	}
}

// An emitter whose body is gone counts as gone at once, but is only ended, which frees its slot, by the next
// b2CreateEmitter or step. A query must not end it: a replay has no record of queries, and would put the next emitter
// in another slot. Box2D keeps no list of what refers to a body, and a generation check costs nothing.
static bool IsBodyGone( const b2fEmitter* emitter )
{
	return B2_IS_NON_NULL( emitter->def.bodyId ) && b2Body_IsValid( emitter->def.bodyId ) == false;
}

static b2fEmitter* FindEmitter( b2EmitterId emitterId, b2fFluid** fluid )
{
	b2World* world = b2FindWorld( emitterId.world0 );
	if ( world == NULL || world->fluid == NULL )
	{
		return NULL;
	}

	b2fFluid* f = world->fluid;
	int index = emitterId.index1 - 1;
	if ( index < 0 || index >= f->emitterCount )
	{
		return NULL;
	}

	b2fEmitter* emitter = f->emitters + index;
	if ( emitter->alive == false || emitterId.generation != emitter->generation || IsBodyGone( emitter ) )
	{
		return NULL;
	}
	*fluid = f;
	return emitter;
}

static b2fEmitter* GetEmitter( b2EmitterId emitterId )
{
	b2fFluid* f;
	b2fEmitter* emitter = FindEmitter( emitterId, &f );
	B2_ASSERT( emitter != NULL );
	return emitter;
}

b2EmitterId b2CreateEmitter( b2LiquidId liquidId, const b2EmitterDef* def )
{
	b2fFluid* f;
	int liquid = b2fGetLiquid( liquidId, &f );
	if ( IsValidEmitterDef( def, liquidId.world0 ) == false )
	{
		return b2_nullEmitterId;
	}
	b2World* world = b2GetWorld( liquidId.world0 );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return b2_nullEmitterId;
	}

	int index = 0;
	while ( index < f->emitterCount && f->emitters[index].alive && IsBodyGone( f->emitters + index ) == false )
	{
		index += 1;
	}
	if ( index == B2F_MAX_EMITTERS )
	{
		return b2_nullEmitterId;
	}

	f->emitterCount = index < f->emitterCount ? f->emitterCount : index + 1;
	b2fEmitter* emitter = f->emitters + index;
	world->emitterSerial += 1;
	*emitter = ( b2fEmitter ){ .def = *def, .liquid = liquid, .alive = true, .generation = world->emitterSerial };
	b2EmitterId id = { index + 1, liquidId.world0, emitter->generation };
	B2_REC_CREATE( world, CreateEmitter, id, liquidId, *def );
	return id;
}

void b2DestroyEmitter( b2EmitterId emitterId )
{
	b2fFluid* f;
	b2fEmitter* emitter = FindEmitter( emitterId, &f );
	B2_ASSERT( emitter != NULL );
	if ( b2GetWorldLocked( emitterId.world0 ) == NULL )
	{
		return;
	}
	if ( emitter != NULL )
	{
		EndEmitter( f, emitter );
		B2_REC( f->world, DestroyEmitter, emitterId );
	}
}

bool b2Emitter_IsValid( b2EmitterId emitterId )
{
	b2fFluid* f;
	return FindEmitter( emitterId, &f ) != NULL;
}

void b2Emitter_SetDef( b2EmitterId emitterId, const b2EmitterDef* def )
{
	b2fFluid* f;
	b2fEmitter* emitter = FindEmitter( emitterId, &f );
	B2_ASSERT( emitter != NULL );
	if ( b2GetWorldLocked( emitterId.world0 ) == NULL )
	{
		return;
	}
	if ( emitter != NULL && IsValidEmitterDef( def, emitterId.world0 ) )
	{
		emitter->def = *def;
		B2_REC( f->world, EmitterSetDef, emitterId, *def );
	}
}

b2EmitterDef b2Emitter_GetDef( b2EmitterId emitterId )
{
	b2fEmitter* emitter = GetEmitter( emitterId );
	return emitter != NULL ? emitter->def : b2DefaultEmitterDef();
}

b2LiquidId b2Emitter_GetLiquid( b2EmitterId emitterId )
{
	b2fFluid* f;
	b2fEmitter* emitter = FindEmitter( emitterId, &f );
	B2_ASSERT( emitter != NULL );
	return emitter != NULL ? b2fMakeLiquidId( f, emitter->liquid ) : b2_nullLiquidId;
}

int b2Fluid_GetEmitterCount( b2FluidId fluidId )
{
	const b2fFluid* f = b2fGetFluid( fluidId );
	int count = 0;
	for ( int i = 0; i < f->emitterCount; ++i )
	{
		count += f->emitters[i].alive && IsBodyGone( f->emitters + i ) == false ? 1 : 0;
	}
	return count;
}

int b2Fluid_GetEmitters( b2FluidId fluidId, b2EmitterId* emitterArray, int capacity )
{
	const b2fFluid* f = b2fGetFluid( fluidId );
	int count = 0;
	for ( int i = 0; i < f->emitterCount && count < capacity; ++i )
	{
		const b2fEmitter* emitter = f->emitters + i;
		if ( emitter->alive && IsBodyGone( emitter ) == false )
		{
			emitterArray[count] = ( b2EmitterId ){ i + 1, fluidId.world0, emitter->generation };
			count += 1;
		}
	}
	return count;
}

void b2fDestroyEmitters( b2fFluid* f, int liquid )
{
	for ( int i = 0; i < f->emitterCount; ++i )
	{
		if ( f->emitters[i].alive && f->emitters[i].liquid == liquid )
		{
			EndEmitter( f, f->emitters + i );
		}
	}
}

// Rows go across the mouth 0.866 spawn spacings apart along its normal, as in a spawned lattice, each with as many
// particles as fit at the spawn spacing, every other row shifted half a place. The liquid's travel across the mouth
// is summed, a row is owed each time it passes the row spacing, and what is left over is how far that row has gone
// since: it is put that far along the emitter's velocity, which is also where it would be by now.
//
// Each particle is paid for out of the def's area. A row that the area left cannot fill gets the particles it can, side
// by side in the middle of the mouth, so that a pump short of liquid pours a thinner stream rather than a lopsided one.
//
// A mouth on a body is placed where the body is at the start of the step, and its velocity turned with the body. A row
// that left a moving mouth some time ago has moved with the liquid's velocity over the ground, the mouth with the
// body's, so it is now ahead of the mouth by the velocity relative to the mouth: the same offset as for a fixed mouth.
// Each particle then gets the body's velocity at its own point added, which carries a sprinkler's spin.
void b2fStepEmitters( b2fFluid* f, float timeStep )
{
	for ( int e = 0; e < f->emitterCount; ++e )
	{
		b2fEmitter* emitter = f->emitters + e;
		if ( emitter->alive == false )
		{
			continue;
		}
		if ( IsBodyGone( emitter ) )
		{
			EndEmitter( f, emitter );
			continue;
		}

		float spacing = SpawnSpacing( f, emitter->liquid ), rowSpacing = 0.8660254f * spacing;

		const b2EmitterDef* def = &emitter->def;
		bool riding = B2_IS_NON_NULL( def->bodyId );
		b2Pos point1 = def->point1;
		b2Vec2 mouth = b2SubPos( def->point2, def->point1 );
		b2Vec2 v = def->velocity;
		if ( riding )
		{
			b2WorldTransform t = b2Body_GetTransform( def->bodyId );
			point1 = b2TransformWorldPoint( t, b2ToVec2( def->point1 ) );
			mouth = b2RotateVector( t.q, mouth );
			v = b2RotateVector( t.q, v );
		}

		float length = b2Length( mouth );
		if ( def->enabled == false || length <= 0.0f || timeStep <= 0.0f )
		{
			continue;
		}

		float speed = b2AbsFloat( v.x * mouth.y - v.y * mouth.x ) / length;
		if ( speed <= 0.0f )
		{
			continue;
		}

		int count = (int)( length / spacing + 0.5f );
		count = count > 1 ? count : 1;
		float step = 1.0f / (float)count;
		float particleArea = (float)b2fRestArea( f->def.particleSpacing );
		emitter->travel += speed * timeStep;
		while ( emitter->travel >= rowSpacing )
		{
			int filled = count;
			if ( def->supply < (float)count * particleArea )
			{
				// The quotient can round up past what is left
				filled = (int)( def->supply / particleArea );
				filled -= (float)filled * particleArea > def->supply ? 1 : 0;
			}
			if ( filled == 0 )
			{
				// Empty: nothing is owed for the time it stays empty, and the next row starts at the mouth, a whole row
				// behind the last at least
				emitter->travel = 0.0f;
				break;
			}

			emitter->travel -= rowSpacing;
			b2Vec2 ahead = b2MulSV( emitter->travel / speed, v );
			float shift = emitter->rows & 1 ? 0.75f : 0.25f;
			// Of an odd number of places left out, the spare one changes ends with the shift
			int first = ( count - filled + ( emitter->rows & 1 ) ) / 2, added = 0;
			emitter->rows += 1;
			for ( int k = first; k < first + filled; ++k )
			{
				b2Pos p = b2OffsetPos( point1, b2MulAdd( ahead, ( (float)k + shift ) * step, mouth ) );
				b2Vec2 velocity = riding ? b2Add( v, b2Body_GetWorldPointVelocity( def->bodyId, p ) ) : v;
				if ( AddParticle( f, emitter->liquid, p.x, p.y, f->def.particleSpacing, velocity ) == false )
				{
					// Full: nothing is owed for the time it stays full
					emitter->travel = 0.0f;
					break;
				}
				added += 1;
			}
			if ( added > 0 )
			{
				b2Pos middle = b2OffsetPos( point1, b2MulAdd( ahead, 0.5f, mouth ) );
				WakeAround( f, emitter->liquid, middle, 0.5f * b2AbsFloat( mouth.x ), 0.5f * b2AbsFloat( mouth.y ) );
			}
			emitter->def.supply -= (float)added * particleArea;
		}
	}
}
