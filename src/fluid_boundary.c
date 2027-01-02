// SPDX-License-Identifier: MIT
// Shapes and bodies near the liquid: wall density, contact moves, collision, reactions on bodies and the pressure
// in contact patches.
#include "fluid_internal.h"

#include "aabb.h"
#include "body.h"
#include "contact.h"
#include "physics_world.h"
#include "shape.h"
#include "soft_body.h"
#include "solver_set.h"

// The fluid's body for a body of the world, by its index in the world, added when the first of its shapes is gathered
static int FindBody( b2fFluid* f, int bodyId )
{
	// New entries name no body, so a lookup never reads an unset one
	b2fGrowTable( &f->bodyOfIndex, bodyId, -1 );
	int i = f->bodyOfIndex.data[bodyId];
	if ( 0 <= i && i < f->bodies.count && f->bodies.data[i].id.index1 - 1 == bodyId )
	{
		return i;
	}

	b2World* world = f->world;
	b2Body* body = b2Array_Get( world->bodies, bodyId );
	b2BodyState* state = b2GetBodyState( world, body );
	int added = f->bodies.count;
	b2fBody* fluidBody = b2Array_Emplace( f->bodies );
	*fluidBody = (b2fBody){
		.id = { bodyId + 1, world->worldId, body->generation },
		.lastVelocity = state != NULL ? state->linearVelocity : b2Vec2_zero,
		.lastAngularVelocity = state != NULL ? state->angularVelocity : 0.0f,
		.fixed = body->type != b2_dynamicBody,
		.isStatic = body->type == b2_staticBody,
	};
	if ( ( body->flags & b2_isSoftBody ) != 0 )
	{
		b2fBody* soft = f->bodies.data + added;
		soft->outlineStart = f->outlines.count;
		soft->outlineCount = b2GetSoftBodyOutline( f->world, bodyId, NULL );
		b2Array_Resize( f->outlines, soft->outlineStart + soft->outlineCount );
		b2GetSoftBodyOutline( f->world, bodyId, f->outlines.data + soft->outlineStart );
	}
	f->bodyOfIndex.data[bodyId] = added;
	return added;
}

bool b2fShapeOutline( const b2Shape* source, b2fShape* shape )
{
	shape->type = source->type;
	switch ( source->type )
	{
		case b2_circleShape:
			shape->p1 = shape->p2 = source->circle.center;
			shape->radius = source->circle.radius;
			return true;

		case b2_capsuleShape:
			shape->p1 = source->capsule.center1;
			shape->p2 = source->capsule.center2;
			shape->radius = source->capsule.radius;
			return true;

		case b2_segmentShape:
			shape->p1 = source->segment.point1;
			shape->p2 = source->segment.point2;
			return true;

		case b2_chainSegmentShape:
			shape->p1 = source->chainSegment.segment.point1;
			shape->p2 = source->chainSegment.segment.point2;
			return true;

		case b2_polygonShape:
			shape->polygon = source->polygon;
			shape->radius = source->polygon.radius;
			return true;

		default:
			return false;
	}
}

// A soft body's shapes are triangles side by side. Pushed out of the one it is in, a particle would mostly land in the next,
// and stay in the body for good. So it is moved by the nearest point of the body's outline: how far outside that it is, less
// than zero inside, and the way out. The outline may cross itself where a soft body is folded up.
static bool OutlineDistance( const b2fFluid* f, const b2fBody* body, b2Vec2 p, float* distance, b2Vec2* normal )
{
	const b2Vec2* points = f->outlines.data + body->outlineStart;
	float closest = FLT_MAX;
	int winding = 0;
	b2Vec2 a = b2Sub( points[body->outlineCount - 1], p );
	for ( int i = 0; i < body->outlineCount; ++i )
	{
		b2Vec2 b = b2Sub( points[i], p ), edge = b2Sub( b, a );
		if ( ( a.y <= 0.0f ) != ( b.y <= 0.0f ) && ( b2Cross( a, edge ) > 0.0f ) == ( b.y > 0.0f ) )
		{
			winding += b.y > 0.0f ? 1 : -1;
		}
		float length2 = b2Dot( edge, edge );
		float t = length2 > 0.0f ? b2ClampFloat( -b2Dot( a, edge ) / length2, 0.0f, 1.0f ) : 0.0f;
		b2Vec2 nearest = b2MulAdd( a, t, edge );
		float d = b2LengthSquared( nearest );
		if ( d < closest )
		{
			closest = d;
			// On the line itself, out of the body
			*normal = d > 1e-14f ? nearest : b2RightPerp( edge );
		}
		a = b;
	}
	bool inside = winding > 0;
	*distance = inside ? -sqrtf( closest ) : sqrtf( closest );
	*normal = b2Normalize( inside || closest <= 1e-14f ? *normal : b2Neg( *normal ) );
	return inside;
}

static bool OverlapShape( int proxyId, uint64_t userData, void* context )
{
	(void)proxyId;
	b2fFluid* f = context;
	b2World* world = f->world;
	const b2Shape* source = b2Array_Get( world->shapes, (int)userData );

	// With several queries, a shape an earlier one took is not taken again
	if ( f->gatherMarking )
	{
		int index = (int)userData;
		b2fGrowTable( &f->gatherMark, index, 0 );
		if ( f->gatherMark.data[index] == f->gatherSerial )
		{
			return true;
		}
		f->gatherMark.data[index] = f->gatherSerial;
	}

	// The liquid passes through sensors, which only count the liquid in them once a step
	b2fLiquidSet liquids = b2fLiquidsCollidingWith( f, source->filter );
	if ( source->sensorIndex != B2_NULL_INDEX )
	{
		b2fGatherSensor( f, ( b2ShapeId ){ source->id + 1, world->worldId, source->generation }, liquids );
		return true;
	}

	// A shape no liquid collides with is not there for the liquid. Left out here, it is in none of the passes, nor is
	// its body unless another of its shapes is, so with one liquid a filter costs the passes nothing.
	if ( liquids == 0 )
	{
		f->shapesDropped = true;
		return true;
	}

	b2fShape shape = {
		.categoryBits = source->filter.categoryBits,
		.maskBits = source->filter.maskBits,
		.liquids = liquids,
		.adhesion = b2fShapeAdhesion( world, source ),
	};
	// A shape of a type the liquid does not handle is not there for it, and does not bring in its body
	if ( b2fShapeOutline( source, &shape ) == false )
	{
		return true;
	}

	float area = 0.0f;
	b2Vec2 center = b2Vec2_zero;
	switch ( shape.type )
	{
		case b2_circleShape:
			area = B2_PI * shape.radius * shape.radius;
			center = shape.p1;
			break;

		case b2_capsuleShape:
			area = B2_PI * shape.radius * shape.radius + 2.0f * shape.radius * b2Distance( shape.p1, shape.p2 );
			center = b2Lerp( shape.p1, shape.p2, 0.5f );
			break;

		case b2_polygonShape:
		{
			// Its thickness, the least depth behind any face, radius included
			float thickness = FLT_MAX;
			for ( int e = 0; e < shape.polygon.count; ++e )
			{
				float depth = 0.0f;
				for ( int v = 0; v < shape.polygon.count; ++v )
				{
					float d = b2Dot( shape.polygon.normals[e], b2Sub( shape.polygon.vertices[e], shape.polygon.vertices[v] ) );
					depth = depth > d ? depth : d;
				}
				thickness = thickness < depth ? thickness : depth;
			}
			shape.thin = thickness + 2.0f * shape.radius < f->def.particleSpacing;
			b2MassData mass = b2ComputePolygonMass( &shape.polygon, 1.0f );
			area = mass.mass;
			center = mass.center;
		}
		break;

		default:
			break;
	}

	shape.bodyIndex = FindBody( f, source->bodyId );
	b2Array_Push( f->shapes, shape );
	b2fBody* body = f->bodies.data + shape.bodyIndex;
	body->area += area;
	body->areaCenter = b2MulAdd( body->areaCenter, area, center );
	f->shapesFiltered = f->shapesFiltered || liquids != f->liveLiquids;
	return true;
}

static void AddPatch( b2fFluid* f, int bodyIndex, b2Vec2 normal )
{
	b2Array_Push( f->patches, ( (b2fPatch){ normal.x, normal.y } ) );
	f->bodies.data[bodyIndex].patchCount += 1;
}

static b2ShapeProxy ShapeProxy( const b2fShape* s )
{
	if ( s->type == b2_polygonShape )
	{
		return b2MakeProxy( s->polygon.vertices, s->polygon.count, s->polygon.radius );
	}
	b2Vec2 points[2] = { s->p1, s->p2 };
	return b2MakeProxy( points, s->type == b2_circleShape ? 1 : 2, s->radius );
}

// The square a coordinate falls in along one side of a grid of count squares, clamped to the grid. Clamping in float
// before the conversion keeps any coordinate in range, and keeps the order of coordinates, so bounds that overlap
// get squares that overlap.
// Bins over the blocks of a grid whose axes are cut go by those axes, a block every B2F_BLOCK_CELLS cells.
static inline int BinIndex( const b2fAxis* cut, b2fCoord v, b2fCoord origin, float inverse, int count )
{
	float t = cut != NULL ? b2fAxisCoord( cut, v ) * ( 1.0f / B2F_BLOCK_CELLS ) : (float)( v - origin ) * inverse, last = (float)( count - 1 );
	t = t > 0.0f ? ( t < last ? t : last ) : 0.0f;
	return (int)t;
}

static inline const b2fAxis* CutAxis( const b2fShapeBins* bins, int axis )
{
	return bins->grid != NULL && bins->grid->cut ? ( axis == 0 ? &bins->grid->ax : &bins->grid->ay ) : NULL;
}

static inline int BinX( const b2fShapeBins* bins, b2fCoord x )
{
	return BinIndex( CutAxis( bins, 0 ), x, bins->x, bins->inverse, bins->width );
}

static inline int BinY( const b2fShapeBins* bins, b2fCoord y )
{
	return BinIndex( CutAxis( bins, 1 ), y, bins->y, bins->inverse, bins->height );
}

static inline int BinOf( const b2fShapeBins* bins, b2fCoord x, b2fCoord y )
{
	return BinY( bins, y ) * bins->width + BinX( bins, x );
}

// The order CollideTask pushes a particle out of shapes in: those of bodies forces move, then kinematic ones, then
// static ones, so the shape that moves least has the last word. A crate resting on a chain, or a kinematic box over
// one, pushed the liquid pinched under it behind the chain after the chain had pushed it back, and from behind a
// one-sided chain nothing brought it back.
static inline int PushRank( const b2fBody* body )
{
	return body->isStatic ? 2 : ( body->fixed ? 1 : 0 );
}

// Sorts the shapes into the bins, whose grid the caller has set, by the bounds in the shapes: every shape, or only
// those of bodies forces do not move. A counting sort over the shapes in order, by PushRank first, so each square lists
// its shapes in that order and, within a rank, in the shapes' order.
static void FillBins( b2fFluid* f, b2fShapeBins* bins, bool fixedOnly )
{
	int squares = bins->width * bins->height;
	b2fArray_ResizeGrow( bins->start, squares + 1 );
	memset( bins->start.data, 0, ( (size_t)squares + 1 ) * sizeof( int ) );

	int total = 0;
	for ( int si = 0; si < f->shapes.count; ++si )
	{
		const b2fShape* s = f->shapes.data + si;
		if ( fixedOnly && f->bodies.data[s->bodyIndex].fixed == false )
		{
			continue;
		}
		int x0 = BinX( bins, s->minX ), x1 = BinX( bins, s->maxX );
		int y0 = BinY( bins, s->minY ), y1 = BinY( bins, s->maxY );
		for ( int y = y0; y <= y1; ++y )
		{
			for ( int x = x0; x <= x1; ++x )
			{
				bins->start.data[y * bins->width + x + 1] += 1;
			}
		}
		total += ( x1 - x0 + 1 ) * ( y1 - y0 + 1 );
	}

	b2fArray_ResizeGrow( bins->shapes, total );

	for ( int q = 0; q < squares; ++q )
	{
		bins->start.data[q + 1] += bins->start.data[q];
	}
	for ( int rank = fixedOnly ? 1 : 0; rank < 3; ++rank )
	{
		for ( int si = 0; si < f->shapes.count; ++si )
		{
			const b2fShape* s = f->shapes.data + si;
			if ( PushRank( f->bodies.data + s->bodyIndex ) != rank )
			{
				continue;
			}
			int x0 = BinX( bins, s->minX ), x1 = BinX( bins, s->maxX );
			int y0 = BinY( bins, s->minY ), y1 = BinY( bins, s->maxY );
			for ( int y = y0; y <= y1; ++y )
			{
				for ( int x = x0; x <= x1; ++x )
				{
					bins->shapes.data[bins->start.data[y * bins->width + x]++] = si;
				}
			}
		}
	}
	for ( int q = squares; q > 0; --q )
	{
		bins->start.data[q] = bins->start.data[q - 1];
	}
	bins->start.data[0] = 0;
}

// Bins the shapes into the blocks of a grid, once the particles are sorted and the shapes' bounds set: the awake
// particles' grid each substep, and the sleep grid for the asleep particles that find contacts.
// Blocks of 1 or 2 cells a side measured no faster in the Tank, the Boat or 100 crates over a chain of 500 segments.
static void BinShapes( b2fFluid* f, b2fShapeBins* bins, const b2fGrid* grid )
{
	bins->grid = grid;
	bins->x = grid->x;
	bins->y = grid->y;
	bins->inverse = 1.0f / ( B2F_BLOCK_CELLS * grid->cell );
	bins->width = ( grid->width + B2F_BLOCK_CELLS - 1 ) / B2F_BLOCK_CELLS;
	bins->height = ( grid->height + B2F_BLOCK_CELLS - 1 ) / B2F_BLOCK_CELLS;
	FillBins( f, bins, false );
}

static int CompareInts( const void* a, const void* b )
{
	int x = *(const int*)a, y = *(const int*)b;
	return ( x > y ) - ( x < y );
}

// A shape's bounds in the world with its body at origin turned by rotation, grown by grow. With a body, its lowest and
// highest points along up, radius included, are widened to take the shape's.
static void SetBounds( b2fShape* s, b2Pos origin, b2Rot rotation, float grow, b2fBody* body, b2Vec2 up )
{
	b2fCoord minX = FLT_MAX, minY = FLT_MAX, maxX = -FLT_MAX, maxY = -FLT_MAX;
	int count = s->type == b2_polygonShape ? s->polygon.count : 2;
	for ( int j = 0; j < count; ++j )
	{
		b2Vec2 local = s->type == b2_polygonShape ? s->polygon.vertices[j] : ( j == 0 ? s->p1 : s->p2 );
		b2Pos p = b2OffsetPos( origin, b2RotateVector( rotation, local ) );
		minX = minX < p.x ? minX : p.x;
		minY = minY < p.y ? minY : p.y;
		maxX = maxX > p.x ? maxX : p.x;
		maxY = maxY > p.y ? maxY : p.y;
		if ( body != NULL )
		{
			float height = b2Dot( b2SubPos( p, body->center ), up );
			body->low = body->low < height - s->radius ? body->low : height - s->radius;
			body->high = body->high > height + s->radius ? body->high : height + s->radius;
		}
	}
	s->minX = minX - grow;
	s->minY = minY - grow;
	s->maxX = maxX + grow;
	s->maxY = maxY + grow;
}

// Bins the shapes of bodies forces do not move, by their bounds with the bodies where they are at the start of the
// step, into squares about as many as the shapes. Each body's shapes are listed in order too. The shapes' bounds
// are those until b2fUpdateBodies sets them for the first substep. Returns how many shapes were binned.
static int BinFixedShapes( b2fFluid* f, float range )
{
	b2fArray_ResizeGrow( f->bodyShapes, f->shapes.count );
	b2fArray_ResizeGrow( f->shapeMark, f->shapes.count );
	b2fArray_ResizeGrow( f->candidates, f->shapes.count );
	// With no shapes gathered the marks may never have been made, and memset may not take a null pointer
	if ( f->shapes.count > 0 )
	{
		memset( f->shapeMark.data, 0, (size_t)f->shapes.count * sizeof( int ) );
	}

	for ( int b = 0; b < f->bodies.count; ++b )
	{
		b2Body* body = b2Array_Get( f->world->bodies, f->bodies.data[b].id.index1 - 1 );
		f->bodies.data[b].transform = b2GetBodyTransformQuick( f->world, body );
		f->bodies.data[b].shapeCount = 0;
	}

	int count = 0;
	b2fCoord minX = FLT_MAX, minY = FLT_MAX, maxX = -FLT_MAX, maxY = -FLT_MAX;
	for ( int si = 0; si < f->shapes.count; ++si )
	{
		b2fShape* s = f->shapes.data + si;
		b2fBody* body = f->bodies.data + s->bodyIndex;
		SetBounds( s, body->transform.p, body->transform.q, s->radius, NULL, b2Vec2_zero );
		body->shapeCount += 1;
		if ( body->fixed )
		{
			minX = minX < s->minX ? minX : s->minX;
			minY = minY < s->minY ? minY : s->minY;
			maxX = maxX > s->maxX ? maxX : s->maxX;
			maxY = maxY > s->maxY ? maxY : s->maxY;
			count += 1;
		}
	}

	int first = 0;
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		f->bodies.data[b].firstShape = first;
		first += f->bodies.data[b].shapeCount;
		f->bodies.data[b].shapeCount = 0;
	}
	for ( int si = 0; si < f->shapes.count; ++si )
	{
		b2fBody* body = f->bodies.data + f->shapes.data[si].bodyIndex;
		f->bodyShapes.data[body->firstShape + body->shapeCount++] = si;
	}

	if ( count == 0 )
	{
		return 0;
	}

	// Squares no smaller than the gap, and few enough that there are at most about three for each shape: the first
	// bound keeps the area to one square a shape, the second the squares along a long thin strip
	float width = (float)( maxX - minX ), height = (float)( maxY - minY );
	float side = sqrtf( width * height / (float)count );
	float along = ( width > height ? width : height ) / (float)count;
	side = side > along ? side : along;
	side = side > range ? side : range;
	b2fShapeBins* bins = &f->fixedBins;
	bins->grid = NULL;
	bins->x = minX;
	bins->y = minY;
	bins->inverse = 1.0f / side;
	bins->width = (int)( width / side ) + 1;
	bins->height = (int)( height / side ) + 1;
	FillBins( f, bins, true );
	return count;
}

// A strip beside a body that FindSurfaces looks for the liquid's surface in, across and up against gravity
typedef struct b2fStrip
{
	b2fCoord acrossLow, acrossHigh, upLow, upHigh;
	// The body's edge on this side, across gravity
	b2fCoord edge;
	// The highest particle found: the top of it, its centre and its liquid
	b2fCoord topUp, centreUp, topAcross;
	b2fLiquidSet liquids, topLiquid;
	int bodyIndex, side;
	bool found;
	// For layers: the area of each liquid's particles in the strip, and that times their height over upLow
	float area[B2F_MAX_LIQUIDS], areaUp[B2F_MAX_LIQUIDS];
} b2fStrip;

// What a ray from a body's edge to the particle FindSurfaces found beside it meets: any shape but the body's own that
// the particle's liquid collides with, sensors left out
typedef struct b2fSurfaceRay
{
	const b2fFluid* f;
	b2Pos origin;
	int bodyId;
	b2fLiquidSet liquid;
	bool blocked;
} b2fSurfaceRay;

static float SurfaceRayCallback( const b2RayCastInput* input, int proxyId, uint64_t userData, void* context )
{
	(void)proxyId;
	b2fSurfaceRay* ray = context;
	b2World* world = ray->f->world;
	const b2Shape* shape = b2Array_Get( world->shapes, (int)userData );
	if ( shape->bodyId == ray->bodyId || shape->sensorIndex != B2_NULL_INDEX ||
		 ( b2fLiquidsCollidingWith( ray->f, shape->filter ) & ray->liquid ) == 0 )
	{
		return input->maxFraction;
	}
	b2Body* body = b2Array_Get( world->bodies, shape->bodyId );
	b2Transform transform = b2ToRelativeTransform( b2GetBodyTransformQuick( world, body ), ray->origin );
	b2RayCastInput local = *input;
	local.origin = b2Vec2_zero;
	if ( b2RayCastShape( &local, shape, transform ).hit )
	{
		ray->blocked = true;
		return 0.0f;
	}
	return input->maxFraction;
}

static uint32_t StripSlot( b2fCoord across, float width, uint32_t mask )
{
	int64_t bucket = (int64_t)floor( (double)across / (double)width );
	return (uint32_t)( ( (uint64_t)bucket * 0x9E3779B97F4A7C15ull ) >> 32 ) & mask;
}

// A body's layers from the area of each liquid in the strips beside it and that times its height, over a column of the
// given height from the surface down to the body's lowest point: each liquid's share of the area is its share of the
// column, stacked by mean height, the highest on top. With no liquid there the body has no layers.
static void SetLayers( const b2fFluid* f, b2fBody* body, const float* area, const float* areaUp, float height )
{
	int order[B2F_MAX_LIQUIDS], count = 0;
	float sum = 0.0f;
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		if ( area[l] <= 0.0f )
		{
			continue;
		}
		sum += area[l];
		// Insert by mean height, highest first
		float mean = areaUp[l] / area[l];
		int k = count++;
		while ( k > 0 && areaUp[order[k - 1]] / area[order[k - 1]] < mean )
		{
			order[k] = order[k - 1];
			k -= 1;
		}
		order[k] = l;
	}
	if ( count == 0 || height <= 0.0f )
	{
		return;
	}
	float depth = 0.0f;
	for ( int k = 0; k < count; ++k )
	{
		const b2LiquidDef* def = &f->liquids[order[k]].def;
		depth += height * area[order[k]] / sum;
		body->layerDensity[k] = def->tuning.buoyancyAssist * def->density * def->gravityScale;
		body->layerDepth[k] = depth;
	}
	body->layerCount = count;
}

// The liquid's surface beside each awake body moved by forces, once a step, for
// AreaShare. On each side, across gravity, a strip from just past the body's reach, half a spacing beyond the
// interaction radius from its bounds, to four spacings past the reach of the coarsest particles, and in it the highest
// particle level with the body whose own reach stops half a spacing short of the body's edge, from its lowest point to two spacings over its highest,
// that is not spray and is of a liquid its shapes collide with, plus half that particle's size. Liquid over the body
// itself, such as a film or a splash lying on it, is in neither strip. Higher liquid only says the body is under, so
// the strip stops there, and liquid in another pool far above beside the body is not taken for its surface. One loop
// over the particles serves every strip: strips go into buckets a strip wide across gravity, hashed into a table.
// Liquid within reach of a floating body stands lower than the surface further out, by about a spacing beside a
// capsule, so the strip starts past it: starting half a spacing out read a floating capsule of 0.5 as 0.40 under
// against 0.68 below the surface 3 m away, and past the reach 0.49. Particles coarser than the finest were 42% of
// those found beside the Tank's crates, and 4% reached the body from inside a strip that started past the finest
// reach, so each particle is held to its own. A side is dropped when a shape stands between the body and the particle found, on a line across at the
// particle's height from the body's edge: a thin wall, another body or the side of the next tank, whose liquid is not
// this body's surface.
// The same strips give the layers of liquid beside the body, for the weight of what it displaces (SubmergedShare). The
// column from the surface found down to the body's lowest point is shared out among the liquids in the strips by the
// area of their particles there, and they are stacked in the order of their mean heights. A liquid's layer is so where the bulk of it is: a drop of water lying on oil, or a film of oil on the
// floor under syrup, as Three Liquids leaves them (findings 99), adds only its own area, where its topmost particle
// would have put the whole layer's level there.
static void FindSurfaces( b2fFluid* f )
{
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		f->bodies.data[b].surfaceSides = 0;
		f->bodies.data[b].layerCount = 0;
	}
	float g = b2Length( f->worldGravity );
	if ( g == 0.0f || f->count == 0 )
	{
		return;
	}
	b2Vec2 up = b2MulSV( -1.0f / g, f->worldGravity ), across = { up.y, -up.x };
	// Each particle counts only half a spacing past its own reach from the body's edge, and its reach grows with its
	// size, so the strip runs from there for the finest particles to four spacings past there for the coarsest, or for
	// particles four times the finest, which keeps it near the body in deep coarse liquid
	float reachMost = f->maxRadius < 4.0f * f->radius ? f->maxRadius : 4.0f * f->radius;
	float gap = 0.5f * f->spacing, out = f->radius + gap, width = reachMost - f->radius + 4.0f * f->spacing;
	float over = 2.0f * f->spacing, reachPerSize = f->radius / f->def.particleSpacing;

	int bodyCount = 0;
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		const b2fBody* body = f->bodies.data + b;
		const b2Body* source = b2Array_Get( f->world->bodies, body->id.index1 - 1 );
		bodyCount += body->fixed == false && source->setIndex == b2_awakeSet && body->shapeCount > 0 ? 1 : 0;
	}
	if ( bodyCount == 0 )
	{
		return;
	}

	b2Stack* stack = &f->world->stack;
	int stripCount = 2 * bodyCount, slots = 4;
	while ( slots < 2 * stripCount )
	{
		slots *= 2;
	}
	uint32_t mask = (uint32_t)slots - 1;
	b2fStrip* strips = b2StackAlloc( stack, stripCount * (int)sizeof( b2fStrip ), "surface strips" );
	int* start = b2StackAlloc( stack, ( slots + 1 ) * (int)sizeof( int ), "surface slots" );
	int* listed = b2StackAlloc( stack, 2 * stripCount * (int)sizeof( int ), "surface slot strips" );

	int n = 0;
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		const b2fBody* body = f->bodies.data + b;
		const b2Body* source = b2Array_Get( f->world->bodies, body->id.index1 - 1 );
		if ( body->fixed || source->setIndex != b2_awakeSet || body->shapeCount == 0 )
		{
			continue;
		}
		// The body's extent across and up from its shapes' bounds where the step starts it
		b2fCoord acrossLow = FLT_MAX, acrossHigh = -FLT_MAX, upLow = FLT_MAX, upHigh = -FLT_MAX;
		b2fLiquidSet liquids = 0;
		for ( int k = 0; k < body->shapeCount; ++k )
		{
			const b2fShape* shape = f->shapes.data + f->bodyShapes.data[body->firstShape + k];
			liquids |= shape->liquids;
			for ( int corner = 0; corner < 4; ++corner )
			{
				b2fCoord x = corner & 1 ? shape->maxX : shape->minX, y = corner & 2 ? shape->maxY : shape->minY;
				b2fCoord a = across.x * x + across.y * y, u = up.x * x + up.y * y;
				acrossLow = a < acrossLow ? a : acrossLow;
				acrossHigh = a > acrossHigh ? a : acrossHigh;
				upLow = u < upLow ? u : upLow;
				upHigh = u > upHigh ? u : upHigh;
			}
		}
		for ( int side = 0; side < 2; ++side )
		{
			b2fStrip* strip = strips + n++;
			strip->acrossLow = side == 0 ? acrossLow - out - width : acrossHigh + out;
			strip->acrossHigh = strip->acrossLow + width;
			strip->upLow = upLow;
			strip->upHigh = upHigh + over;
			strip->edge = side == 0 ? acrossLow : acrossHigh;
			strip->topUp = -FLT_MAX;
			strip->centreUp = 0.0f;
			strip->topAcross = 0.0f;
			strip->liquids = liquids;
			strip->topLiquid = 0;
			strip->bodyIndex = b;
			strip->side = side;
			strip->found = false;
			memset( strip->area, 0, sizeof( strip->area ) );
			memset( strip->areaUp, 0, sizeof( strip->areaUp ) );
		}
	}

	// Each strip in the slots of the one or two buckets it spans
	memset( start, 0, (size_t)( slots + 1 ) * sizeof( int ) );
	for ( int i = 0; i < stripCount; ++i )
	{
		uint32_t a = StripSlot( strips[i].acrossLow, width, mask ), b = StripSlot( strips[i].acrossHigh, width, mask );
		start[a + 1] += 1;
		start[b + 1] += a != b ? 1 : 0;
	}
	for ( int k = 0; k < slots; ++k )
	{
		start[k + 1] += start[k];
	}
	int* fill = b2StackAlloc( stack, slots * (int)sizeof( int ), "surface slot fill" );
	memcpy( fill, start, (size_t)slots * sizeof( int ) );
	for ( int i = 0; i < stripCount; ++i )
	{
		uint32_t a = StripSlot( strips[i].acrossLow, width, mask ), b = StripSlot( strips[i].acrossHigh, width, mask );
		listed[fill[a]++] = i;
		if ( a != b )
		{
			listed[fill[b]++] = i;
		}
	}

	// The strips' range up and down, which most particles are outside
	b2fCoord bandLow = FLT_MAX, bandHigh = -FLT_MAX;
	for ( int i = 0; i < stripCount; ++i )
	{
		bandLow = strips[i].upLow < bandLow ? strips[i].upLow : bandLow;
		bandHigh = strips[i].upHigh > bandHigh ? strips[i].upHigh : bandHigh;
	}


	float spray = 0.4f * f->restDensity;
	for ( int i = 0; i < f->count; ++i )
	{
		b2fCoord u = up.x * f->pos[i].x + up.y * f->pos[i].y;
		if ( u < bandLow || u > bandHigh || f->rho[i] < spray )
		{
			continue;
		}
		b2fCoord a = across.x * f->pos[i].x + across.y * f->pos[i].y;
		uint32_t slot = StripSlot( a, width, mask );
		b2fLiquidSet bit = b2fLiquidBit( f->liquid[i] );
		for ( int e = start[slot]; e < start[slot + 1]; ++e )
		{
			b2fStrip* strip = strips + listed[e];
			if ( a < strip->acrossLow || a > strip->acrossHigh || u < strip->upLow || u > strip->upHigh || ( strip->liquids & bit ) == 0 )
			{
				continue;
			}
			b2fCoord away = strip->side == 0 ? strip->edge - a : a - strip->edge;
			if ( away < reachPerSize * f->size[i] + gap )
			{
				continue;
			}
			float area = f->size[i] * f->size[i];
			strip->area[f->liquid[i]] += area;
			strip->areaUp[f->liquid[i]] += area * (float)( u - strip->upLow );
			b2fCoord top = u + 0.5f * f->size[i];
			if ( top > strip->topUp )
			{
				strip->topUp = top;
				strip->centreUp = u;
				strip->topAcross = a;
				strip->topLiquid = bit;
				strip->found = true;
			}
		}
	}

	// A body's two strips are next to each other, its left side first. Its layers sum both sides it keeps.
	float columnArea[B2F_MAX_LIQUIDS], columnUp[B2F_MAX_LIQUIDS], columnHeight = 0.0f;
	for ( int i = 0; i < stripCount; ++i )
	{
		const b2fStrip* strip = strips + i;
		b2fBody* body = f->bodies.data + strip->bodyIndex;
		if ( strip->side == 0 )
		{
			memset( columnArea, 0, sizeof( columnArea ) );
			memset( columnUp, 0, sizeof( columnUp ) );
			columnHeight = 0.0f;
		}
		bool kept = strip->found;
		if ( kept )
		{
			// From the body's edge across to the particle, at its height
			b2fCoord fromX = across.x * strip->edge + up.x * strip->centreUp, fromY = across.y * strip->edge + up.y * strip->centreUp;
			b2fSurfaceRay ray = { f, { fromX, fromY }, body->id.index1 - 1, strip->topLiquid, false };
			b2RayCastInput input = { b2Vec2_zero, b2MulSV( (float)( strip->topAcross - strip->edge ), across ), 1.0f };
			input.origin = b2ToVec2( ray.origin );
			for ( int t = 0; t < b2_bodyTypeCount && ray.blocked == false; ++t )
			{
				b2DynamicTree_CastRay( f->world->broadPhase.trees + t, &input, B2_DEFAULT_MASK_BITS, SurfaceRayCallback, &ray );
			}
			kept = ray.blocked == false;
		}
		if ( kept )
		{
			b2fCoord originAcross = across.x * body->transform.p.x + across.y * body->transform.p.y;
			b2fCoord originUp = up.x * body->transform.p.x + up.y * body->transform.p.y;
			body->surfaceAcross[strip->side] = (float)( strip->topAcross - originAcross );
			body->surfaceUp[strip->side] = (float)( strip->topUp - originUp );
			body->surfaceSides |= 1 << strip->side;
			for ( int l = 0; l < f->liquidCount; ++l )
			{
				columnArea[l] += strip->area[l];
				columnUp[l] += strip->areaUp[l];
			}
			columnHeight += (float)( strip->topUp - strip->upLow );
		}
		if ( strip->side == 1 && body->surfaceSides != 0 )
		{
			SetLayers( f, body, columnArea, columnUp, columnHeight / ( body->surfaceSides == 3 ? 2.0f : 1.0f ) );
		}
	}

	b2StackFree( stack, fill );
	b2StackFree( stack, listed );
	b2StackFree( stack, start );
	b2StackFree( stack, strips );
}

// What shapes forces do not move each moving body touches or nearly touches, found once a step from where the bodies
// are then. Box2D's own contacts end 2 cm apart, well short of the gap a particle fits in, so a body lifting off had
// nothing under it in between. Only the shapes whose bounds come within the gap of a shape's are measured, in their
// order, which is the order a test of every pair found them in. Between two moving bodies there are no patches: each
// gets the liquid's push only where liquid reaches it, and a gap between them closes and opens as they move. Patches
// between moving bodies pushed a hull down off its wet wheel or cargo and sank the boat, and with the downward part
// taken out (findings 36) the sideways part kept touching floating crates rocking against each other (findings 98).
static void FindPatches( b2fFluid* f )
{
	float range = B2F_PATCH_GAP * f->spacing;
	b2Array_Clear( f->patches );
	int fixedCount = BinFixedShapes( f, range );
	const b2fShapeBins* bins = &f->fixedBins;

	// A little past the gap, so that rounding in the bounds never leaves out a pair the distance would keep
	float reach = 1.1f * range;
	int query = 0;
	for ( int bodyIndex = 0; bodyIndex < f->bodies.count; ++bodyIndex )
	{
		b2fBody* body = f->bodies.data + bodyIndex;
		body->firstPatch = f->patches.count;
		body->patchCount = 0;
		const b2Body* source = b2Array_Get( f->world->bodies, body->id.index1 - 1 );
		if ( body->fixed || source->setIndex != b2_awakeSet )
		{
			continue;
		}

		b2WorldTransform transform = body->transform;
		for ( int k = 0; k < body->shapeCount && fixedCount > 0; ++k )
		{
			const b2fShape* shape = f->shapes.data + f->bodyShapes.data[body->firstShape + k];
			b2fCoord minX = shape->minX - reach, minY = shape->minY - reach, maxX = shape->maxX + reach, maxY = shape->maxY + reach;
			int x0 = BinX( bins, minX ), x1 = BinX( bins, maxX );
			int y0 = BinY( bins, minY ), y1 = BinY( bins, maxY );

			// Each shape once, though it may be in several squares, and in order
			query += 1;
			int candidateCount = 0;
			for ( int y = y0; y <= y1; ++y )
			{
				for ( int x = x0; x <= x1; ++x )
				{
					int square = y * bins->width + x;
					for ( int e = bins->start.data[square]; e < bins->start.data[square + 1]; ++e )
					{
						int j = bins->shapes.data[e];
						const b2fShape* other = f->shapes.data + j;
						if ( f->shapeMark.data[j] == query )
						{
							continue;
						}
						f->shapeMark.data[j] = query;
						if ( other->maxX >= minX && other->minX <= maxX && other->maxY >= minY && other->minY <= maxY )
						{
							f->candidates.data[candidateCount++] = j;
						}
					}
				}
			}
			qsort( f->candidates.data, (size_t)candidateCount, sizeof( int ), CompareInts );

			b2ShapeProxy proxy = ShapeProxy( shape );
			for ( int c = 0; c < candidateCount; ++c )
			{
				const b2fShape* other = f->shapes.data + f->candidates.data[c];
				int otherIndex = other->bodyIndex;
				b2DistanceInput input = { 0 };
				input.proxyA = proxy;
				input.proxyB = ShapeProxy( other );
				input.transform = b2InvMulWorldTransforms( transform, f->bodies.data[otherIndex].transform );
				input.useRadii = true;
				b2SimplexCache cache = { 0 };
				b2DistanceOutput output = b2ComputeShapeDistance( &input, &cache, NULL, 0 );
				if ( output.distance < range && b2LengthSquared( output.normal ) > 0.5f )
				{
					AddPatch( f, bodyIndex, b2Neg( b2RotateVector( transform.q, output.normal ) ) );
				}
			}
		}

		// Shapes pressed into each other have no direction between them, so those come from Box2D's contacts: every
		// touching contact in the body's list with a body forces do not move
		b2World* world = f->world;
		int contactKey = source->headContactKey;
		while ( contactKey != B2_NULL_INDEX )
		{
			b2Contact* contact = b2Array_Get( world->contacts, contactKey >> 1 );
			contactKey = contact->edges[contactKey & 1].nextKey;
			if ( ( contact->flags & b2_contactTouchingFlag ) == 0 )
			{
				continue;
			}

			// Liquid fills the space of a shape it passes through, so a touch there leaves no gap it misses
			const b2Shape* shapeA = b2Array_Get( world->shapes, contact->shapeIdA );
			const b2Shape* shapeB = b2Array_Get( world->shapes, contact->shapeIdB );
			if ( f->shapesDropped &&
				 ( b2fLiquidsCollidingWith( f, shapeA->filter ) == 0 || b2fLiquidsCollidingWith( f, shapeB->filter ) == 0 ) )
			{
				continue;
			}

			// The other body counts only if some shape of it was gathered this step
			bool first = shapeA->bodyId == body->id.index1 - 1;
			int otherId = first ? shapeB->bodyId : shapeA->bodyId;
			int otherIndex = otherId < f->bodyOfIndex.count ? f->bodyOfIndex.data[otherId] : -1;
			if ( otherIndex < 0 || otherIndex >= f->bodies.count || f->bodies.data[otherIndex].id.index1 - 1 != otherId ||
				 f->bodies.data[otherIndex].fixed == false )
			{
				continue;
			}

			// Against a fixed shape, once some point of the manifold touches: a crate resting on one corner may have it as
			// the second point, and with the first alone it got no patch, so BG2 took the side on the floor for open and
			// trapped particles propped the crate up (findings 98)
			const b2Manifold* manifold = &b2GetContactSim( world, contact )->manifold;
			bool touching = false;
			for ( int p = 0; p < manifold->pointCount; ++p )
			{
				touching = touching || manifold->points[p].separation <= 0.0f;
			}
			if ( touching )
			{
				AddPatch( f, bodyIndex, first ? b2Neg( manifold->normal ) : manifold->normal );
			}
		}
	}
}

// A particle outside the bulk, by the square of the grid outside it that it is in
typedef struct b2fSquare
{
	int64_t y, x;
	b2fCoord px, py;
} b2fSquare;

static int CompareSquares( const void* a, const void* b )
{
	const b2fSquare *p = a, *q = b;
	if ( p->y != q->y )
	{
		return p->y < q->y ? -1 : 1;
	}
	if ( p->x != q->x )
	{
		return p->x < q->x ? -1 : 1;
	}
	if ( p->py != q->py )
	{
		return p->py < q->py ? -1 : 1;
	}
	return ( p->px > q->px ) - ( p->px < q->px );
}

static int64_t SquareOf( b2fCoord v, b2fCoord origin, double side )
{
	double t = floor( (double)( v - origin ) / side ), most = 1099511627776.0;
	return (int64_t)( t < -most ? -most : ( t > most ? most : t ) );
}

// Boxes to gather shapes in when liquid lies outside the bulk: the bulk grown by grow, then for each square four times
// grow a side, in order along rows, the bounds of the particles outside the bulk in it, grown the same. Every particle
// is in one of them. At most one box more than the particles outside the bulk, as b2fFindBulk counted them, which are
// at most one in B2F_BULK_OUTSIDE. On the world's arena, which the caller frees.
static b2AABB* GatherBoxes( const b2fFluid* f, const b2fBox* bulk, int outside, float grow, int* boxCount )
{
	b2Stack* stack = &f->world->stack;
	b2AABB* boxes = b2StackAlloc( stack, ( 1 + outside ) * (int)sizeof( b2AABB ), "gather boxes" );
	b2Pos origin = { bulk->minX, bulk->minY };
	b2AABB aabb = { { -grow, -grow }, { (float)( bulk->maxX - bulk->minX ) + grow, (float)( bulk->maxY - bulk->minY ) + grow } };
	boxes[0] = b2OffsetAABB( aabb, origin );
	int count = 1;

	b2fSquare* squares = b2StackAlloc( stack, outside * (int)sizeof( b2fSquare ), "gather squares" );
	double side = 4.0 * (double)grow;
	int k = 0;
	for ( int i = 0; i < f->count; ++i )
	{
		b2Pos p = f->pos[i];
		if ( p.x < bulk->minX || p.x > bulk->maxX || p.y < bulk->minY || p.y > bulk->maxY )
		{
			squares[k++] = ( b2fSquare ){ SquareOf( p.y, bulk->minY, side ), SquareOf( p.x, bulk->minX, side ), p.x, p.y };
		}
	}
	B2_ASSERT( k == outside );
	qsort( squares, (size_t)k, sizeof( b2fSquare ), CompareSquares );

	for ( int first = 0; first < k; )
	{
		b2fBox box = { squares[first].px, squares[first].py, squares[first].px, squares[first].py };
		int next = first + 1;
		while ( next < k && squares[next].y == squares[first].y && squares[next].x == squares[first].x )
		{
			box.minX = box.minX < squares[next].px ? box.minX : squares[next].px;
			box.maxX = box.maxX > squares[next].px ? box.maxX : squares[next].px;
			box.minY = box.minY < squares[next].py ? box.minY : squares[next].py;
			box.maxY = box.maxY > squares[next].py ? box.maxY : squares[next].py;
			next += 1;
		}
		b2Pos corner = { box.minX, box.minY };
		b2AABB around = { { -grow, -grow }, { (float)( box.maxX - box.minX ) + grow, (float)( box.maxY - box.minY ) + grow } };
		boxes[count++] = b2OffsetAABB( around, corner );
		first = next;
	}
	b2StackFree( stack, squares );
	*boxCount = count;
	return boxes;
}

// Boxes to gather shapes in when liquid is in parts far apart: the bounds of each part's particles, grown by grow, in
// part order. Room for as many as there could be parts, on the world's arena, which the caller frees.
static b2AABB* PartBoxes( const b2fFluid* f, int parts, float grow, int* boxCount )
{
	b2AABB* boxes = b2StackAlloc( &f->world->stack, parts * (int)sizeof( b2AABB ), "part boxes" );
	int count = 0;
	for ( int p = 0; p < parts; ++p )
	{
		int first = f->partStart.data[p], last = f->partStart.data[p + 1];
		if ( first == last )
		{
			continue;
		}
		b2Pos q = f->pos[f->partList.data[first]];
		b2fBox box = { q.x, q.y, q.x, q.y };
		for ( int k = first + 1; k < last; ++k )
		{
			b2Pos r = f->pos[f->partList.data[k]];
			box.minX = box.minX < r.x ? box.minX : r.x;
			box.maxX = box.maxX > r.x ? box.maxX : r.x;
			box.minY = box.minY < r.y ? box.minY : r.y;
			box.maxY = box.maxY > r.y ? box.maxY : r.y;
		}
		b2Pos corner = { box.minX, box.minY };
		b2AABB around = { { -grow, -grow }, { (float)( box.maxX - box.minX ) + grow, (float)( box.maxY - box.minY ) + grow } };
		boxes[count++] = b2OffsetAABB( around, corner );
	}
	*boxCount = count;
	return boxes;
}

// Shapes near the liquid, gathered once a step
void b2fGatherShapes( b2fFluid* f )
{
	b2Array_Clear( f->shapes );
	b2Array_Clear( f->bodies );
	b2Array_Clear( f->outlines );
	f->shapesFiltered = false;
	f->shapesDropped = false;
	for ( int i = 0; i < f->sensors.count; ++i )
	{
		f->sensors.data[i].gathered = false;
	}
	if ( f->count > 0 )
	{
		float maxSpeed2 = 0.0f;
		b2fBox all = { f->pos[0].x, f->pos[0].y, f->pos[0].x, f->pos[0].y };
		for ( int i = 0; i < f->count; ++i )
		{
			float speed2 = f->vx[i] * f->vx[i] + f->vy[i] * f->vy[i];
			maxSpeed2 = maxSpeed2 > speed2 ? maxSpeed2 : speed2;
			b2Pos p = f->pos[i];
			all.minX = all.minX < p.x ? all.minX : p.x;
			all.maxX = all.maxX > p.x ? all.maxX : p.x;
			all.minY = all.minY < p.y ? all.minY : p.y;
			all.maxY = all.maxY > p.y ? all.maxY : p.y;
		}

		// The reach of the coarsest particle, and a generous margin, since bodies and particles both move during the
		// step: a metre in the caller's units
		float grow = f->maxRadius + 0.1f * sqrtf( maxSpeed2 ) + b2_lengthUnitsPerMeter;

		// One box over all the liquid, or with liquid in parts far apart, one over each part (b2fFindParts), or with
		// liquid outside the bulk the grid would cover, one over the bulk and one over the liquid in each square outside
		// it that has some, so the shapes between are not gathered. Parts come first, as the grid cuts the space between
		// them first.
		b2fBox bulk = all;
		int border = f->adaptive ? (int)ceilf( f->maxRadius / f->cellSize ) + 1 : 1;
		int boxCount = 1;
		b2AABB single;
		b2AABB* boxes = &single;
		int parts = 1, outside = 0;
		bool bulkOnly = false;
		if ( b2fFitsGrid( &all, f->cellSize, border, f->count ) == false )
		{
			// Boxes over parts more than two margins apart do not overlap
			parts = b2fFindParts( f, f->cellSize, (int)ceilf( 2.0f * grow / f->cellSize ) + 1 );
			bulkOnly = parts == 1 && b2fFindBulk( f, NULL, 0, f->count, f->cellSize, border, &all, &bulk, &outside );
		}
		if ( parts > 1 )
		{
			boxes = PartBoxes( f, parts, grow, &boxCount );
		}
		else if ( bulkOnly == false )
		{
			b2Pos origin = { all.minX, all.minY };
			b2AABB aabb = { { -grow, -grow }, { (float)( all.maxX - all.minX ) + grow, (float)( all.maxY - all.minY ) + grow } };
			boxes[0] = b2OffsetAABB( aabb, origin );
		}
		else
		{
			boxes = GatherBoxes( f, &bulk, outside, grow, &boxCount );
		}

		// Every shape, in the order b2World_OverlapAABB would give them: the trees of static, kinematic and dynamic
		// bodies in turn, and within each, the boxes in turn. Shapes are left out by the liquids' filters alone, in
		// OverlapShape.
		f->gatherMarking = boxCount > 1;
		f->gatherSerial += f->gatherMarking ? 1 : 0;
		for ( int i = 0; i < b2_bodyTypeCount; ++i )
		{
			for ( int k = 0; k < boxCount; ++k )
			{
				b2DynamicTree_OverlapAABB( f->world->broadPhase.trees + i, boxes[k], B2_DEFAULT_MASK_BITS, OverlapShape, f );
			}
		}
		f->gatherMarking = false;
		if ( boxes != &single )
		{
			b2StackFree( &f->world->stack, boxes );
		}
	}

	// A slot not yet written holds a serial older than any substep's to come, so only new entries need setting
	int needed = f->bodies.count * B2F_CHUNK_COUNT, stamped = f->reactionStamps.count;
	b2fArray_ResizeGrow( f->reactions, needed + f->bodies.count );
	b2fArray_ResizeGrow( f->reactionStamps, needed );
	b2fArray_ResizeGrow( f->reactionBodies, needed );
	if ( needed > stamped )
	{
		memset( f->reactionStamps.data + stamped, 0, (size_t)( needed - stamped ) * sizeof( int ) );
	}

	FindPatches( f );
	FindSurfaces( f );
}

// A sleeping body cannot feel the liquid, so it would never lift off. The particles still find it, as a wall, and a
// body that liquid not yet still reached during the step wakes now, after it, with the bodies it rests on or against.
// It held still for that one step. Awake bodies with such liquid in reach did not fall asleep (RecordReactions), so
// these are bodies that slept before the liquid came, or slept in still liquid that has since been stirred; one the
// liquid never reaches may sleep, however near the liquid it is, and so may one in still liquid.
void b2fWakeReached( b2fFluid* f )
{
	for ( int i = 0; i < f->bodies.count; ++i )
	{
		const b2fBody* body = f->bodies.data + i;
		if ( body->reached && body->fixed == false )
		{
			b2WakeBody( f->world, b2Array_Get( f->world->bodies, body->id.index1 - 1 ) );
		}
	}
}

static inline void SegmentDistance( b2Vec2 p, b2Vec2 a, b2Vec2 b, float* distance, b2Vec2* normal )
{
	b2Vec2 d = b2Sub( b, a );
	float denominator = b2Dot( d, d );
	float t = denominator > 0.0f ? b2ClampFloat( b2Dot( b2Sub( p, a ), d ) / denominator, 0.0f, 1.0f ) : 0.0f;
	b2Vec2 r = b2Sub( p, b2MulAdd( a, t, d ) );
	float length = b2Length( r );
	*distance = length;
	*normal = length > 1e-7f ? b2MulSV( 1.0f / length, r ) : b2LeftPerp( b2Normalize( d ) );
}

// Signed distance from a local point, positive outside, with the outward normal.
bool b2fShapeDistance( const b2fShape* s, b2Vec2 p, float* distance, b2Vec2* normal )
{
	switch ( s->type )
	{
		case b2_polygonShape:
		{
			const b2Polygon* polygon = &s->polygon;
			float best = -FLT_MAX;
			int bestIndex = 0;
			for ( int i = 0; i < polygon->count; ++i )
			{
				float separation = b2Dot( polygon->normals[i], b2Sub( p, polygon->vertices[i] ) );
				if ( separation > best )
				{
					best = separation;
					bestIndex = i;
				}
			}

			if ( best <= 0.0f )
			{
				*distance = best - polygon->radius;
				*normal = polygon->normals[bestIndex];
				return true;
			}

			float closest = FLT_MAX;
			for ( int i = 0; i < polygon->count; ++i )
			{
				int next = i + 1 < polygon->count ? i + 1 : 0;
				float d;
				b2Vec2 n;
				SegmentDistance( p, polygon->vertices[i], polygon->vertices[next], &d, &n );
				// On the edge itself, out of the face, not along SegmentDistance's left perpendicular, which points in
				n = d > 1e-7f ? n : polygon->normals[i];
				if ( d < closest )
				{
					closest = d;
					*normal = n;
				}
			}
			*distance = closest - polygon->radius;
			return true;
		}

		case b2_chainSegmentShape:
		{
			// Chains collide on their right side only, so a point on one is pushed out of that side
			b2Vec2 e = b2Sub( s->p2, s->p1 );
			if ( b2Cross( b2Sub( p, s->p1 ), e ) < 0.0f )
			{
				return false;
			}
			SegmentDistance( p, s->p1, s->p2, distance, normal );
			*normal = *distance > 1e-7f ? *normal : b2RightPerp( b2Normalize( e ) );
			return true;
		}

		default:
			SegmentDistance( p, s->p1, s->p2, distance, normal );
			*distance -= s->radius;
			return true;
	}
}

// How far a point is from a shape, zero or less in it. A chain segment has no inside, so a point just behind one is just
// as near to it.
static float Clearance( const b2fFluid* f, const b2fShape* s, b2Pos point )
{
	const b2fBody* body = f->bodies.data + s->bodyIndex;
	b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( point, body->origin ) );
	float distance;
	b2Vec2 normal;
	if ( s->type == b2_chainSegmentShape )
	{
		SegmentDistance( local, s->p1, s->p2, &distance, &normal );
		return distance;
	}
	return b2fShapeDistance( s, local, &distance, &normal ) ? distance : FLT_MAX;
}

// Each shape in reach counts as a solid half plane through its nearest point. Where shapes held fixed against each
// other meet, as the tiles of a floor or the segments of a chain do, the nearest point of one can be a corner that
// lies on the other: its half plane then counts again solid the other already covers, and pushes along the corner's
// normal, sideways across the seam. Such a contact is left out, and one whose nearest point is only a little clear of the
// other shape counts in part (ContactTask). Shapes of different moving bodies always count, since they part again.
static inline bool FixedTogether( const b2fFluid* f, const b2fShape* a, const b2fShape* b )
{
	return a->bodyIndex == b->bodyIndex || ( f->bodies.data[a->bodyIndex].isStatic && f->bodies.data[b->bodyIndex].isStatic );
}

// The contacts of awake particles, in their grid's bins, and of asleep ones, in the sleep grid's: those in the shell,
// or every asleep particle
enum
{
	b2f_contactsAwake,
	b2f_contactsShell,
	b2f_contactsAsleep
};

typedef struct b2fContactPass
{
	b2fFluid* f;
	int mode;
} b2fContactPass;

// How far inside a shape's bounds, grown by the farthest reach (SetBounds, SetShapeBounds), a particle that reaches
// only reach must be to come within it of the shape: the bounds less the rest of the farthest reach, so the searches
// below skip a shape from its bounds rather than its distance. That slack is a hundredth of the reach, far above the
// rounding of the bounds. With sizes that vary the bounds are grown by the coarsest particle's reach, twice a fine
// one's or more, and two thirds of the Tank's distances in finding contacts fell out of reach (findings 120).
static inline float BoundsInset( const b2fFluid* f, float reach )
{
	float inset = f->shapeReach - 1.01f * reach;
	return inset > 0.0f ? inset : 0.0f;
}

static inline bool OutsideBounds( const b2fShape* s, b2fCoord x, b2fCoord y, float inset )
{
	return x < s->minX + inset || x > s->maxX - inset || y < s->minY + inset || y > s->maxY - inset;
}

static void ContactTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fContactPass* pass = context;
	b2fFluid* f = pass->f;
	bool filtered = f->shapesFiltered, awake = pass->mode == b2f_contactsAwake;
	const b2fShapeBins* bins = awake ? &f->shapeBins : &f->sleepBins;
	for ( int item = start; item < end; ++item )
	{
		int i = pass->mode == b2f_contactsShell ? f->shell[item] : ( awake ? item : f->activeCount + item );
		float lattice = b2fLatticeSize( f->size[i] ), h = 2.0f * lattice, tableScale = (float)B2F_WALL_TABLE_SIZE / h;
		float fade = 1.0f / ( B2F_SEAM_FADE * lattice ), inset = BoundsInset( f, h );
		b2fCoord x = f->pos[i].x, y = f->pos[i].y;
		// Every shape in reach, each with its nearest point
		struct
		{
			const b2fShape* shape;
			float distance;
			b2Vec2 normal;
			b2Pos point;
			// The way out of a whole soft body, which the particle is in
			bool whole;
		} found[2 * B2F_CONTACTS_PER_PARTICLE];
		int foundCount = 0;
		// Near an awake body, a particle may not sleep (MarkHeld). Asleep ones near one woke before the substep
		// (b2fWakeHeld), and their cells in the awake particles' grid can be clamped from far off.
		bool held = awake && f->holdMarked && f->cellHold.data[f->cell[i]] == f->holdSerial &&
					( f->cellHoldLiquids.data[f->cell[i]] >> f->liquid[i] & 1u ) != 0;
		unsigned char wake = held ? B2F_WAKE_HELD : 0;
		int bin = BinOf( bins, x, y );
		for ( int k = bins->start.data[bin], binEnd = bins->start.data[bin + 1]; k < binEnd && foundCount < 2 * B2F_CONTACTS_PER_PARTICLE; ++k )
		{
			const b2fShape* s = f->shapes.data + bins->shapes.data[k];
			if ( OutsideBounds( s, x, y, inset ) )
			{
				continue;
			}

			// A shape this particle's liquid passes through makes no contact, so wall density, the wall moves,
			// adhesion, the reaction on the body, added mass, patches and the body's state never see the pair
			if ( filtered && ( s->liquids >> f->liquid[i] & 1u ) == 0 )
			{
				continue;
			}

			const b2fBody* body = f->bodies.data + s->bodyIndex;
			b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( ( b2Pos ){ x, y }, body->origin ) );
			float distance;
			b2Vec2 normal;
			if ( b2fShapeDistance( s, local, &distance, &normal ) == false || distance >= h )
			{
				continue;
			}
			bool whole = false;
			if ( body->outlineCount > 0 )
			{
				// In one of its triangles, and so in the soft body, the particle has one contact with all of it
				for ( int e = 0; e < foundCount && whole == false; ++e )
				{
					whole = found[e].whole && found[e].shape->bodyIndex == s->bodyIndex;
				}
				if ( whole )
				{
					continue;
				}
				whole = distance <= 0.0f && OutlineDistance( f, body, local, &distance, &normal );
				if ( whole )
				{
					int others = 0;
					for ( int e = 0; e < foundCount; ++e )
					{
						if ( found[e].shape->bodyIndex != s->bodyIndex )
						{
							found[others++] = found[e];
						}
					}
					foundCount = others;
				}
			}

			b2Vec2 n = b2RotateVector( body->motion.rotation, normal );
			found[foundCount].shape = s;
			found[foundCount].whole = whole;
			found[foundCount].distance = distance;
			found[foundCount].normal = n;
			found[foundCount].point = ( b2Pos ){ x - distance * n.x, y - distance * n.y };
			foundCount += 1;
		}

		// A shape whose nearest point is on or in another shape in reach that is at least as close is left out, and one
		// whose nearest point is clear of it counts more the farther it is, in full from B2F_SEAM_FADE of a lattice size.
		// Left out all at once at some distance, a wall came and went under a particle resting in a corner of the floor
		// where it is near that distance, as in many between 100 and 175 degrees: it buzzed there at up to 0.4 m/s for
		// good, and kept the liquid around it awake.
		//
		// The other shape counts whether or not it is left out itself: along a curved chain the nearest point of a segment
		// two away is the end of the one between. Where two nearest points each lie on the other shape, as near the
		// vertex between two segments of a curve, the closer stays: a face rather than the corner beside it, whose
		// normal leans along the surface. Of two equally close, as over the middle of a seam, the first found stays.
		// Choosing by the order shapes were found leaned the push and the adhesion one way along a chain at every
		// vertex, which kept the liquid in a bowl circling.
		int kept[B2F_CONTACTS_PER_PARTICLE];
		float weights[B2F_CONTACTS_PER_PARTICLE];
		int count = 0;
		for ( int c = 0; c < foundCount && count < B2F_CONTACTS_PER_PARTICLE; ++c )
		{
			float clear = 1.0f;
			for ( int e = 0; e < foundCount && clear > 0.01f; ++e )
			{
				bool closer = found[e].distance < found[c].distance || ( found[e].distance == found[c].distance && e < c );
				if ( e != c && closer && FixedTogether( f, found[c].shape, found[e].shape ) )
				{
					clear = b2MinFloat( clear, fade * Clearance( f, found[e].shape, found[c].point ) );
				}
			}
			// Less than this adds nothing worth a contact, as at a flat seam, whose shapes meet to within rounding
			if ( clear > 0.01f )
			{
				weights[count] = clear * clear * ( 3.0f - 2.0f * clear );
				kept[count++] = c;
			}
		}

		float density = 0.0f, nearDensity = 0.0f;
		b2fContact* contacts = f->contacts + B2F_CONTACTS_PER_PARTICLE * i;
		for ( int c = 0; c < count; ++c )
		{
			int e = kept[c];
			float distance = found[e].distance > 0.0f ? found[e].distance : 0.0f;
			float t = distance * tableScale;
			int index = (int)t;
			index = index < B2F_WALL_TABLE_SIZE ? index : B2F_WALL_TABLE_SIZE - 1;
			float blend = t - (float)index;
			const float* a = b2fWallTable[index];
			const float* b = b2fWallTable[index + 1];
			float weight = weights[c];
			density += weight * ( a[0] + blend * ( b[0] - a[0] ) );
			nearDensity += weight * ( a[1] + blend * ( b[1] - a[1] ) );
			float share = 1.0f - distance / h;
			contacts[c] = (b2fContact){
				.bodyIndex = found[e].shape->bodyIndex,
				.normalX = found[e].normal.x,
				.normalY = found[e].normal.y,
				.pressureWeight = weight * ( a[2] + blend * ( b[2] - a[2] ) ),
				.nearWeight = weight * ( a[3] + blend * ( b[3] - a[3] ) ),
				.share = share,
				.adhesion = weight * found[e].shape->adhesion,
			};
		}
		f->contactCount[i] = count;
		f->wallDensity[i] = density;
		f->wallNearDensity[i] = nearDensity;

		// A particle touching an awake body, or near one, may not sleep, and one asleep wakes, since the body can
		// move into it. One asleep against a shape is in the shell from now on, so it wakes if the shape goes
		// (fluid_sleep.c).
		for ( int c = 0; c < count; ++c )
		{
			wake = f->bodies.data[contacts[c].bodyIndex].awake ? B2F_WAKE_HELD : wake;
		}
		f->wake[i] = wake;
		if ( f->asleep[i] != 0 && wake != 0 )
		{
			// Its sleep time runs on, and calm, which held its density, starts from rest
			f->asleep[i] = 0;
			f->calm[i] = b2Vec2_zero;
		}
		else if ( f->asleep[i] != 0 )
		{
			f->asleep[i] |= count > 0 ? B2F_ASLEEP_SHAPE : 0u;
		}
	}
}

// Reactions go to a chunk chosen by particle index, and chunks sum in order, so the total does not
// depend on which worker ran which chunk.
// Starts a substep's reactions: every slot's stamp is now out of date, and no chunk has listed a body
static void StartReactions( b2fFluid* f )
{
	f->reactionSerial += 1;
	if ( f->reactionSerial == INT_MAX )
	{
		memset( f->reactionStamps.data, 0, (size_t)f->reactionStamps.count * sizeof( int ) );
		f->reactionSerial = 1;
	}
	memset( f->reactionCounts, 0, sizeof( f->reactionCounts ) );
}

// A chunk's reaction on a body, cleared and listed the first time the chunk writes it in the substep. Chunks never
// share a slot, so workers running different chunks never touch the same one.
static inline b2fReaction* ChunkReaction( b2fFluid* f, int chunk, int bodyIndex )
{
	int slot = chunk * f->bodies.count + bodyIndex;
	b2fReaction* reaction = f->reactions.data + slot;
	if ( f->reactionStamps.data[slot] != f->reactionSerial )
	{
		f->reactionStamps.data[slot] = f->reactionSerial;
		memset( reaction, 0, sizeof( b2fReaction ) );
		f->reactionBodies.data[chunk * f->bodies.count + f->reactionCounts[chunk]] = bodyIndex;
		f->reactionCounts[chunk] += 1;
	}
	return reaction;
}

// A particle near two shapes of one body counts once for it, at its nearest shape: the index of the body's contact
// with the largest share, for the body's first contact, and -1 for any other contact with the same body
static inline int NearestContact( const b2fContact* contacts, int count, int c )
{
	int bodyIndex = contacts[c].bodyIndex;
	for ( int e = 0; e < c; ++e )
	{
		if ( contacts[e].bodyIndex == bodyIndex )
		{
			return -1;
		}
	}

	int nearest = c;
	for ( int e = c + 1; e < count; ++e )
	{
		if ( contacts[e].bodyIndex == bodyIndex && contacts[e].share > contacts[nearest].share )
		{
			nearest = e;
		}
	}
	return nearest;
}

// Whether a point lies behind or in a shape of a rank above the given one: behind a chain segment's line within its
// span, or inside any other shape
static bool BehindFixed( const b2fFluid* f, const b2fShapeBins* bins, int rank, b2Pos point, int liquid )
{
	int bin = BinOf( bins, point.x, point.y );
	for ( int k = bins->start.data[bin], binEnd = bins->start.data[bin + 1]; k < binEnd; ++k )
	{
		const b2fShape* s = f->shapes.data + bins->shapes.data[k];
		const b2fBody* body = f->bodies.data + s->bodyIndex;
		if ( PushRank( body ) <= rank || point.x < s->minX || point.x > s->maxX || point.y < s->minY || point.y > s->maxY )
		{
			continue;
		}
		if ( f->shapesFiltered && ( s->liquids >> liquid & 1u ) == 0 )
		{
			continue;
		}
		b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( point, body->origin ) );
		if ( s->type == b2_chainSegmentShape )
		{
			b2Vec2 e = b2Sub( s->p2, s->p1 );
			float along = b2Dot( b2Sub( local, s->p1 ), e ), length2 = b2Dot( e, e );
			if ( b2Cross( b2Sub( local, s->p1 ), e ) < 0.0f && along >= 0.0f && along <= length2 )
			{
				return true;
			}
			continue;
		}
		float distance;
		b2Vec2 normal;
		if ( b2fShapeDistance( s, local, &distance, &normal ) && distance < 0.0f )
		{
			return true;
		}
	}
	return false;
}

// A particle pinched between a shape and one of a higher rank, in a gap narrower than it, ends inside the first shape
// once the second has pushed it out of itself. It goes a margin sideways instead, along the second shape's surface,
// towards the nearer side of the first shape, which the shape's farthest points either way say: no further than a push
// moves it, so no further past a wall than a push could, and out over the substeps that follow. A side where it would
// land in or behind a shape of a higher rank is not taken. Returns the move, or zero for none.
static b2Vec2 SqueezeOut( const b2fFluid* f, const b2fShapeBins* bins, const b2fShape* s, int rank, b2Pos point, b2Vec2 tangent,
						  float margin, int liquid )
{
	const b2fBody* body = f->bodies.data + s->bodyIndex;
	b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( point, body->origin ) );
	b2Vec2 t = b2InvRotateVector( body->motion.rotation, tangent );
	const b2Vec2 ends[2] = { s->p1, s->p2 };
	const b2Vec2* points = s->type == b2_polygonShape ? s->polygon.vertices : ends;
	int count = s->type == b2_polygonShape ? s->polygon.count : 2;
	if ( body->outlineCount > 0 )
	{
		points = f->outlines.data + body->outlineStart;
		count = body->outlineCount;
	}
	float ahead = -FLT_MAX, behind = -FLT_MAX;
	for ( int j = 0; j < count; ++j )
	{
		float along = b2Dot( b2Sub( points[j], local ), t );
		ahead = ahead > along ? ahead : along;
		behind = behind > -along ? behind : -along;
	}
	float first = ahead < behind ? margin : -margin;
	for ( int c = 0; c < 2; ++c )
	{
		b2Vec2 move = b2MulSV( c == 0 ? first : -first, tangent );
		b2Pos to = { point.x + move.x, point.y + move.y };
		if ( BehindFixed( f, bins, rank, to, liquid ) == false )
		{
			return move;
		}
	}
	return b2Vec2_zero;
}

// With settling, for a pass outside a step, a particle keeps its last position, which is where a held one goes back to
// (SettleResetTask), rather than what its speed is taken from.
static inline void CollideChunks( b2fFluid* f, int start, int end, bool settling )
{
	float h = f->h, inv = 1.0f / h, fineSize = f->def.particleSpacing;
	bool filtered = f->shapesFiltered;
	float g = b2Length( f->worldGravity );
	b2Vec2 up = g > 0.0f ? b2MulSV( -1.0f / g, f->worldGravity ) : b2Vec2_zero;
	float spray = 0.4f * f->restDensity;
	const b2fShapeBins* bins = &f->shapeBins;

	for ( int chunk = start; chunk < end; ++chunk )
	{
		int first = (int)( (int64_t)f->activeCount * chunk / B2F_CHUNK_COUNT );
		int last = (int)( (int64_t)f->activeCount * ( chunk + 1 ) / B2F_CHUNK_COUNT );
		for ( int i = first; i < last; ++i )
		{
			// Asleep, a particle touches no awake body and holds still against the rest
			if ( f->asleep[i] != 0 )
			{
				continue;
			}
			bool unsettled = f->sleepTime[i] < B2_TIME_TO_SLEEP;

			// The particle's mass goes with its area. What a patch needs of the liquid around its body is the density
			// its buoyancy goes by, and how high the liquid stands on the body, against gravity, which is also the share
			// under that the caller reads.
			const b2fLiquid* liquid = f->liquids + f->liquid[i];
			const b2LiquidDef* def = &liquid->def;
			float ratio = f->size[i] / fineSize, density = b2fDensity( f, i ), m = liquid->mass * ratio * ratio * ( density / def->density ), margin = 0.5f * b2fLatticeSize( f->size[i] );
			float inset = BoundsInset( f, margin );
			float friction = def->friction, added = def->tuning.addedMass;
			float buoyantDensity = def->tuning.buoyancyAssist * density * def->gravityScale;

			const b2fContact* contacts = f->contacts + B2F_CONTACTS_PER_PARTICLE * i;
			for ( int c = 0; c < f->contactCount[i]; ++c )
			{
				const b2fBody* body = f->bodies.data + contacts[c].bodyIndex;
				if ( body->awake )
				{
					float impulse = m * contacts[c].move * inv;
					float slide = m * contacts[c].slide * inv;
					float impulseX = -impulse * contacts[c].normalX + slide * contacts[c].normalY;
					float impulseY = -impulse * contacts[c].normalY - slide * contacts[c].normalX;
					float rx = (float)( f->pos[i].x - body->center.x ), ry = (float)( f->pos[i].y - body->center.y );
					b2fReaction* reaction = ChunkReaction( f, chunk, contacts[c].bodyIndex );
					reaction->x += impulseX;
					reaction->y += impulseY;
					reaction->angular += rx * impulseY - ry * impulseX;
					reaction->unsettled += unsettled ? 1.0f : 0.0f;
					int nearest = NearestContact( contacts, f->contactCount[i], c );
					float share = nearest >= 0 ? contacts[nearest].share : 0.0f;
					if ( share > 0.0f )
					{
						reaction->wetMass += m;
						reaction->wetDensity += m * buoyantDensity;

						// Only the row against the body: counting every particle within reach made a face with two
						// rows beside it weigh twice one with a thin film
						if ( share > 0.5f )
						{
							reaction->wetLength += f->size[i];
							reaction->wetNormalX += f->size[i] * contacts[c].normalX;
							reaction->wetNormalY += f->size[i] * contacts[c].normalY;
						}

						// The level of the liquid on the body. Liquid lying on an upward face, such as a film or a
						// splash on top of a floating body, is not the level.
						float facing = contacts[c].normalX * up.x + contacts[c].normalY * up.y;
						if ( f->rho[i] >= spray && facing < B2F_TOP_FACING )
						{
							float top = rx * up.x + ry * up.y + 0.5f * f->size[i] - body->low;
							reaction->wetTop = top > reaction->wetTop ? top : reaction->wetTop;
						}
					}

					// Added mass counts only the liquid's motion along the contact normal, the motion the body pushes it
					// with, as Causin et al. 2005's added-mass operator (Eq. 13-14) and Banks et al. 2018's interface
					// condition (Eq. 17, 29) do. A face turning about the centre moves the liquid along its normal, so
					// a box has added inertia; a circle's normal runs through its centre, so it has none.
					share = added > 0.0f && body->motion.invMass > 0.0f ? share : 0.0f;
					if ( share > 0.0f )
					{
						float lump = m * added * share;
						float nx = contacts[nearest].normalX, ny = contacts[nearest].normalY, nw = rx * ny - ry * nx;
						reaction->addedXX += lump * nx * nx;
						reaction->addedXY += lump * nx * ny;
						reaction->addedYY += lump * ny * ny;
						reaction->addedXW += lump * nx * nw;
						reaction->addedYW += lump * ny * nw;
						reaction->addedWW += lump * nw * nw;
					}
				}
				else if ( body->fixed == false && unsettled )
				{
					// A sleeping body feels nothing, but liquid within its reach that has not been still for
					// B2_TIME_TO_SLEEP wakes it after the step. Still liquid, awake or asleep, lets it sleep on.
					ChunkReaction( f, chunk, contacts[c].bodyIndex )->wetMass += m;
				}
			}

			// The shapes whose bounds could hold the particle, in order. A push that carries it into another square
			// leaves it on this square's list. Pushes are short next to a square, and in the test scenes none brought a
			// particle into the bounds of a shape missing from the list.
			// The last push out of a shape of a moving body, and whether a shape of a higher rank pushed against it
			// after: the particle is then pinched between them, in a gap narrower than it
			const b2fShape* pinchShape = NULL;
			int pinchRank = 0;
			b2Vec2 pinchNormal = b2Vec2_zero, fixedNormal = b2Vec2_zero;
			bool pinched = false;
			// Whether a soft body moved it. Its way out can be long, and lead into a wall
			bool sent = false;
			// How far the particle was moved out of shapes it was already inside, which gives it no speed. Kept apart from
			// its last position until the end, since that is where the paths below start.
			b2Vec2 extracted = b2Vec2_zero;
			// The speed of the shapes that moved it, each times how far it did, and the sum of how far
			b2Vec2 carrying = b2Vec2_zero;
			float carried = 0.0f;

			int bin = BinOf( bins, f->pos[i].x, f->pos[i].y );
			for ( int k = bins->start.data[bin], binEnd = bins->start.data[bin + 1]; k < binEnd; ++k )
			{
				int si = bins->shapes.data[k];
				const b2fShape* s = f->shapes.data + si;
				b2fCoord x = f->pos[i].x, y = f->pos[i].y;
				// A circle or a polygon pushes only within margin. A segment, a capsule or a thin polygon also turns
				// back a path that crossed it this substep, which can end further behind it, so those keep the bounds
				// of the farthest reach.
				const b2fBody* body = f->bodies.data + s->bodyIndex;
				bool thin = ( s->thin || sent ) && body->outlineCount == 0;
				bool plain = s->type == b2_circleShape || ( s->type == b2_polygonShape && thin == false );
				if ( OutsideBounds( s, x, y, plain ? inset : 0.0f ) )
				{
					continue;
				}

				// The push out of the shape, friction and their reaction on the body find shapes themselves rather
				// than from the contacts, so they skip a shape the particle's liquid passes through here
				if ( filtered && ( s->liquids >> f->liquid[i] & 1u ) == 0 )
				{
					continue;
				}

				b2Pos world = { x, y };
				b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( world, body->origin ) );
				float distance = 0.0f;
				b2Vec2 normal = b2Vec2_zero;
				bool crossed = false;

				// A small particle keeps only half its size from a surface, so a fast one can pass a segment or a thin
				// capsule within one substep and come out behind it, where the push would carry it on through. If its
				// path this substep cuts the segment, or the capsule's core, it goes back to the side it came from. A
				// chain segment collides on its right side only, so only a path from there counts. The path is taken
				// in the shape's frame: from where the particle was, against the body where it was then, to where the
				// particle is, against the body now. Both against the body now, a segment moving more than the margin a
				// substep seemed to be crossed by every particle it pushed ahead of it.
				if ( s->type == b2_segmentShape || s->type == b2_chainSegmentShape || s->type == b2_capsuleShape )
				{
					b2Vec2 before = b2InvRotateVector( body->startRotation, b2SubPos( f->prev[i], body->startOrigin ) );
					b2Vec2 edge = b2Sub( s->p2, s->p1 );
					float sideBefore = b2Cross( b2Sub( before, s->p1 ), edge ), sideNow = b2Cross( b2Sub( local, s->p1 ), edge );
					float length2 = b2Dot( edge, edge );
					bool cuts = s->type == b2_chainSegmentShape ? sideBefore >= 0.0f && sideNow < 0.0f
																: ( sideBefore > 0.0f && sideNow < 0.0f ) || ( sideBefore < 0.0f && sideNow > 0.0f );
					if ( cuts && length2 > 0.0f )
					{
						b2Vec2 cut = b2Lerp( before, local, sideBefore / ( sideBefore - sideNow ) );
						float along = b2Dot( b2Sub( cut, s->p1 ), edge ) / length2;
						if ( along >= 0.0f && along <= 1.0f )
						{
							// Signed along the normal on the side the particle came from, so negative
							float sign = sideBefore >= 0.0f ? 1.0f : -1.0f, length = sqrtf( length2 );
							distance = sign * sideNow / length - s->radius;
							normal = b2MulSV( sign / length, b2RightPerp( edge ) );
							crossed = true;
						}
					}
				}

				// A polygon thinner than a particle spacing: a fast particle can land past its middle, where the
				// nearest face is the far one, or pass it whole. If its path this substep entered through a face other
				// than the one the distance finds, or the distance finds none, it goes back out of the face it came in
				// by. The path is taken in the shape's frame as for a segment. So does one a soft body sent into any polygon:
				// where a wall stands on a floor, each pushed such particles into the other for good.
				if ( s->type == b2_polygonShape && thin )
				{
					b2Vec2 before = b2InvRotateVector( body->startRotation, b2SubPos( f->prev[i], body->startOrigin ) );
					const b2Polygon* polygon = &s->polygon;
					float earliest = 2.0f, entryDistance = 0.0f;
					b2Vec2 entryNormal = b2Vec2_zero;
					for ( int e = 0; e < polygon->count; ++e )
					{
						b2Vec2 v = polygon->vertices[e], n = polygon->normals[e];
						float sideBefore = b2Dot( n, b2Sub( before, v ) ), sideNow = b2Dot( n, b2Sub( local, v ) );
						if ( sideBefore < 0.0f || sideNow >= 0.0f )
						{
							continue;
						}
						float t = sideBefore / ( sideBefore - sideNow );
						b2Vec2 edge = b2Sub( polygon->vertices[e + 1 < polygon->count ? e + 1 : 0], v );
						float along = b2Dot( b2Sub( b2Lerp( before, local, t ), v ), edge ) / b2Dot( edge, edge );
						if ( along >= 0.0f && along <= 1.0f && t < earliest )
						{
							earliest = t;
							entryDistance = sideNow - s->radius;
							entryNormal = n;
						}
					}
					if ( earliest <= 1.0f )
					{
						bool found = b2fShapeDistance( s, local, &distance, &normal );
						if ( found == false || distance >= margin || b2Dot( normal, entryNormal ) < 0.999f )
						{
							distance = entryDistance;
							normal = entryNormal;
							crossed = true;
						}
					}
				}

				// Behind a chain segment, which has no inside to push a particle out of
				if ( crossed == false && ( b2fShapeDistance( s, local, &distance, &normal ) == false || distance >= margin ) )
				{
					continue;
				}
				if ( body->outlineCount > 0 )
				{
					OutlineDistance( f, body, local, &distance, &normal );
					if ( distance >= margin )
					{
						continue;
					}
					sent = true;
				}

				b2Vec2 n = b2RotateVector( body->motion.rotation, normal );
				float push = margin - distance;
				float moveX = push * n.x, moveY = push * n.y;

				// Wet friction, as in Clavet et al. 2005 section 6.1: a fixed share of the sliding speed along the
				// surface goes, however hard the particle is pressed. Friction that grew with the push held particles
				// pressed under heavy liquid or a heavy body in place, so a film one particle thick never drained.
				b2Vec2 r = b2SubPos( world, body->center );
				float w = body->motion.angularVelocity;
				float bodyVx = body->motion.linearVelocity.x - w * r.y;
				float bodyVy = body->motion.linearVelocity.y + w * r.x;
				float relX = (float)( x + moveX - f->prev[i].x ) * inv - bodyVx;
				float relY = (float)( y + moveY - f->prev[i].y ) * inv - bodyVy;
				relX -= extracted.x * inv;
				relY -= extracted.y * inv;
				float normalSpeed = relX * n.x + relY * n.y;
				float tangentX = relX - normalSpeed * n.x, tangentY = relY - normalSpeed * n.y;
				float held = f->wetFriction[f->liquid[i]];
				if ( f->grainLiquids >> f->liquid[i] & 1u )
				{
					// Sand rubs by Coulomb's law instead: all of the sliding, up to friction times the push
					float slip = h * sqrtf( tangentX * tangentX + tangentY * tangentY );
					held = slip > friction * push ? friction * push / slip : 1.0f;
				}
				moveX -= h * held * tangentX;
				moveY -= h * held * tangentY;

				f->pos[i].x = x + moveX;
				f->pos[i].y = y + moveY;

				// Only the push that stops the particle's motion into the shape changes speeds, as the collision impulse of
				// Clavet et al. 2005 (Algorithm 6), and the body takes it, and friction's. The rest extracts a particle that
				// was already inside, a position correction that neither the body nor the particle feels, as in Becker et al.
				// 2009 (section III-C). A body given the whole push took what particles inside it never carried in: a crate on
				// tiles rocked for good, and a shape that started colliding inside liquid was thrown out of it. A particle
				// given it, as Clavet's is, left at its depth a substep, 24 m/s for 10 cm, where a blade passed through the
				// arm that held it.
				float inX = (float)( x - f->prev[i].x ) * inv - bodyVx - extracted.x * inv;
				float inY = (float)( y - f->prev[i].y ) * inv - bodyVy - extracted.y * inv;
				float inward = -( inX * n.x + inY * n.y ) * h;
				inward = inward > 0.0f ? inward : 0.0f;
				float excess = push < inward ? 0.0f : push - inward;
				extracted = b2MulAdd( extracted, excess, n );
				carrying = b2MulAdd( carrying, excess, ( b2Vec2 ){ bodyVx, bodyVy } );
				carried += excess;
				if ( body->awake )
				{
					float reactX = moveX - excess * n.x, reactY = moveY - excess * n.y;
					float impulseX = -m * reactX * inv, impulseY = -m * reactY * inv;
					b2fReaction* reaction = ChunkReaction( f, chunk, s->bodyIndex );
					reaction->x += impulseX;
					reaction->y += impulseY;
					reaction->angular += r.x * impulseY - r.y * impulseX;
				}

				int rank = PushRank( body );
				if ( pinchShape != NULL && rank > pinchRank && b2Dot( n, pinchNormal ) < 0.0f )
				{
					pinched = true;
					fixedNormal = n;
				}
				if ( rank < 2 )
				{
					pinchShape = s;
					pinchRank = rank;
					pinchNormal = n;
					pinched = false;
				}
			}

			// Being moved out gives no speed, but it stops what speed the particle has against it, seen from the shapes that
			// moved it. One shape has already stopped that. In a gap that narrows between two bodies their pushes nearly
			// cancel, and what is left of them put a wedged particle back every substep while it kept its speed into the gap
			// for good, which kept the pool around it awake.
			float extracted2 = b2LengthSquared( extracted );
			if ( settling == false && extracted2 > 0.0f )
			{
				b2Vec2 motion = b2Sub( b2SubPos( f->pos[i], f->prev[i] ), extracted );
				motion = b2MulSub( motion, h / carried, carrying );
				float stopped = b2ClampFloat( -b2Dot( motion, extracted ) / extracted2, 0.0f, 1.0f );
				f->prev[i] = b2OffsetPos( f->prev[i], b2MulSV( 1.0f - stopped, extracted ) );
			}

			// Pinched and left inside the shape that pushed it first: out sideways, and at rest. Its velocity is that
			// of pushes fighting each other: kept, it carried the particle back in by the next substep, so pinched
			// particles stayed inside the crates of findings 88 for good, and given the squeeze as well it threw
			// them out at a margin a substep, 8.5 m/s.
			if ( pinched )
			{
				const b2fBody* body = f->bodies.data + pinchShape->bodyIndex;
				b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( f->pos[i], body->origin ) );
				float distance;
				b2Vec2 normal;
				bool inside = body->outlineCount > 0 ? OutlineDistance( f, body, local, &distance, &normal )
													 : b2fShapeDistance( pinchShape, local, &distance, &normal ) && distance < 0.0f;
				if ( inside )
				{
					b2Vec2 move = SqueezeOut( f, bins, pinchShape, pinchRank, f->pos[i], b2RightPerp( fixedNormal ), margin, f->liquid[i] );
					f->pos[i].x += move.x;
					f->pos[i].y += move.y;
					f->prev[i] = f->pos[i];
				}
			}
		}
	}
}

static void CollideTask( int start, int end, int worker, void* context )
{
	(void)worker;
	CollideChunks( context, start, end, false );
}

static void CollideHeldTask( int start, int end, int worker, void* context )
{
	(void)worker;
	CollideChunks( context, start, end, true );
}

// The open side of a body's outline: the mean outward normal of where liquid is against it, which is nothing with
// liquid all the way round, less the parts facing shapes forces do not move that the body is close to. Up when no
// liquid is against it.
static b2Vec2 OpenSide( const b2fFluid* f, const b2fBody* body, const b2fReaction* total, b2Vec2 up )
{
	b2Vec2 gap = total->wetLength > 0.0f ? b2MulSV( 1.0f / total->wetLength, ( b2Vec2 ){ total->wetNormalX, total->wetNormalY } ) : up;
	for ( int i = body->firstPatch; i < body->firstPatch + body->patchCount; ++i )
	{
		b2Vec2 normal = { f->patches.data[i].normalX, f->patches.data[i].normalY };
		float along = b2Dot( gap, normal );
		if ( along > 0.0f )
		{
			gap = b2MulSub( gap, along, normal );
		}
	}
	return gap;
}

// Signed area of a polygon, positive counterclockwise
static float PolygonArea( const b2Vec2* points, int count )
{
	float area = 0.0f;
	for ( int i = 0; i < count; ++i )
	{
		b2Vec2 a = points[i], b = points[i + 1 < count ? i + 1 : 0];
		area += a.x * b.y - b.x * a.y;
	}
	return 0.5f * area;
}

// The part of a convex polygon where dot(p, normal) < level, by one Sutherland-Hodgman pass, into clipped, which takes
// count + 1 points. Returns the area of the whole and sets below to the area of that part.
static float CutPolygon( const b2Vec2* points, int count, b2Vec2 normal, float level, b2Vec2* clipped, float* below )
{
	int kept = 0;
	for ( int i = 0; i < count; ++i )
	{
		b2Vec2 a = points[i], b = points[i + 1 < count ? i + 1 : 0];
		float da = b2Dot( a, normal ) - level, db = b2Dot( b, normal ) - level;
		if ( da < 0.0f )
		{
			clipped[kept++] = a;
		}
		if ( ( da < 0.0f ) != ( db < 0.0f ) )
		{
			clipped[kept++] = b2Lerp( a, b, da / ( da - db ) );
		}
	}
	*below = kept >= 3 ? b2AbsFloat( PolygonArea( clipped, kept ) ) : 0.0f;
	return b2AbsFloat( PolygonArea( points, count ) );
}

// A capsule's ends, drawn as this many segments each when its area is cut
#define B2F_CAP_SEGMENTS 8

// The liquid's surface beside the body as a line, from its centre of mass where the substep has it: points r below
// it have dot(r, normal) < level. Through the two sides FindSurfaces found, or level with the one side, from where the
// step started the body, which has moved since.
static void SurfaceLine( const b2fBody* body, b2Vec2 up, b2Vec2* normal, float* level )
{
	b2Vec2 across = { up.y, -up.x };
	b2Vec2 moved = { (float)( body->center.x - body->transform.p.x ), (float)( body->center.y - body->transform.p.y ) };
	float movedAcross = b2Dot( moved, across ), movedUp = b2Dot( moved, up );
	if ( body->surfaceSides == 3 )
	{
		// The strips lie on opposite sides of the body, so the two points are at least its width apart
		float slope = ( body->surfaceUp[1] - body->surfaceUp[0] ) / ( body->surfaceAcross[1] - body->surfaceAcross[0] );
		*normal = b2MulSub( up, slope, across );
		*level = body->surfaceUp[0] - movedUp - slope * ( body->surfaceAcross[0] - movedAcross );
		return;
	}
	*normal = up;
	*level = body->surfaceUp[body->surfaceSides == 1 ? 0 : 1] - movedUp;
}

// The share of the body's area below a line, as Chentanez and Müller 2010 take buoyancy from the volume of a body
// below the water's surface (Eq. 14): each of its shapes cut where dot(r, normal) < level, r from the centre of mass.
// Polygons are cut without their rounding and a capsule's ends as B2F_CAP_SEGMENTS segments each; the share is of the
// same outlines, so it reads 1 for a body under the line and 0 for one over it. Below zero for a body with no area,
// such as one of segments.
static float AreaShare( const b2fFluid* f, const b2fBody* body, b2Vec2 normal, float level )
{
	b2Rot q = body->motion.rotation;
	b2Vec2 offset = b2RotateVector( q, body->motion.localCenter );
	float whole = 0.0f, below = 0.0f;
	for ( int k = 0; k < body->shapeCount; ++k )
	{
		const b2fShape* shape = f->shapes.data + f->bodyShapes.data[body->firstShape + k];
		b2Vec2 points[2 * B2F_CAP_SEGMENTS + 2 > B2_MAX_POLYGON_VERTICES ? 2 * B2F_CAP_SEGMENTS + 2 : B2_MAX_POLYGON_VERTICES];
		b2Vec2 clipped[sizeof( points ) / sizeof( points[0] ) + 1];
		int count = 0;
		if ( shape->type == b2_circleShape )
		{
			// A circle's segment below a line at signed distance t from its centre, t positive with the centre below
			float r = shape->radius, area = B2_PI * r * r;
			b2Vec2 c = b2Sub( b2RotateVector( q, shape->p1 ), offset );
			float t = ( level - b2Dot( c, normal ) ) / b2Length( normal );
			t = b2ClampFloat( t, -r, r );
			whole += area;
			// The segment above is r^2 acos(t / r) - t sqrt(r^2 - t^2), with acos through b2Atan2 rather than the C
			// library's acosf, which rounds differently from one platform to the next
			float h = sqrtf( r * r - t * t );
			below += area - ( r * r * b2Atan2( h, t ) - t * h );
			continue;
		}
		if ( shape->type == b2_polygonShape )
		{
			count = shape->polygon.count;
			for ( int v = 0; v < count; ++v )
			{
				points[v] = b2Sub( b2RotateVector( q, shape->polygon.vertices[v] ), offset );
			}
		}
		else if ( shape->type == b2_capsuleShape )
		{
			b2Vec2 c1 = b2Sub( b2RotateVector( q, shape->p1 ), offset ), c2 = b2Sub( b2RotateVector( q, shape->p2 ), offset );
			b2Vec2 axis = b2Normalize( b2Sub( c2, c1 ) ), side = b2LeftPerp( axis );
			for ( int e = 0; e < 2; ++e )
			{
				// Half a turn round each end, from one side to the other, counterclockwise
				b2Vec2 c = e == 0 ? c2 : c1, start = e == 0 ? b2Neg( side ) : side;
				for ( int v = 0; v <= B2F_CAP_SEGMENTS; ++v )
				{
					float angle = B2_PI * (float)v / (float)B2F_CAP_SEGMENTS;
					b2Vec2 turned = b2RotateVector( b2MakeRot( angle ), start );
					points[count++] = b2MulAdd( c, shape->radius, turned );
				}
			}
		}
		else
		{
			continue;
		}
		float part;
		whole += CutPolygon( points, count, normal, level, clipped, &part );
		below += part;
	}
	if ( whole <= 0.0f )
	{
		return -1.0f;
	}
	float share = below / whole;
	return share < 0.0f ? 0.0f : ( share > 1.0f ? 1.0f : share );
}

// The share of the body under liquid: its area below the liquid's surface beside it (FindSurfaces, AreaShare), or with
// no liquid found beside it, below a level line at the liquid's level on it (wetTop), as in a container barely wider
// than the body. The level alone, the highest particle against the body over its height, used before (findings 39),
// left out liquid on faces within 60 degrees of up, and so read a box turned 30 to 60 degrees as about half under and
// circles and capsules low (findings 69, 98). A body with no area, such as one of segments, has none under.
// With layers found beside the body, weight is set to the weight of the liquid it displaces over its area and g: each layer's buoyant density times the share of the body's area in it, between
// lines parallel to the surface line at the layers' depths, the lowest layer reaching down past the body. That is
// Chentanez and Müller's g ρ (η - y) of Eq. 14 with the pressure of a column of layers, Σ ρ_k g t_k, in place of one
// liquid's, which sums over the body to Σ ρ_k g V_k, and layered is set. Otherwise layered is cleared, and the buoyant
// density is the mean over the particles touching the body (b2fReaction::wetDensity). Either may be NULL.
static float SubmergedShare( const b2fFluid* f, const b2fBody* body, const b2fReaction* total, b2Vec2 up, bool* layered, float* weight )
{
	b2Vec2 normal = up;
	float level = body->low + total->wetTop;
	if ( body->surfaceSides != 0 )
	{
		SurfaceLine( body, up, &normal, &level );
	}
	float share = AreaShare( f, body, normal, level );
	share = share > 0.0f ? share : 0.0f;
	if ( layered != NULL )
	{
		*layered = body->surfaceSides != 0 && body->layerCount > 0 && share > 0.0f;
		if ( *layered )
		{
			// The share above each layer's bottom less the share above the one before it
			float above = share, sum = 0.0f;
			for ( int k = 0; k < body->layerCount; ++k )
			{
				float below = k + 1 < body->layerCount ? AreaShare( f, body, normal, level - body->layerDepth[k] ) : 0.0f;
				below = below > 0.0f ? below : 0.0f;
				sum += body->layerDensity[k] * ( above - below );
				above = below;
			}
			*weight = sum;
		}
	}
	return share;
}

// Liquid cannot fill a gap narrower than a few particles, so a body touching or nearly touching something misses the
// liquid's push on that side. Still liquid pushes on a body with the weight of the liquid it displaces, Archimedes'
// principle, whatever the depth, and does not turn it. So the gap gives what the particles' push falls short of that,
// along the direction away from the other shape: a body lighter than the liquid lifts off, a heavier one stays down,
// and as particles fill the gap their push takes over and this fades. Reading the pressure in the gap from the depth
// instead had to be right to a few percent of that pressure, many times the body's buoyancy in deep liquid, to tell
// the two apart. It never pulls. The share of the body under liquid is the one b2Body_GetLiquidState
// reports.
static void ApplyPatches( b2fFluid* f, b2fReaction* totals )
{
	float g = b2Length( f->worldGravity );
	if ( g == 0.0f )
	{
		return;
	}
	b2Vec2 up = b2MulSV( -1.0f / g, f->worldGravity );

	for ( int bodyIndex = 0; bodyIndex < f->bodies.count; ++bodyIndex )
	{
		const b2fBody* body = f->bodies.data + bodyIndex;
		b2fReaction* total = totals + bodyIndex;
		float height = body->high - body->low;
		if ( body->awake == false || body->motion.invMass == 0.0f || total->wetMass <= 0.0f || height <= 0.0f )
		{
			continue;
		}

		// The weight of the liquid the body displaces, over g, and the same with nine tenths under counted as whole.
		// Nothing to make up where that is none: a body touching only liquid that makes up no buoyancy still gets the
		// layers' beside it.
		bool layered;
		float weight = 0.0f;
		float share = SubmergedShare( f, body, total, up, &layered, &weight );
		if ( layered ? weight <= 0.0f : total->wetDensity <= 0.0f )
		{
			continue;
		}
		float lift, full;
		if ( layered )
		{
			lift = weight * body->area * g * f->h;
			full = share > 0.9f ? lift / share : lift;
		}
		else
		{
			lift = total->wetDensity / total->wetMass * body->area * share * g * f->h;
			full = total->wetDensity / total->wetMass * body->area * g * f->h * ( share > 0.9f ? 1.0f : share );
		}
		float needX = lift * up.x - total->x, needY = lift * up.y - total->y, needAngular = -total->angular;
		float arm = 0.5f * sqrtf( body->area );

		// Settled particles lock together like packed grains and can hold a body whose weight and buoyancy differ by
		// a tenth in place, anywhere in the liquid. A body with liquid all the way round that is nearly still gets
		// its buoyancy exactly, up or down, so it cannot hang there. Once it moves the particles' push takes over,
		// which is what slows it. A body at the surface or with a dry side, such as a hull, is left to the particles.
		// A crate afloat with its top dry has a third of its outline open, and a hull more. A small body has few
		// particles against it, so up to a tenth open still counts as all the way round. The side facing a shape the
		// body is close to is shut, not open: liquid would be there if it fitted.
		float open = b2Length( OpenSide( f, body, total, up ) );
		float round = open < 0.1f ? 1.0f : ( 0.25f - open ) / 0.15f;
		float still = 1.0f - b2Length( body->motion.linearVelocity ) / B2F_STILL_SPEED;
		if ( round > 0.0f && still > 0.0f )
		{
			// With liquid over nine tenths of its height all of it counts as under, since the estimate above is only
			// good to a few percent. A crate standing in shallow liquid has its sides wet and counts for what is under.
			float impulse = round * still * ( full - total->x * up.x - total->y * up.y );
			total->x += impulse * up.x;
			total->y += impulse * up.y;
			needX -= impulse * up.x;
			needY -= impulse * up.y;

			// Buoyancy acts at the centre of the body's area, and still liquid turns the body no other way. A wedge
			// of locked particles under a heavy crate otherwise propped it up on one edge.
			float turn = round * still * ( full * ( body->buoyancyArm.x * up.y - body->buoyancyArm.y * up.x ) - total->angular );
			total->angular += turn;
			needAngular -= turn;
		}

		for ( int i = body->firstPatch; i < body->firstPatch + body->patchCount; ++i )
		{
			const b2fPatch* patch = f->patches.data + i;
			b2Vec2 normal = { patch->normalX, patch->normalY };

			float impulse = needX * normal.x + needY * normal.y;
			if ( impulse <= 0.0f )
			{
				continue;
			}

			float impulseX = impulse * normal.x, impulseY = impulse * normal.y;
			float angular = needAngular < -impulse * arm ? -impulse * arm : ( needAngular > impulse * arm ? impulse * arm : needAngular );
			total->x += impulseX;
			total->y += impulseY;
			total->angular += angular;
			needX -= impulseX;
			needY -= impulseY;
			needAngular -= angular;
		}
	}
}

// What b2Body_GetLiquidState reports, summed over the step: the liquid's push once patches are applied, before added
// mass shares the body's change of motion with the liquid, and the share of the body under liquid, the one patches
// use, and all of it with liquid all the way round. Nothing here feeds back into the liquid or the bodies, except
// sleep: an awake body with liquid within reach does not fall asleep this step, and a sleeping one wakes after it
// (b2fWakeReached).
static void RecordReactions( b2fFluid* f, const b2fReaction* totals )
{
	float g = b2Length( f->worldGravity );
	b2Vec2 up = g > 0.0f ? b2MulSV( -1.0f / g, f->worldGravity ) : b2Vec2_zero;
	for ( int i = 0; i < f->bodies.count; ++i )
	{
		b2fBody* body = f->bodies.data + i;
		const b2fReaction* total = totals + i;
		// Liquid that has not been still: a sleeping body gets wetMass only from such liquid
		body->reached = body->reached || ( body->awake ? total->unsettled > 0.0f : total->wetMass > 0.0f );
		if ( body->awake == false )
		{
			continue;
		}

		body->stepImpulse.x += total->x;
		body->stepImpulse.y += total->y;
		body->stepAngular += total->angular;
		if ( total->wetMass <= 0.0f )
		{
			continue;
		}

		// Liquid in reach that has not been still for B2_TIME_TO_SLEEP keeps a body moved by forces from sleeping.
		// Box2D adds the step's time to sleepTime after the substeps, and puts an island to sleep only once each of
		// its bodies has been slow for B2_TIME_TO_SLEEP, so the body and its island stay awake until that long after
		// such liquid last reached it. A body floating in moving liquid can move slower than the sleep threshold, but
		// the liquid holds it up only while it is awake; asleep it is a wall that feels nothing. Without this it
		// slept for a step and was woken about once a second. Once the liquid round it is still, Box2D's own
		// threshold and timer decide, the liquid falls asleep round the sleeping body (fluid_sleep.c), and the two
		// sleep together until moving liquid reaches the body or the body wakes, which wakes the liquid it touches.
		if ( body->fixed == false && total->unsettled > 0.0f )
		{
			b2Array_Get( f->world->bodies, body->id.index1 - 1 )->sleepTime = 0.0f;
		}

		// Without gravity there is no under, and only liquid all round counts
		body->stepWet = true;
		float share = g > 0.0f ? SubmergedShare( f, body, total, up, NULL, NULL ) : 0.0f;
		body->stepSubmerged += b2Length( OpenSide( f, body, total, up ) ) < 0.1f ? 1.0f : share;
	}
}

// The liquid's push, an impulse, waits on the fluid's body and goes to Box2D just before the next substep integrates
// velocities, rather than straight into the body's velocity. Within a step that changes nothing: the push added after
// a substep's contact solve reached the next substep's solve either way. What changes is where the step ends. The
// last substep's push no longer sits in the velocity at the end of the step, where it skipped no contact solve but
// went through Box2D's restitution, its end-of-step finalize (the sleep test and the fast-body check) and whatever
// the caller read; it lands at the start of the next step instead (b2PrepareFluid). So the velocity the step ends on
// is the one Box2D moves the body with. Before, a body the liquid pressed against a contact, a floor, a wall or another
// body, ended every step on a velocity the next substep's contacts undid: nothing moved, but the sleep test read it
// and the body and the liquid round it never slept, and a body floating free reported g times the substep (findings
// 56, 98). A velocity or transform the caller sets between steps still gets the last push added at the next step, as
// Box2D adds a force the caller applied; a held crate stays still that way.
static void ApplyImpulse( b2fBody* body, b2Vec2 impulse, float angularImpulse )
{
	body->pendingImpulse = b2Add( body->pendingImpulse, impulse );
	body->pendingAngular += angularImpulse;
}

// Hands each awake body the liquid's push from the last substep, before Box2D integrates the next one, and between
// steps before the next step gathers the bodies. A body Box2D put to sleep at the end of the step, one the caller made
// static or kinematic, or one the caller destroyed, drops it: asleep its velocity is zero anyway.
void b2fApplyPending( b2fFluid* f )
{
	b2World* world = f->world;
	for ( int i = 0; i < f->bodies.count; ++i )
	{
		b2fBody* body = f->bodies.data + i;
		if ( body->pendingImpulse.x == 0.0f && body->pendingImpulse.y == 0.0f && body->pendingAngular == 0.0f )
		{
			continue;
		}
		int id = body->id.index1 - 1;
		b2Body* source = id < world->bodies.count ? b2Array_Get( world->bodies, id ) : NULL;
		// The body's mass now, not when the push was worked out: the caller may have made it kinematic or changed its
		// shapes between steps, and a body forces do not move takes no push
		if ( source != NULL && source->generation == body->id.generation && source->setIndex == b2_awakeSet &&
			 source->type == b2_dynamicBody )
		{
			const b2BodySim* sim = b2GetBodySim( world, source );
			b2BodyState* state = b2GetBodyState( world, source );
			state->linearVelocity = b2MulAdd( state->linearVelocity, sim->invMass, body->pendingImpulse );
			state->angularVelocity += sim->invInertia * body->pendingAngular;
		}
		body->pendingImpulse = b2Vec2_zero;
		body->pendingAngular = 0.0f;
	}
}

// The body and the liquid within its reach take the change of the body's motion this substep together: the
// liquid's push, and what Box2D added since the last substep. The liquid counts along each contact normal only
// (Causin et al. 2005, Eq. 19: the structure's mass plus the added mass, solved as one; Banks et al. 2018, Eq. 30).
// A light body then speeds up about as a body in liquid does, rather than as one in air pushed by the liquid, and
// the liquid near it is pushed along. A body floating or resting at a steady speed has no change of motion to share,
// so nothing changes for it. The body's mass and inertia plus the added mass give a 3x3 solve, which keeps momentum.
static void Respond( b2fBody* body, const b2fReaction* total )
{
	const b2fMotion* motion = &body->motion;
	body->sharing = false;
	if ( motion->invMass == 0.0f || total->addedXX + total->addedYY <= 0.0f )
	{
		if ( total->x != 0.0f || total->y != 0.0f || total->angular != 0.0f )
		{
			ApplyImpulse( body, ( b2Vec2 ){ total->x, total->y }, total->angular );
			body->lastVelocity = b2MulAdd( body->lastVelocity, motion->invMass, ( b2Vec2 ){ total->x, total->y } );
			body->lastAngularVelocity += motion->invInertia * total->angular;
		}
		return;
	}

	// The impulse that gives the body the motion it has now from the last substep's, plus the liquid's push
	float bodyMass = 1.0f / motion->invMass;
	float bodyInertia = motion->invInertia > 0.0f ? 1.0f / motion->invInertia : 0.0f;
	double px = total->x + bodyMass * body->solverDelta.x;
	double py = total->y + bodyMass * body->solverDelta.y;
	double pw = total->angular + bodyInertia * body->solverAngularDelta;

	// Solved in double: a body hundreds of times lighter than its added mass leaves the matrix nearly singular along
	// directions the liquid does not touch
	double a = bodyMass + total->addedXX, b = total->addedXY, c = total->addedXW;
	double d = bodyMass + total->addedYY, e = total->addedYW, g = bodyInertia + total->addedWW;
	double dvx, dvy, dw = 0.0;
	if ( motion->invInertia > 0.0f )
	{
		double minorX = d * g - e * e, minorY = b * g - e * c, minorW = b * e - d * c;
		double det = a * minorX - b * minorY + c * minorW;
		dvx = ( px * minorX - b * ( py * g - e * pw ) + c * ( py * e - d * pw ) ) / det;
		dvy = ( a * ( py * g - e * pw ) - px * minorY + c * ( b * pw - py * c ) ) / det;
		dw = ( a * ( d * pw - e * py ) - b * ( b * pw - py * c ) + px * minorW ) / det;
	}
	else
	{
		double det = a * d - b * b;
		dvx = ( px * d - b * py ) / det;
		dvy = ( a * py - b * px ) / det;
	}
	b2Vec2 dv = { (float)dvx, (float)dvy };

	b2Vec2 bodyDelta = b2Sub( dv, body->solverDelta );
	float bodyAngularDelta = motion->invInertia > 0.0f ? (float)dw - body->solverAngularDelta : 0.0f;
	ApplyImpulse( body, b2MulSV( bodyMass, bodyDelta ), bodyInertia * bodyAngularDelta );
	body->lastVelocity = b2Add( body->lastVelocity, bodyDelta );
	body->lastAngularVelocity += bodyAngularDelta;

	body->shareVelocity = dv;
	body->shareAngular = (float)dw;
	body->sharing = true;
}

// Each particle within reach of a body moves with the body's change of motion along its contact normal, in
// proportion to how much of it the added mass counted. Sliding past the body is left to friction.
static void ShareTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float h = f->h;
	for ( int i = start; i < end; ++i )
	{
		if ( f->asleep[i] != 0 )
		{
			continue;
		}
		float added = f->liquids[f->liquid[i]].def.tuning.addedMass;

		const b2fContact* contacts = f->contacts + B2F_CONTACTS_PER_PARTICLE * i;
		int count = f->contactCount[i];
		for ( int c = 0; c < count; ++c )
		{
			const b2fBody* body = f->bodies.data + contacts[c].bodyIndex;
			int nearest = body->sharing && added > 0.0f ? NearestContact( contacts, count, c ) : -1;
			float share = nearest >= 0 ? contacts[nearest].share : 0.0f;
			if ( share > 0.0f )
			{
				float rx = (float)( f->pos[i].x - body->center.x ), ry = (float)( f->pos[i].y - body->center.y );
				float nx = contacts[nearest].normalX, ny = contacts[nearest].normalY;
				float along = ( body->shareVelocity.x - body->shareAngular * ry ) * nx + ( body->shareVelocity.y + body->shareAngular * rx ) * ny;
				float scale = h * added * share * along;
				f->pos[i].x += scale * nx;
				f->pos[i].y += scale * ny;
			}
		}
	}
}

static void SetShapeBounds( b2fFluid* f );

// A body's motion part way through a step, from its sim, which holds where it was at the start of the step, and its
// state, which holds its velocity and how far it has moved since then. A sleeping body has no state and is still.
static void ReadMotion( b2World* world, b2fBody* body )
{
	const b2Body* source = b2Array_Get( world->bodies, body->id.index1 - 1 );
	b2SolverSet* set = b2Array_Get( world->solverSets, source->setIndex );
	const b2BodySim* sim = b2Array_Get( set->bodySims, source->localIndex );
	b2fMotion* motion = &body->motion;
	motion->localCenter = sim->localCenter;
	body->awake = source->setIndex == b2_awakeSet;
	if ( body->awake )
	{
		b2BodyState* state = b2Array_Get( set->bodyStates, source->localIndex );
		body->state = state;
		motion->center = b2OffsetPos( sim->center, state->deltaPosition );
		motion->rotation = b2NormalizeRot( b2MulRot( state->deltaRotation, sim->transform.q ) );
		motion->linearVelocity = state->linearVelocity;
		motion->angularVelocity = state->angularVelocity;
		motion->invMass = sim->invMass;
		motion->invInertia = sim->invInertia;
		return;
	}

	body->state = NULL;
	motion->center = sim->center;
	motion->rotation = sim->transform.q;
	motion->linearVelocity = b2Vec2_zero;
	motion->angularVelocity = 0.0f;
	motion->invMass = 0.0f;
	motion->invInertia = 0.0f;
}

void b2fUpdateBodies( b2fFluid* f )
{
	for ( int i = 0; i < f->bodies.count; ++i )
	{
		b2fBody* body = f->bodies.data + i;

		// Where the last substep left the body, or in the first, where the step starts it
		bool first = f->stepSubSteps <= 1;
		body->startOrigin = first ? body->transform.p : body->origin;
		body->startRotation = first ? body->transform.q : body->motion.rotation;
		ReadMotion( f->world, body );
		body->solverDelta = body->awake ? b2Sub( body->motion.linearVelocity, body->lastVelocity ) : b2Vec2_zero;
		body->solverAngularDelta = body->awake ? body->motion.angularVelocity - body->lastAngularVelocity : 0.0f;
		body->lastVelocity = body->motion.linearVelocity;
		body->lastAngularVelocity = body->motion.angularVelocity;
		b2Vec2 offset = b2RotateVector( body->motion.rotation, body->motion.localCenter );
		body->center = body->motion.center;
		body->origin = b2OffsetPos( body->center, b2Neg( offset ) );
		body->low = FLT_MAX;
		body->high = -FLT_MAX;
		body->buoyancyArm = body->area > 0.0f ? b2Sub( b2RotateVector( body->motion.rotation, b2MulSV( 1.0f / body->area, body->areaCenter ) ), offset ) : b2Vec2_zero;
	}

	SetShapeBounds( f );
}

// Every body where Box2D has it and still, as a wall that feels nothing, for passes that run outside a step
void b2fHoldBodies( b2fFluid* f )
{
	for ( int i = 0; i < f->bodies.count; ++i )
	{
		b2fBody* body = f->bodies.data + i;
		b2Body* source = b2Array_Get( f->world->bodies, body->id.index1 - 1 );
		const b2BodySim* sim = b2GetBodySim( f->world, source );
		b2WorldTransform transform = sim->transform;
		b2Vec2 localCenter = sim->localCenter;
		body->motion = ( b2fMotion ){ .rotation = transform.q, .localCenter = localCenter };
		body->state = NULL;
		body->origin = transform.p;
		body->center = b2OffsetPos( transform.p, b2RotateVector( transform.q, localCenter ) );
		body->motion.center = body->center;
		body->startOrigin = body->origin;
		body->startRotation = transform.q;
		body->awake = false;
		body->sharing = false;
		body->solverDelta = b2Vec2_zero;
		body->solverAngularDelta = 0.0f;
		body->low = FLT_MAX;
		body->high = -FLT_MAX;
		body->buoyancyArm = b2Vec2_zero;
	}
	SetShapeBounds( f );
}

// Every shape's bounds with its body where the substep has it, grown by the farthest a particle reaches, and every
// body's lowest and highest points
static void SetShapeBounds( b2fFluid* f )
{
	float g = b2Length( f->worldGravity );
	b2Vec2 up = g > 0.0f ? b2MulSV( -1.0f / g, f->worldGravity ) : b2Vec2_zero;

	f->shapeReach = f->maxRadius;
	for ( int i = 0; i < f->shapes.count; ++i )
	{
		b2fShape* s = f->shapes.data + i;
		b2fBody* body = f->bodies.data + s->bodyIndex;
		SetBounds( s, body->origin, body->motion.rotation, s->radius + f->shapeReach, body, up );
	}
}

// Marks the grid cells near each awake body that forces or a motion move: those within its shapes' bounds, grown by
// half the larger side of those bounds. Liquid there stays awake while the body is. Holding only the liquid touching a
// body left a crate floating in a gap of awake liquid a few particles wide between it and sleeping liquid, as stiff
// as a narrow tank, where it rocked without end, as it does in a real tank narrower than about twice its width. A cell
// is marked for the liquids the shapes near it collide with, so liquid a body passes through sleeps on around it.
static void MarkHeld( b2fFluid* f )
{
	f->holdMarked = false;
	if ( f->sleepOn == false )
	{
		return;
	}

	int width = f->grid.width, height = f->grid.height, cells = width * height;
	float inverse = 1.0f / f->grid.cell;
	for ( int i = 0; i < f->shapes.count; ++i )
	{
		const b2fShape* s = f->shapes.data + i;
		if ( f->bodies.data[s->bodyIndex].awake == false )
		{
			continue;
		}
		if ( f->holdMarked == false )
		{
			b2fGrowTable( &f->cellHold, cells - 1, 0 );
			b2fArray_ResizeGrow( f->cellHoldLiquids, f->cellHold.count );
			f->holdSerial += 1;
			f->holdMarked = true;
		}

		float grow = 0.5f * (float)( s->maxX - s->minX > s->maxY - s->minY ? s->maxX - s->minX : s->maxY - s->minY );
		float x0, x1, y0, y1;
		if ( f->grid.cut )
		{
			// Grown in the world, so the range does not reach across a cut gap into liquid far away
			x0 = b2fAxisCoord( &f->grid.ax, s->minX - grow );
			x1 = b2fAxisCoord( &f->grid.ax, s->maxX + grow );
			y0 = b2fAxisCoord( &f->grid.ay, s->minY - grow );
			y1 = b2fAxisCoord( &f->grid.ay, s->maxY + grow );
		}
		else
		{
			x0 = (float)( s->minX - f->grid.x ) * inverse - grow * inverse;
			x1 = (float)( s->maxX - f->grid.x ) * inverse + grow * inverse;
			y0 = (float)( s->minY - f->grid.y ) * inverse - grow * inverse;
			y1 = (float)( s->maxY - f->grid.y ) * inverse + grow * inverse;
		}
		if ( x1 < 0.0f || y1 < 0.0f || x0 >= (float)width || y0 >= (float)height )
		{
			continue;
		}
		int cx0 = x0 > 0.0f ? (int)x0 : 0, cy0 = y0 > 0.0f ? (int)y0 : 0;
		int cx1 = x1 < (float)( width - 1 ) ? (int)x1 : width - 1, cy1 = y1 < (float)( height - 1 ) ? (int)y1 : height - 1;
		for ( int y = cy0; y <= cy1; ++y )
		{
			for ( int x = cx0; x <= cx1; ++x )
			{
				int c = y * width + x;
				bool marked = f->cellHold.data[c] == f->holdSerial;
				f->cellHoldLiquids.data[c] = marked ? f->cellHoldLiquids.data[c] | s->liquids : s->liquids;
				f->cellHold.data[c] = f->holdSerial;
			}
		}
	}
}

// Asleep particles hold still, and only shapes and bodies could change their contacts, which change only between
// steps apart from awake bodies, which wake the liquid near them. So the shell finds its contacts every substep, and
// every asleep particle only in the first substep of a step. Those against a shape then are in the shell for it, as they
// would wake if the shape went.
void b2fFindContacts( b2fFluid* f, b2SubStepContext* context, bool all )
{
	uint64_t ticks = b2GetTicks();
	b2fFindShell( f, context );
	f->profile.sleep += b2GetMilliseconds( ticks );

	int a = f->activeCount, settled = f->settledCount;
	if ( f->shapes.count == 0 )
	{
		memset( f->contactCount, 0, (size_t)a * sizeof( int ) );
		memset( f->wallDensity, 0, (size_t)a * sizeof( float ) );
		memset( f->wallNearDensity, 0, (size_t)a * sizeof( float ) );
		memset( f->wake, 0, (size_t)a );
		for ( int k = 0; k < f->shellCount; ++k )
		{
			int i = f->shell[k];
			f->contactCount[i] = 0;
			f->wallDensity[i] = 0.0f;
			f->wallNearDensity[i] = 0.0f;
			f->wake[i] = 0;
		}
		return;
	}

	if ( a > 0 )
	{
		BinShapes( f, &f->shapeBins, &f->grid );
		MarkHeld( f );
		b2fContactPass pass = { f, b2f_contactsAwake };
		b2SubStep_ParallelFor( context, ContactTask, a, 256, &pass );
	}
	if ( settled > 0 && ( all || f->shellCount > 0 ) )
	{
		BinShapes( f, &f->sleepBins, &f->sleepGrid );
		b2fContactPass pass = { f, all ? b2f_contactsAsleep : b2f_contactsShell };
		b2SubStep_ParallelFor( context, ContactTask, all ? settled : f->shellCount, 512, &pass );
	}
	if ( all && settled > 0 )
	{
		ticks = b2GetTicks();
		for ( int i = a; i < f->count; ++i )
		{
			if ( ( f->asleep[i] & B2F_ASLEEP_SHAPE ) != 0 && f->inShell[i] == 0 )
			{
				b2fAddShell( f, i );
			}
		}
		f->profile.sleep += b2GetMilliseconds( ticks );
	}
}

// The push out of shapes and the friction along them, with nothing for the bodies, for passes that run outside a step
// with the bodies held
void b2fCollideHeld( b2fFluid* f, b2SubStepContext* context )
{
	if ( f->shapes.count > 0 )
	{
		StartReactions( f );
		b2SubStep_ParallelFor( context, CollideHeldTask, B2F_CHUNK_COUNT, 1, f );
	}
}

void b2fCollide( b2fFluid* f, b2SubStepContext* context )
{
	if ( f->shapes.count == 0 )
	{
		return;
	}

	StartReactions( f );
	b2SubStep_ParallelFor( context, CollideTask, B2F_CHUNK_COUNT, 1, f );

	// The totals, after the chunks, summed in chunk order so the result does not depend on the workers. A chunk's sums
	// start at +0 and so are never -0: leaving out the slots a chunk did not write, which held +0, changes no total.
	b2fReaction* totals = f->reactions.data + B2F_CHUNK_COUNT * f->bodies.count;
	memset( totals, 0, (size_t)f->bodies.count * sizeof( b2fReaction ) );
	for ( int chunk = 0; chunk < B2F_CHUNK_COUNT; ++chunk )
	{
		const int* listed = f->reactionBodies.data + chunk * f->bodies.count;
		for ( int k = 0; k < f->reactionCounts[chunk]; ++k )
		{
			int i = listed[k];
			const b2fReaction* r = f->reactions.data + chunk * f->bodies.count + i;
			b2fReaction* t = totals + i;
			t->x += r->x;
			t->y += r->y;
			t->angular += r->angular;
			t->addedXX += r->addedXX;
			t->addedXY += r->addedXY;
			t->addedYY += r->addedYY;
			t->addedXW += r->addedXW;
			t->addedYW += r->addedYW;
			t->addedWW += r->addedWW;
			t->wetMass += r->wetMass;
			t->wetDensity += r->wetDensity;
			t->wetLength += r->wetLength;
			t->wetNormalX += r->wetNormalX;
			t->wetNormalY += r->wetNormalY;
			t->wetTop = r->wetTop > t->wetTop ? r->wetTop : t->wetTop;
			t->unsettled += r->unsettled;
		}
	}

	bool patches = false;
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		patches = patches || f->liquids[l].def.tuning.buoyancyAssist > 0.0f;
	}
	if ( patches )
	{
		ApplyPatches( f, totals );
	}

	RecordReactions( f, totals );

	bool sharing = false;
	for ( int i = 0; i < f->bodies.count; ++i )
	{
		b2fBody* body = f->bodies.data + i;
		if ( body->awake )
		{
			Respond( body, totals + i );
			sharing = sharing || body->sharing;
		}
		else
		{
			body->sharing = false;
		}
	}

	if ( sharing )
	{
		b2SubStep_ParallelFor( context, ShareTask, f->activeCount, 256, f );
	}
}
