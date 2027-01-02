// SPDX-License-Identifier: MIT
// Shared by the library's source files. Not part of the public API.
#pragma once

#include "bitset.h"
#include "box2d/fluidfun.h"
#include "container.h"
#include "core.h"
#include "fluid.h"

// Inside the library the fluid is a plain struct; callers hold a b2FluidId
typedef struct b2fFluid b2fFluid;
#define B2F_MAX_LIQUIDS B2_MAX_LIQUIDS

// One coordinate of a b2Pos: double when Box2D is built for large worlds
#if defined( BOX2D_DOUBLE_PRECISION )
typedef double b2fCoord;
#else
typedef float b2fCoord;
#endif

#include "box2d/math_functions.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

// The fluid allocates through Box2D, so b2SetAllocator and b2GetByteCount see its memory. b2Free takes the size, so
// every array is freed with the count it was made with. This grows an array of oldCount items to newCount, keeping
// what it held; the new part is not cleared. The density box tables use it, ten arrays with one capacity; the fluid's
// other arrays are per particle, grown together by b2fGrow, or Box2D's b2Array.
static inline void* b2fGrowArray( void* array, int oldCount, int newCount, size_t itemSize )
{
	return b2GrowAlloc( array, (size_t)oldCount * itemSize, (size_t)newCount * itemSize );
}

// Sets an array's count, growing it to at least twice its capacity when it must grow, as b2Array_Push does, so an
// array resized a little larger each step is not reallocated each step. b2Array_Resize grows to exactly n instead.
// What the array held stays; the new part is not cleared. n is read more than once.
#define b2fArray_ResizeGrow( a, n )                                                                                     \
	do                                                                                                                 \
	{                                                                                                                  \
		b2Array_Grow( a, n );                                                                                          \
		( a ).count = ( n );                                                                                           \
	}                                                                                                                  \
	while ( 0 )

// Makes a table looked up by index, such as a body's index in the world, long enough to hold index: its count becomes
// index + 1 if it was shorter, the new entries set to value, and its capacity grows as b2fArray_ResizeGrow grows it.
// Every entry below the count is set, so a lookup checks the index against the count.
static inline void b2fGrowTable( b2Array( int ) * table, int index, int value )
{
	if ( index < table->count )
	{
		return;
	}
	b2Array_Grow( *table, index + 1 );
	for ( int i = table->count; i <= index; ++i )
	{
		table->data[i] = value;
	}
	table->count = index + 1;
}

// A float array under the fluid's own name, so that a float array declared by Box2D's container.h one day does not
// clash with it
typedef float b2fFloat;
b2DeclareArrayNative( b2fFloat );

// A set of liquids, a bit each by index, so B2_MAX_LIQUIDS is at most 64
typedef uint64_t b2fLiquidSet;
b2DeclareArrayNative( b2fLiquidSet );
#define B2F_ALL_LIQUIDS UINT64_MAX
_Static_assert( B2F_MAX_LIQUIDS <= 64, "a b2fLiquidSet has a bit for each liquid" );

static inline b2fLiquidSet b2fLiquidBit( int liquid )
{
	return (b2fLiquidSet)1 << liquid;
}

#define B2F_CHUNK_COUNT 64
#define B2F_CONTACTS_PER_PARTICLE 4

// Liquid at rest packs looser than the lattice that rest density is counted from: near pressure
// pushes neighbours apart until the density term's pull balances it, about 1.13 spacings apart, where a particle's
// density is 0.72 of rest (B2F_REST_RATIO). This is the area the liquid fills then, as a share of that lattice's.
// Particle mass, the density a wall counts as and a particle's weight all go by it, so that a volume of liquid weighs
// its mass density times that volume however tightly depth or particle size has packed it.
#define B2F_REST_FILL ( 1.0f / ( B2F_REST_PITCH * B2F_REST_PITCH ) )
// The same as a distance, and the one number the fill comes from: how far apart liquid at rest sits, over the spacing
// of that lattice. The fluid's particleSpacing is the rest distance, so the lattice the solver works from is this much
// finer.
#define B2F_REST_PITCH 1.125f
// How much the fill grows per unit of density over rest density, from lattices 1 to 1.13 spacings apart
#define B2F_FILL_SLOPE 0.75f
// A particle's density over rest density when it sits at B2F_REST_FILL, measured in pools. Denser than this, it packs
// tighter than liquid at rest, and B2F_FILL_SLOPE says by how much.
#define B2F_REST_RATIO 0.72f

// Particle sizes are kept as the caller sees them, how far apart particles of that size rest, so particleSpacing at
// the finest. The kernel works on the lattice above instead, where two particles interact within the sum of their
// sizes: this is a size on that lattice, half the particle's interaction radius. A multiply rather than a divide,
// since the passes take it for every pair: dividing made the density pass 5 to 10% slower in the Tank, Pool and
// Layers.
static inline float b2fLatticeSize( float size )
{
	return ( 1.0f / B2F_REST_PITCH ) * size;
}

// A merging particle is removed once it is down to this fraction of the finest mass, or one step's exchange
// (fluid_adapt.c), so no particle is smaller than its square root, half, of particleSpacing
#define B2F_REMOVE_FLOOR 0.25f

#define B2F_WALL_TABLE_SIZE 128

// What a solid half plane at a distance adds to a particle beside it, by the distance over the interaction radius
// (fluid_wall_table.c): density, near density, and the matching pressure and near pressure weights along the normal
extern const float b2fWallTable[B2F_WALL_TABLE_SIZE + 1][4];

// The half plane's kernel moments, for sand's gradient beside a wall: how far out it lies, how far along squared and how
// far out squared, in the interaction radius and its square
extern const float b2fWallMoments[B2F_WALL_TABLE_SIZE + 1][3];

// A page of the L1 data cache's indexing: its sets are picked by address bits 6-11, the offset in 4 KB
#define B2F_PAGE 4096

// Blocks of this many grid cells a side, as a power of two, carry the largest particle size near them, and the
// shapes whose bounds overlap them
#define B2F_BLOCK_SHIFT 2
#define B2F_BLOCK_CELLS ( 1 << B2F_BLOCK_SHIFT )

// Neighbours the shell's density pass keeps per particle, and the most an awake particle offers springs to. A shell
// particle with more keeps the first this many, and its pairCount is -1, so ShellWakes scans the grid for it instead.
#define B2F_PAIRS_PER_PARTICLE 32

// The most one density pass may move a particle, as a fraction of the interaction radius. Effective stiffness
// climbs with density, so without this a pressure pulse overshoots and sends out the next pulse. Water can
// then churn indefinitely at fine spacings, even at depths it would hold if it started still.
#define B2F_MOVE_LIMIT 0.1f

// Peak move per substep of adhesion at 1, as a share of the interaction radius: the most cohesion at 1 pulls a particle
// towards a half-space of liquid at rest (B2F_REST_FILL) beside it, so adhesion and cohesion mean the same strength,
// and a shape at adhesion equal to cohesion pulls like the liquid it stands in for. Akinci et al. 2013 (§3, Eq. 7)
// pick a factor by hand for the same purpose, β ≈ γ being moderately wetting. Derived, not fitted: the move pass's
// cohesion move, 0.5 c h q (1 - 2q) per neighbour (q = 1 - r / h), integrated over the half-space at the rest fill,
// peaks at 0.0928 h, 0.39 h from its edge (box2d-fluids findings sections 102 and 106).
#define B2F_ADHESION_SCALE 0.0928f

// Fields every particle carries, kept in sort order. Sorting, compaction, splits and spawning all go through
// this list, so a new field is one entry here. Densities are among them since the caller reads them between steps,
// and the coarsening of spawns across the sorts between its passes.
#define B2F_PARTICLE_FIELDS( X ) B2F_CORE_FIELDS( X ) B2F_SLEEP_FIELDS( X )
#define B2F_CORE_FIELDS( X )                                                                                            \
	X( b2Pos, pos ) X( b2Pos, prev ) X( float, vx ) X( float, vy ) X( float, size ) X( float, rho ) X( int, id )        \
		X( unsigned char, liquid )

// A particle's sleep (fluid_sleep.c): how long it has been slower than B2F_SLEEP_SPEED; calm, its velocity smoothed
// over B2F_CALM_TIME while awake, and while asleep, in x, the density it wakes by; and whether it is asleep, the
// B2F_ASLEEP bits, zero when awake. With sleep off they are all zero, so the sort leaves them where they are.
#define B2F_SLEEP_FIELDS( X ) X( float, sleepTime ) X( b2Vec2, calm ) X( unsigned char, asleep )

// A particle field only adaptiveSpeed reads, made once some adaptive liquid has it (UpdateLiquids), and then
// sorted, copied and cleared with the particle fields
#define B2F_SPEED_FIELDS( X ) X( float, speedMemory )

// A particle field only adaptive sizes use, made with the working values below: how deep the particle was when the size
// pass last measured, or below zero if it was not measured, having been asleep out of reach of awake liquid or not yet
// there. The step that changes sizes reads it, so the sorts carry it only from the measuring until then (depthsReady).
#define B2F_DEPTH_FIELDS( X ) X( float, adaptDepth )

// Working values that compaction carries along with the particle fields, though sorting does not: the size pass's own
// compaction keeps the classes and targets for the splits that follow it. Only adaptive sizes use them.
#define B2F_CARRIED_FIELDS( X )                                                                                         \
	X( unsigned char, adaptClass ) X( float, adaptTarget )

// Working values per particle, rebuilt every substep or every frame, so sorting does not carry them. wake holds the
// B2F_WAKE_ bits of this substep. sleepCell and sleepWindow are a particle's cell in the sleep grid and how many cells
// round it to search there (-1 for none), of awake particles from each sort and of asleep ones from when they were
// filed; shell lists the asleep particles that take part in this substep, those with inShell set (fluid_sleep.c). order
// is the awake particles and then the asleep ones, as filing finds them (b2fFileAsleep).
#define B2F_WORK_FIELDS( X )                                                                                            \
	X( float, dx ) X( float, dy ) X( float, viscX ) X( float, viscY ) X( float, rhoNear ) X( float, wallDensity )      \
		X( float, wallNearDensity ) X( int, contactCount )                                                             \
			X( int, pairCount ) X( int, cell ) X( int, sortCell ) X( int, permutation ) X( unsigned char, wake )        \
				X( int, sleepCell ) X( int, sleepWindow ) X( int, shell ) X( unsigned char, inShell ) X( int, order )

// Working values only adaptive sizes use: each particle's search window and grid block, which the sort fills when
// sizes vary, and the size pass's measurements and scratch. Made with the carried fields once some liquid is
// adaptive.
#define B2F_ADAPT_FIELDS( X )                                                                                           \
	X( int, window ) X( int, sortBlock ) X( float, adaptFlow ) X( float, adaptMass ) X( unsigned char, adaptUsed )

#define B2F_DECLARE_FIELD( type, name ) type* name;

// Sleep (fluid_sleep.c). A particle slower than B2F_SLEEP_SPEED for B2_TIME_TO_SLEEP, Box2D's own time for bodies,
// falls asleep. Its speed is its velocity smoothed over B2F_CALM_TIME, since against a wall under deep liquid still
// particles ring at 0.04 m/s with a period of four substeps while going nowhere, as Macklin et al. 2014 freeze a
// particle by how far it moved over a step rather than within it. Asleep, it holds still, as Goswami and Pajarola 2011 keep passive particles still, and the substep skips it.
// Asleep particles are filed apart from the awake ones, in a grid of their own. Those within reach of awake ones, and
// in the first substep of a step those against a shape, are the shell, which works out its density for its awake
// neighbours and to see whether it should wake; the rest skip the substep. The shell wakes when
// that density has moved this share of rest density from what it was in its first substep asleep, or when an awake
// neighbour ended its last substep faster than B2F_WAKE_SPEED. That is the sleep speed, though a raw speed against a
// smoothed one: 0.02 let still pools ring their neighbours awake, and 0.05 lagged a stir (findings 83).
#define B2F_SLEEP_SPEED ( 0.03f * b2_lengthUnitsPerMeter )
#define B2F_CALM_TIME 0.1f
#define B2F_WAKE_SPEED ( 0.03f * b2_lengthUnitsPerMeter )
#define B2F_WAKE_DENSITY 0.02f

// A particle asleep has B2F_ASLEEP set, with B2F_ASLEEP_SHAPE once it has been against a shape. For the substep after
// it falls asleep it has B2F_ASLEEP_NEW too: it is in the shell then, and its density, the first worked out with
// it and its neighbours where they lie asleep, is the one it wakes by. The density of the substep it fell asleep in
// was worked out with its predicted position, not where it stopped, which against a wall under deep liquid differed
// by more than the wake test allows, so it woke at once, every half second.
#define B2F_ASLEEP 1u
#define B2F_ASLEEP_SHAPE 2u
#define B2F_ASLEEP_NEW 4u

// The wake bits of a particle in a substep: it touches an awake body, so it may not fall asleep; it is to wake at the
// end of the substep; and, of a liquid with springs, it has been slow long enough to fall
// asleep, and does if every particle its springs join it to has too (b2fSpringGroups)
#define B2F_WAKE_HELD 1u
#define B2F_WAKE_NOW 2u
#define B2F_WAKE_CALM 8u

// A spring, after Clavet et al. 2005 section 5: one for each pair of particles it joins, with one rest length, kept in
// a table of its own (b2fFluid::springs). Its ends are particle ids, in either order, since indices change with every
// sort, with removals between steps, and with merges and splits at the end of each; the spring pass finds them in an id
// table it builds every substep. A spring whose end has gone, by a removal or a merge, goes in the next spring pass.
// The struct is public, so b2Fluid_GetSprings gives the table itself.
b2DeclareArray( b2FluidSpring );

// The most springs a particle takes part in. A spring forms only between two particles below it.
#define B2F_SPRINGS_PER_PARTICLE 16

// A spring in this substep (b2fRelaxSprings): where its ends are, a of -1 for a spring that went without pulling, and
// what it moves its first end by, per unit of that end's inverse mass; its second end moves the opposite way
typedef struct b2fSpringWork
{
	int a, b;
	float moveX, moveY;
} b2fSpringWork;

b2DeclareArray( b2fSpringWork );

// A particle field only springs use, made once some liquid has springs, and then sorted, copied and cleared with the
// particle fields: whether the particle has had its first substep, set at the end of it, and cleared when its liquid is
// given springs (b2Liquid_SetDef). In a liquid without b2LiquidDef::formSpringsAfterSpawn a spring forms only where one
// end has not.
#define B2F_SPRING_FIELDS( X ) X( bool, springFormed )

// A particle field only sand uses (fluid_shear.c), made once some liquid has a friction angle, and then sorted, copied and
// cleared with the particle fields: the traceless part of the stress, xx and xy, positive where it squeezes; how wet
// it is (fluid_soak.c), which for a particle of liquid is the share of it that sand has taken in; and the mass a grain has
// taken in, over its area
#define B2F_GRAIN_FIELDS( X ) X( b2Vec2, shear ) X( float, wetness ) X( float, soaked )

// A particle field only thick liquid uses (fluid_viscous.c), made once some liquid has viscosity, and then sorted,
// copied and cleared with the particle fields: what the last substep's drag changed its velocity by
#define B2F_THICK_FIELDS( X ) X( b2Vec2, viscousChange )

// How full a grain's room is when it is as damp as it can hold: it passes on only what is over it, as Rungjiratananon et
// al. 2008 section 4.4, and its cohesion is highest there, as Lenaerts and Dutre 2009 Eq. 6. The value is where Robert and
// Soga 2013 found wet sand strongest, as Tampubolon et al. 2017 section 3.4 give it.
#define B2F_DAMP 0.4f

// Where a particle id is this substep, for finding spring partners
typedef struct b2fIdSlot
{
	int id, index;
} b2fIdSlot;

// The particle ids from first up to but not including end
typedef struct b2fIdRange
{
	int first, end;
} b2fIdRange;

b2DeclareArray( b2fIdRange );

// Bounds of particle centres
typedef struct b2fBox
{
	b2fCoord minX, minY, maxX, maxY;
} b2fBox;

// The grid covers the bulk of the liquid only while at most one particle in this many is outside it (b2fFindBulk)
#define B2F_BULK_OUTSIDE 8

// A stretch of an axis (b2fAxis): where it starts, and the cell it starts at, the first stretch's at the grid's corner
// and cell 0
typedef struct b2fStretch
{
	b2fCoord origin;
	int first;
} b2fStretch;

b2DeclareArray( b2fStretch );

// Where cells lie along one side of a grid. Usually one stretch, a cell every cell size from the grid's corner. Liquid
// in parts far apart along that side gets a stretch for each part, with the empty space between cut to a gap of a few
// cells, so the grid's cells follow the liquid rather than the area between its parts (b2fFinishAxis). The map from a
// coordinate to its cell keeps the order of coordinates and never moves two points further apart in cells than they
// are, so every pair a pass needs is still found, and a cut gap at least as wide as any reach finds no pair across it.
typedef struct b2fAxis
{
	b2Array( b2fStretch ) stretches;
	float inverse;	 // one over the cell size
} b2fAxis;

// The stretch a coordinate is in: the last that starts at or before it, or the first
static inline int b2fAxisStretch( const b2fAxis* axis, b2fCoord v )
{
	const b2fStretch* stretches = axis->stretches.data;
	int lo = 0, hi = axis->stretches.count - 1;
	while ( lo < hi )
	{
		int mid = ( lo + hi + 1 ) >> 1;
		if ( stretches[mid].origin <= v )
		{
			lo = mid;
		}
		else
		{
			hi = mid - 1;
		}
	}
	return lo;
}

// Where a coordinate is along an axis, in cells from the grid's corner, not rounded. One between stretches, in a cut
// gap, is at the last cell before the next stretch; one before the first or after the last is not clamped.
static inline float b2fAxisCoord( const b2fAxis* axis, b2fCoord v )
{
	const b2fStretch* stretches = axis->stretches.data;
	if ( axis->stretches.count == 1 )
	{
		return (float)( v - stretches[0].origin ) * axis->inverse;
	}
	int k = b2fAxisStretch( axis, v );
	float t = (float)stretches[k].first + (float)( v - stretches[k].origin ) * axis->inverse;
	if ( k + 1 < axis->stretches.count )
	{
		float end = (float)( stretches[k + 1].first - 1 );
		t = t < end ? t : end;
	}
	return t;
}

// Marks which stretches of an axis hold particles, in bins of several cells, before b2fFinishAxis lays it out
typedef struct b2fAxisLayout
{
	b2fCoord lo, hi;
	float cell;
	int binCells;
	double inverseBin;
	uint32_t binCount;
	b2BitSet* bits;
} b2fAxisLayout;

// A chunk of the particles a grid is built over: their bounds and the largest size among them (fluid_grid.c)
typedef struct b2fGridChunk
{
	b2fBox box;
	float largest;
} b2fGridChunk;

b2DeclareArray( b2fGridChunk );

// The least and greatest velocities of the awake particles in a block of their grid, least above greatest with none
// (fluid_grid.c's b2fFindClosing)
typedef struct b2fBlockSpeeds
{
	float minX, maxX, minY, maxY;
} b2fBlockSpeeds;

b2DeclareArray( b2fBlockSpeeds );

// Cells over a run of particles sorted by cell along rows, so the particles of each cell are one run and each row of a
// square of cells is one run too (fluid_grid.c). The fluid keeps two: one over the awake particles, sorted again as they
// move, and one over the asleep particles, made when they are filed and kept while none of them wakes.
typedef struct b2fGrid
{
	// Where cells lie along x and y. Where the liquid is in parts far apart, the empty space between is cut out, so the
	// cell size stays the smallest (b2fAxis).
	b2fAxis ax, ay;
	bool cut;	 // some axis has more than one stretch
	b2fCoord x, y;	 // lower corner, border included
	float cell;	 // cellSize, doubled as often as it takes to keep the grid small
	int width, height;
	int border;	 // empty cells on each side, as many as the widest search reaches past its own cell
	int uniformWindow;	 // cells each side every particle searches when sizes are uniform, otherwise 0
	// Where each cell's particles start, as indices into the particle arrays, width * height + 1 of them
	b2Array( int ) start;
	// The bounds of the particles, and those the grid is laid over, inside its border: all of them, or with bulkOnly
	// the bulk of the liquid, and the rest are in the cells along its edge
	b2fBox all, bulk;
	bool bulkOnly;
	// The largest particle whose reach along its row of blocks touches each block, scratch for building the grid, and
	// the largest whose reach touches each block (while the grid is built, the largest particle in each block)
	b2Array( b2fFloat ) blockSize;
	b2Array( b2fFloat ) blockReach;
	// The liquids in each block, a bit each, for the asleep and awake particles to find where only liquid they pass
	// through is near (b2fFindBlockLiquids), and in all of them. While every liquid pushes on every other, the table is
	// empty and liquids has every bit.
	b2Array( b2fLiquidSet ) blockLiquids;
	b2fLiquidSet liquids;
	// The largest particle in the grid, and the largest the border makes room for, on the solver's lattice
	float sizeLargest, largest;
} b2fGrid;

// A point's cell in a grid, clamped inside its border, with the cell's column and row. Clamped in float before the
// conversion, so a point however far out is in range.
static inline int b2fGridCell( const b2fGrid* grid, b2Pos p, int* cx, int* cy )
{
	float lo = (float)grid->border, hiX = (float)( grid->width - 1 - grid->border ), hiY = (float)( grid->height - 1 - grid->border );
	float tx, ty;
	if ( grid->cut )
	{
		tx = b2fAxisCoord( &grid->ax, p.x );
		ty = b2fAxisCoord( &grid->ay, p.y );
	}
	else
	{
		float inv = grid->ax.inverse;
		tx = (float)( p.x - grid->x ) * inv;
		ty = (float)( p.y - grid->y ) * inv;
	}
	*cx = (int)( tx > lo ? ( tx < hiX ? tx : hiX ) : lo );
	*cy = (int)( ty > lo ? ( ty < hiY ? ty : hiY ) : lo );
	return *cy * grid->width + *cx;
}

// Whether the blocks touched by the square of cells within reach of a cell hold any of the liquids in sees. Without
// the table of them they may.
static inline bool b2fBlocksHold( const b2fGrid* grid, int cx, int cy, int reach, b2fLiquidSet sees )
{
	if ( grid->blockLiquids.count == 0 )
	{
		return true;
	}
	int bw = ( grid->width + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT;
	int x0 = b2MaxInt( cx - reach, 0 ) >> B2F_BLOCK_SHIFT, x1 = b2MinInt( cx + reach, grid->width - 1 ) >> B2F_BLOCK_SHIFT;
	int y0 = b2MaxInt( cy - reach, 0 ) >> B2F_BLOCK_SHIFT, y1 = b2MinInt( cy + reach, grid->height - 1 ) >> B2F_BLOCK_SHIFT;
	b2fLiquidSet holds = 0;
	for ( int y = y0; y <= y1; ++y )
	{
		const b2fLiquidSet* row = grid->blockLiquids.data + y * bw;
		for ( int x = x0; x <= x1; ++x )
		{
			holds |= row[x];
		}
	}
	return ( holds & sees ) != 0;
}

// The cells from a to b along an axis of a grid, clamped inside its border as particles' cells are, so every particle
// between a and b is in a cell of the range
static inline void b2fGridRange( const b2fGrid* grid, const b2fAxis* axis, int size, b2fCoord a, b2fCoord b, int* c0, int* c1 )
{
	float lo = (float)grid->border, hi = (float)( size - 1 - grid->border );
	float t0 = b2fAxisCoord( axis, a ), t1 = b2fAxisCoord( axis, b );
	*c0 = (int)( t0 > lo ? ( t0 < hi ? t0 : hi ) : lo );
	*c1 = (int)( t1 > lo ? ( t1 < hi ? t1 : hi ) : lo );
}

typedef struct b2fShape
{
	b2ShapeType type;
	int bodyIndex;
	b2Vec2 p1, p2;
	float radius;
	b2Polygon polygon;
	// A polygon thinner than a particle spacing, which a fast particle can cross within one substep
	bool thin;
	// World bounds this substep, grown by the particle radius
	b2fCoord minX, minY, maxX, maxY;
	// The shape's filter, and a bit for each liquid it collides with, by index. A shape no liquid collides with is not
	// gathered at all, so this only matters when b2fFluid::shapesFiltered says some shape leaves some liquid out.
	uint64_t categoryBits, maskBits;
	b2fLiquidSet liquids;
	// The factor on the liquids' adhesion at this shape, b2Shape_GetLiquidAdhesion
	float adhesion;
} b2fShape;

// A shape forces do not move that a body touches or nearly touches, closer than liquid can fill the gap between them,
// by the direction that pushes the body away from it. A body's patches are its firstPatch to firstPatch + patchCount.
typedef struct b2fPatch
{
	float normalX, normalY;
} b2fPatch;

b2DeclareArray( b2Vec2 );
b2DeclareArray( b2fShape );
b2DeclareArray( b2fPatch );

// A gap narrower than this many particle spacings counts as one liquid has not filled
#define B2F_PATCH_GAP 3.0f

// A body slower than this, with liquid all the way round, gets exactly its buoyancy from the liquid; the share falls
// to nothing at this speed, 0.5 m/s in the caller's length units
#define B2F_STILL_SPEED ( 0.5f * b2_lengthUnitsPerMeter )

// Liquid against a face whose outward normal is closer to up than this, as a cosine, lies on top of the body rather
// than standing beside it, so it does not count towards the level a body reports
#define B2F_TOP_FACING 0.5f

// Where shapes held fixed against each other meet, as two tiles of a floor or two walls of a corner do, the farther one
// from a particle counts in full once its nearest point is clear of the closer one by this share of the particle's lattice
// size, and less the nearer it is, down to nothing on it. Particles rest about this far from a wall, so a square corner
// counts both its walls.
#define B2F_SEAM_FADE 0.5f

// A body's motion as of this substep, read from Box2D's solver set
typedef struct b2fMotion
{
	b2Pos center;
	b2Rot rotation;
	b2Vec2 localCenter;
	b2Vec2 linearVelocity;
	float angularVelocity;
	// Zero unless the body is awake
	float invMass;
	float invInertia;
} b2fMotion;

typedef struct b2fBody
{
	b2BodyId id;
	int firstPatch, patchCount;
	b2fMotion motion;
	// Box2D's velocity of the body while it is awake in a step, which the liquid's push changes, set each substep;
	// null while it sleeps and outside a step
	struct b2BodyState* state;
	// World centre of mass and body origin, in double when Box2D is built for large worlds
	b2Pos center, origin;
	// The body's origin and rotation at the start of this substep, where its shapes were when the particles left their
	// previous positions, for the path tests
	b2Pos startOrigin;
	b2Rot startRotation;
	bool awake;
	// Velocity as of the end of the last substep, after the liquid's push, or at the start of the step. What Box2D
	// added since then, from gravity, contacts and joints, is the rest of what moved the body this substep.
	b2Vec2 lastVelocity;
	float lastAngularVelocity;
	b2Vec2 solverDelta;
	float solverAngularDelta;
	// The change of motion the liquid within reach shares with the body this substep, along each contact normal, for
	// the share pass
	b2Vec2 shareVelocity;
	float shareAngular;
	bool sharing;
	// Static and kinematic bodies, which forces do not move
	bool fixed;
	// Static bodies never move, so their shapes keep where they are against each other, as a body's own shapes do
	bool isStatic;
	// Area of the body's shapes near the liquid, and how far they reach below and above its centre of mass, against
	// gravity, this substep
	float area, low, high;
	// Centre of that area, as its sum weighted by area in the body's frame, and where it is from the centre of mass
	b2Vec2 areaCenter, buoyancyArm;
	// What the liquid did to the body over this step, summed over substeps, for b2Body_GetLiquidState: its impulse and
	// angular impulse once patches are applied, the share under liquid, and whether any liquid was within reach
	b2Vec2 stepImpulse;
	float stepAngular, stepSubmerged;
	bool stepWet;
	// Whether liquid was within reach of the body in some substep of this step, asleep or not. Those asleep wake once
	// the step is done (b2fWakeReached).
	bool reached;
	// Whether the size pass grades the liquid by this body: a dynamic or kinematic one that liquid has reached since it
	// was last out of the gather (fluid_adapt.c)
	bool grades;
	// Where the body is at the start of the step, and where its shapes start in b2fFluid::bodyShapes, for finding
	// patches
	b2WorldTransform transform;
	int firstShape, shapeCount;
	// A soft body's outline, which liquid leaves it through, in b2fFluid::outlines. None for a rigid body.
	int outlineStart, outlineCount;
	// The liquid's surface beside the body at the start of the step: for each side, left and right across gravity, a
	// point on it, across and up from the body's origin then (transform.p), and a bit in surfaceSides for each side that
	// found liquid level with the body (FindSurfaces)
	float surfaceAcross[2], surfaceUp[2];
	int surfaceSides;
	// With liquid beside the body, the layers the liquids stand in there, from the top: each one's buoyant density and
	// how far below the surface line its bottom is (FindSurfaces)
	float layerDensity[B2F_MAX_LIQUIDS], layerDepth[B2F_MAX_LIQUIDS];
	int layerCount;
	// What the liquid gives the body in a substep, an impulse and an angular impulse, handed to Box2D before the next
	// substep integrates and solves its contacts (b2fApplyPending): the next step's first, after the last substep
	b2Vec2 pendingImpulse;
	float pendingAngular;
	// What the last substep's drag of thick liquid changed its velocity and spin by (fluid_viscous.c)
	b2Vec2 viscousChange;
	float viscousTurn;
} b2fBody;

// Shapes sorted into the squares of a grid by their bounds, so that a point or a box finds the shapes it could touch
// without testing all of them. A shape is in every square its bounds overlap, and each square lists its shapes in
// their order in b2fFluid::shapes, so a pass that walks a square's list meets them in the order a walk over every
// shape would. A point or bounds outside the grid counts as in the nearest square on its edge, which keeps every
// overlap: clamping does not change the order of coordinates.
typedef struct b2fShapeBins
{
	// The particles' grid whose blocks these are, with its axes, or null for a grid of its own
	const struct b2fGrid* grid;
	b2fCoord x, y;	 // lower corner of the grid
	float inverse;	 // one over the side of a square
	int width, height;
	// Where each square's list starts in shapes, width * height + 1 of them
	b2Array( int ) start;
	b2Array( int ) shapes;
} b2fShapeBins;

// A body that has been in liquid lately, kept across steps, since the list of bodies is rebuilt every step
typedef struct b2fBodyRecord
{
	b2BodyId id;
	b2FluidBodyState state;
	// Whether the body was near the liquid this step, and had liquid in reach
	bool seen, wet;
} b2fBodyRecord;

b2DeclareArray( b2fBody );
b2DeclareArray( b2fBodyRecord );

// A sensor shape near the liquid this step, or one that held liquid last step
typedef struct b2fSensor
{
	b2ShapeId id;
	bool gathered;
	// A bit for each liquid the sensor counts, by index, from the filters when last gathered
	b2fLiquidSet liquids;
	// The area of each liquid it held after the last step, by index, zero for one it did not hold, and the generation of
	// the liquid that was in the slot then, since the slot may have gone to another liquid by the next step
	float area[B2F_MAX_LIQUIDS];
	uint16_t generation[B2F_MAX_LIQUIDS];
} b2fSensor;

b2DeclareArray( b2fSensor );
b2DeclareArray( b2FluidBodyBeginEvent );
b2DeclareArray( b2FluidBodyEndEvent );
b2DeclareArray( b2FluidSensorBeginEvent );
b2DeclareArray( b2FluidSensorEndEvent );

// A shape within the interaction radius of a particle
typedef struct b2fContact
{
	int bodyIndex;
	float normalX, normalY;
	// Kernel integrals over the wall, for the pressure and near pressure parts of the move
	float pressureWeight, nearWeight;
	float move;
	// How far the shape's friction moves sand along ( -normalY, normalX ) (fluid_shear.c), zero for a liquid
	float slide;
	// One where the particle touches the shape, falling to zero at the edge of its reach
	float share;
	// The shape's factor on the liquid's adhesion
	float adhesion;
} b2fContact;

// A neighbour within reach of a shell particle, found by its density pass
typedef struct b2fPair
{
	int j;
	float l;
} b2fPair;

b2DeclareArray( b2fPair );

// The pair passes (fluid_solver.c's b2fRelaxDensity, fluid_pairs_wide.inl), which work each pair of awake particles out
// once and add it to both. The awake particles are cut into chunks by count alone, at most
// B2F_PAIR_CHUNKS of at least B2F_PAIR_CHUNK_LEAST each, so the chunks, and with them every sum, do not depend on the
// worker count.
#define B2F_PAIR_CHUNKS 64
#define B2F_PAIR_CHUNK_LEAST 256
// Entries each list keeps past its last pair, for the lanes past a particle's last pair that the loops read, and room a
// step of the search may need: a step lists at most eight pairs
#define B2F_PAIR_PAD 8
// A search whose lists serve later substeps too keeps pairs up to this share past their reach, besides those that will
// meet at the speeds they have (MeetingDistance), for what pressure moves them. The awake particles' grid finds pairs up to
// a tenth past. With pairs up to a twentieth past and none by speed, four substeps missed eight times as much density.
#define B2F_SEARCH_SKIN 0.02f
// How far two particles may close in on each other before the next search, as a share of the interaction radius, without
// searching further than their windows for each other (b2fFindClosing)
#define B2F_CLOSING_SLACK 0.5f

// What a pair adds to each of its particles: density and near density, and in the move pass the move and the change of
// velocity from damping, x and y
typedef struct b2fPairDensity
{
	float rho, nearRho;
} b2fPairDensity;

typedef struct b2fPairMove
{
	float x, y, viscX, viscY;
} b2fPairMove;

// What the move pass reads of each awake particle, together in one load: its pressure and near pressure, scaled for the
// substep and halved for the pair, and its velocity
typedef struct b2fPairState
{
	float pressure, nearPressure, vx, vy;
} b2fPairState;

// A chunk of the awake particles, first to last - 1, and the pairs each finds in the later half of its window, listed in
// particle order: the other particle as an index counted from first, the offset to it, x and y, its length, and with
// sizes that vary its size. Every pair it finds is with particles from first to reach - 1, which its sums cover. The five
// lists are one block of capacity entries each, grown when a pass finds it full, and kept for the next substep.
typedef struct b2fPairChunk
{
	int first, last, reach;
	int furthest;  // the largest reach of this chunk and those before it, which is not always its own with sizes that vary
	int at;	 // where its sums start in the fluid's buffers
	int count, capacity;
	bool searched;	 // its lists are complete, which they are not if it ran out of room
	int* j;
	float *x, *y, *l, *s;
} b2fPairChunk;

// What two liquids' pairs use in the move pass, scaled for the substep and halved for the pair: the first liquid's share
// of the move (b2fLiquidPair's weight), cohesion, and damping and impact damping times the substep. Cohesion is
// times the interaction radius with uniform sizes; with sizes that vary each pair multiplies it by its own reach.
typedef struct b2fPairTerms
{
	float weight, pull, sigma, beta;
} b2fPairTerms;

// What a liquid's pressure and near pressure are in the pair passes, per unit of density over rest and of near density:
// its stiffnesses scaled for the substep and halved for the pair; and its tensile share. With uniform sizes they are
// also times the interaction radius; with sizes that vary each particle multiplies them by its own radius squared, and
// each pair by one over its reach (PairState).
typedef struct b2fPairPressure
{
	float stiffness, nearStiffness, tensile;
} b2fPairPressure;

// What a particle's neighbours give the gradient of its displacement over a substep (fluid_shear.c): the kernel's second
// moments, and its moments with their displacement beside the particle's, u and v along x and y
typedef struct b2fShearSum
{
	float xx, xy, yy;
	float ux, uy, vx, vy;
	float unused;	 // eight floats, one wide load
} b2fShearSum;

// Which of the plain pair loops serve a particle beside liquid of other sizes, or other liquids: all its pairs are of the
// finest size, itself too, so they share the interaction radius and weigh alike; or all are of its own liquid
typedef enum b2fPairLoops
{
	b2f_finestPairs = 1,
	b2f_ownPairs = 2,
} b2fPairLoops;

// What the pair passes read, set once a call
typedef struct b2fPairSettings
{
	float inv;	 // one over the interaction radius
	b2fPairTerms one;	 // the one liquid's terms, when there is only one
	bool liquids;	 // more than one liquid: each pair looks its terms up
	bool viscous;	 // some liquid has damping, Clavet's viscosity
	bool trim;	 // search only the span of the window the radius reaches (b2fWindowSpan)
	bool sized;	 // sizes vary: each pair's reach and weights go by the two sizes
	// Set before the sort (b2fSetSearch). again: this substep goes by the order and lists of an earlier one.
	// Otherwise it makes them, for this substep and those of the next ahead seconds, 0 for this one alone, and keeps pairs
	// within skin times their reach.
	bool again;
	float ahead, skin;
} b2fPairSettings;

// What the liquid gives a body in a substep, and the added mass of the liquid within reach: each particle's mass
// along its contact normal n, as the symmetric 3x3 matrix of J J^T summed, with J = (n, r x n) and r from the body's
// centre of mass. Entries in the order x, y, angular.
typedef struct b2fReaction
{
	float x, y, angular;
	float addedXX, addedXY, addedYY, addedXW, addedYW, addedWW;
	// Of the liquid within reach: its mass, and that mass times the density its buoyancy goes by
	float wetMass, wetDensity;
	// The length of the body's outline that liquid is against, and that length times the outline's normal, which
	// sums to nothing for a body with liquid all the way round
	float wetLength, wetNormalX, wetNormalY;
	// How high the liquid against the body stands above its lowest point: the highest particle that is not spray, and
	// not lying on an upward face, plus half its size, or zero. The share under liquid is cut at it only where no
	// liquid is found beside the body (SubmergedShare).
	float wetTop;
	// How many particles in reach have not been still for B2_TIME_TO_SLEEP, which keep the body from sleeping and wake
	// it if it sleeps
	float unsettled;
} b2fReaction;

b2DeclareArray( b2fReaction );

#define B2F_MAX_EMITTERS B2_MAX_EMITTERS

// A mouth stepped by the world (fluid_spawn.c)
typedef struct b2fEmitter
{
	b2EmitterDef def;
	int liquid;
	// How far the liquid has gone across the mouth since the last row, and how many rows there have been, which sets
	// each row's half-spacing shift
	float travel;
	int rows;
	// As for liquids: a destroyed emitter leaves its slot, and the next one in it has a new generation
	bool alive;
	uint16_t generation;
} b2fEmitter;

typedef struct b2fLiquid
{
	b2LiquidDef def;
	float mass;	 // of a particle at the finest size
	// A destroyed liquid leaves its slot for the next one created. The generation its ids carry is the world's
	// liquidSerial when it was made, so an old id does not fit a later liquid in the slot, in this fluid or the next.
	bool alive;
	uint16_t generation;
} b2fLiquid;

// What two liquids use between them, kept for every ordered pair so the move pass makes one lookup per pair
typedef struct b2fLiquidPair
{
	float cohesion;
	// Share of the pair's move the first liquid takes, over the even share: twice the other's mass density over the
	// sum of both. Heavier particles move less, which keeps momentum and makes lighter liquid float.
	float weight;
	float damping, impactDamping;
} b2fLiquidPair;


struct b2fFluid
{
	b2World* world;
	b2FluidDef def;
	// Spacing of the lattice rest density is counted from, particleSpacing over B2F_REST_PITCH. The interaction
	// radius and the solver's lengths go by it; particle sizes are in particleSpacing (b2fLatticeSize).
	float spacing;
	float radius;	 // interaction radius h, twice the spacing
	float cellSize;	 // smallest grid cell, h plus a skin, since moves after the sort outdate the grid; half that with uniform sizes
	float fineArea;	 // the area a finest particle fills at rest, which adaptive sizes count mass in, whatever the liquid
	float restDensity;
	// Room for this many particles in every per-particle array, which b2fGrow doubles up to def.maxCapacity
	int capacity;
	int count;

	b2fEmitter emitters[B2F_MAX_EMITTERS];
	int emitterCount;

	b2fLiquid liquids[B2F_MAX_LIQUIDS];
	int liquidCount;
	// Whether the passes read each particle's size and the size pass runs: from the first time some liquid has adaptive
	// sizes until the fluid is made again (b2fUpdateLiquids)
	bool adaptive;
	// A bit for each live liquid with springs, whose particles fall asleep and wake with all those their springs join
	// them to (b2fSpringGroups)
	b2fLiquidSet springLiquids;
	// The liquids with a friction angle, a bit each, and the sine of each one's angle (fluid_shear.c)
	b2fLiquidSet grainLiquids;
	float grainSine[B2F_MAX_LIQUIDS], soakedSine[B2F_MAX_LIQUIDS];	 // soakedSine for soakedFrictionAngle
	// Each liquid's friction along shapes at this step's substep (b2fWetFriction)
	float wetFriction[B2F_MAX_LIQUIDS];
	// How fast each liquid, second, soaks into each sand (b2Liquid_SetSoaking). The sand with porosity, a bit each, and the
	// liquids that soak into some of it; and how fast each sand passes on what it holds (fluid_soak.c).
	float soakSpeed[B2F_MAX_LIQUIDS][B2F_MAX_LIQUIDS];
	b2fLiquidSet porousLiquids, soakingLiquids;
	float passSpeed[B2F_MAX_LIQUIDS];
	float cohesionBetween[B2F_MAX_LIQUIDS][B2F_MAX_LIQUIDS];
	b2fLiquidPair liquidPairs[B2F_MAX_LIQUIDS][B2F_MAX_LIQUIDS];
	// For each liquid a bit for every liquid it pushes on, itself always included, and whether some pair of live
	// liquids passes through each other. Only then do the passes look at these, so default filters cost nothing.
	b2fLiquidSet liquidSees[B2F_MAX_LIQUIDS];
	bool liquidsFiltered;
	// A bit for each live liquid, and whether some gathered shape leaves out some live liquid this step. Shapes no
	// liquid collides with are not gathered, so with one liquid this stays false and the passes are as without filters.
	b2fLiquidSet liveLiquids;
	bool shapesFiltered;
	// Some shape near the liquid was left out this step since no liquid collides with it
	bool shapesDropped;

	B2F_PARTICLE_FIELDS( B2F_DECLARE_FIELD )
	B2F_DEPTH_FIELDS( B2F_DECLARE_FIELD )
	B2F_SPEED_FIELDS( B2F_DECLARE_FIELD )
	B2F_SPRING_FIELDS( B2F_DECLARE_FIELD )
	B2F_GRAIN_FIELDS( B2F_DECLARE_FIELD )
	B2F_THICK_FIELDS( B2F_DECLARE_FIELD )
	// The same fields in the order the next sort writes, swapped in afterwards
	struct
	{
		B2F_PARTICLE_FIELDS( B2F_DECLARE_FIELD )
		B2F_DEPTH_FIELDS( B2F_DECLARE_FIELD )
		B2F_SPEED_FIELDS( B2F_DECLARE_FIELD )
		B2F_SPRING_FIELDS( B2F_DECLARE_FIELD )
		B2F_GRAIN_FIELDS( B2F_DECLARE_FIELD )
		B2F_THICK_FIELDS( B2F_DECLARE_FIELD )
	} sorted;
	B2F_WORK_FIELDS( B2F_DECLARE_FIELD )
	// The particles a call is about to remove, a bit each (b2fRemoveMarked). Not a particle field: every call that
	// removes clears it, sets the bits and removes at once, on the main thread.
	b2BitSet marked;
	// Only made once some liquid is adaptive, and then kept, grown and freed with the rest; NULL until then
	B2F_CARRIED_FIELDS( B2F_DECLARE_FIELD )
	B2F_ADAPT_FIELDS( B2F_DECLARE_FIELD )
	b2fContact* contacts;
	// How many large per-particle arrays the fluid has made, which sets where in a page the next one starts (fluid.c,
	// AllocArray). Each is allocated B2F_PAGE bytes larger than it holds, for that.
	unsigned arraysMade;

	// Every spring, once for its pair (b2FluidSpring), in the order they formed. Only the spring pass removes springs, and
	// only the pass that forms them adds them, both on one thread, so the order does not depend on worker count.
	b2Array( b2FluidSpring ) springs;
	// Scratch for the spring pass and the density pass after it in the same substep: each spring's ends and move
	// (b2fSpringWork), in table order as the spring pass found it; and the springs of each awake particle, as indices
	// into that, from springStart[i] to springStart[i + 1], for gathering moves and for finding the springs a particle
	// already has. Grown as needed and never shrunk.
	b2Array( b2fSpringWork ) springWork;
	b2Array( int ) springStart;
	b2Array( int ) springList;
	// Made with springFormed, a byte or word for each particle of room. springCount is how many springs each particle
	// takes part in, by index, from the spring pass of this substep and the springs formed since. springOffers marks,
	// a bit for each of a particle's first 32 pairs, the springs the search offers to form (FormPairSprings).
	unsigned char* springCount;
	uint32_t* springOffers;
	b2fIdSlot* idMap;
	int idMapMask, idMapShift;
	bool springy;	 // some liquid has springs
	// Scratch for b2fSpringGroups, made with the spring arrays: each particle's parent in the union of its springs,
	// and what the group at each root holds
	int* springParent;
	unsigned char* springGroup;
	// How many particles of liquids with springs were asleep after the last b2fSpringGroups, or -1 when not known, as
	// in a fluid just made or restored. While it holds, none has woken since, so no group is part asleep.
	int springAsleep;

	// Whether particles may fall asleep this step, def.enableSleep and the world's, and how many were asleep after the
	// last substep, or more
	bool sleepOn;
	int asleepCount;
	// Particles were added, removed or reordered since they were last filed, so neither grid holds
	bool gridStale;
	// The awake particles come first, activeCount of them, sorted into grid (b2fSortAwake), and after them the
	// settledCount asleep ones, filed in sleepGrid (fluid_sleep.c). Of those, as last counted, asleepActive have
	// fallen asleep among the awake and awakeSettled have woken among the asleep, and either has them filed again.
	int activeCount, settledCount;
	int asleepActive, awakeSettled;
	// The particles were filed, and move to their places in the next sort (b2fFileAsleep)
	bool filePending;
	// The awake particles are in the order of the last sort, and the pair lists hold their pairs, until something changes
	// either
	bool pairsListed;
	// Cells each awake particle searches past its window for those that close in on it fast, for a search that looks ahead
	// (b2fFindClosing), and scratch for finding them. closing says whether any searches further.
	bool closing;
	b2Array( int ) closingCells;
	b2Array( b2fBlockSpeeds ) blockSpeeds;
	b2fGrid sleepGrid;
	// The shell: how many asleep particles take part in this substep, listed in shell
	int shellCount;
	// Asleep particles were filed in this substep, so those that fell asleep in the last one are among them
	bool filedNow;
	// For each row of the awake particles' grid, how many of its cells up to each one hold a particle, width + 1 a row,
	// to find the shell
	b2Array( int ) cellAwake;
	// The pairs the shell's density pass finds, B2F_PAIRS_PER_PARTICLE a particle, in the shell's order, which ShellWakes
	// reads in the same pass. They live for one b2fRelaxDensity call, which grows the array when the shell is larger
	// than it has room for, to a quarter more than it needs and at most B2F_PAIRS_PER_PARTICLE for each particle of
	// capacity (GrowPairs). The array never shrinks, as the particles' room does not.
	b2Array( b2fPair ) pairs;
	// Scratch for the pair passes, grown when short and never shrunk: the chunks and their lists, each awake particle's
	// count of pairs and its state, and the chunks' sums, pairDensity in the density pass and pairMove in the move pass
	b2fPairChunk pairChunks[B2F_PAIR_CHUNKS];
	int pairChunkCount;
	int* pairCounts;
	unsigned char* pairLoops;	 // which plain loops each particle's pairs can take (b2fPairLoops), set by the search
	b2fPairState* pairState;
	b2Vec2* shearNow;	 // sand's: its move in the last substep up to the stress pass, then its stress in this one, damper included, in the units of the pairs' moves
	int pairRoom;
	b2fPairDensity* pairDensity;
	b2fPairMove* pairMove;
	b2fShearSum* pairShear;	 // sand's, in the pass before the move pass
	int pairSumRoom;
	// Thick liquid's (fluid_viscous.c), scratch as the pairs are: seven vectors a particle, the pairs that drag on each
	// other, their lines and how many each particle has, what the walls near each particle weigh, the bodies that forces
	// move, and the thick particles within their reach. The At arrays say where each chunk's start.
	float* viscousFloats;
	b2Vec2* viscousLines;
	int *viscousJ, *viscousCounts, *viscousPieces;
	struct b2fViscousWall* viscousWalls;
	struct b2fViscousBody* viscousBodies;
	struct b2fViscousTouch* viscousTouches;
	struct b2fViscousKept* viscousKept;
	int viscousAt[B2F_PAIR_CHUNKS + 1], viscousWallAt[B2F_PAIR_CHUNKS + 1], viscousTouchAt[B2F_PAIR_CHUNKS + 1];
	int viscousRoom, viscousCountRoom, viscousPieceRoom, viscousJRoom, viscousLineRoom, viscousWallRoom, viscousBodyRoom;
	int viscousTouchRoom, viscousKeptRoom, viscousKeptCount;
	bool thick;	 // some liquid has viscosity
	b2fPairSettings pairSettings;
	b2fPairTerms pairTerms[B2F_MAX_LIQUIDS][B2F_MAX_LIQUIDS];
	b2fPairPressure pairPressure[B2F_MAX_LIQUIDS];
	// The cells near an awake body this substep are those marked with holdSerial, when holdMarked
	b2Array( int ) cellHold;
	// The liquids that collide with those bodies' shapes, a bit each, in the cells marked
	b2Array( b2fLiquidSet ) cellHoldLiquids;
	int holdSerial;
	bool holdMarked;

	int sizeChanges;
	float maxRadius;
	int nextParticleId;
	// Particles spawned since the last step that take their sizes at the start of the next one, before they move: those
	// of each liquid with a bit in coarsenLiquids and an id from coarsenFrom of that liquid on, but for those in
	// coarsenNot, which came with sizes of their own (b2Liquid_SpawnParticles). coarsenNot is in order of id, and empty
	// unless such a spawn followed one that waits, in the same liquid (b2fWaitsForSize).
	b2fLiquidSet coarsenLiquids;
	int coarsenFrom[B2F_MAX_LIQUIDS];
	b2Array( b2fIdRange ) coarsenNot;

	// The grid over the awake particles, sorted once every def.searchSubSteps substeps
	b2fGrid grid;

	b2Array( b2fShape ) shapes;
	// The outlines of the soft bodies among the bodies, each in its body's frame
	b2Array( b2Vec2 ) outlines;
	// When liquid lies outside its bulk, shapes are gathered with several queries, and this marks each shape of the
	// world, by its index there, with the gather that took it, so it is taken once
	b2Array( int ) gatherMark;
	int gatherSerial;
	bool gatherMarking;
	b2Array( b2fBody ) bodies;
	// Where each body of the world is in bodies, by its index in the world; good only where that entry is below
	// the count of bodies and its body has this index, so it needs no clearing between steps
	b2Array( int ) bodyOfIndex;
	// For each body of the world, by its index in the world, two entries: the size pass's serial when it last graded
	// liquid by the body, and the body's generation plus one then, zero for none (fluid_adapt.c)
	b2Array( int ) gradedBodies;
	int gradeSerial;
	// The size pass goes in rounds of def.adaptiveSteps steps (fluid_adapt.c): this step's place in the round, seconds
	// run since the last measuring and the last change of sizes, and whether depths are measured and not yet used
	int sizeStep;
	float measureElapsed, changeElapsed;
	bool depthsReady;
	// What each chunk of particles gives each body in a substep, B2F_CHUNK_COUNT times the bodies, then the totals,
	// summed afterwards. A chunk reaches few of the bodies, so only the slots it writes are cleared and summed: each
	// slot holds the substep's serial in reactionStamps once written in it, and each chunk lists the bodies it wrote,
	// in reactionBodies, from chunk times the bodies on, reactionCounts of them.
	b2Array( b2fReaction ) reactions;
	b2Array( int ) reactionStamps;
	b2Array( int ) reactionBodies;
	int reactionCounts[B2F_CHUNK_COUNT];
	int reactionSerial;
	b2Array( b2fPatch ) patches;
	// The shapes in the blocks of each substep's grid, and the shapes forces do not move in a grid over them, once a
	// step, for finding patches; and the shapes in the blocks of the sleep grid, for asleep particles
	b2fShapeBins shapeBins, fixedBins, sleepBins;
	// The reach the shapes' bounds were last grown by, besides each shape's radius (SetShapeBounds): maxRadius then,
	// which the sort may change before the substep searches them
	float shapeReach;
	// Scratch for finding patches, one of each per shape: the shapes of each body in order, a mark per shape, and
	// the candidates of one query
	b2Array( int ) bodyShapes;
	b2Array( int ) shapeMark;
	b2Array( int ) candidates;

	// Set per step and substep. Gravity is the world's; each liquid scales it by its gravityScale.
	float h;
	b2Vec2 worldGravity;

	// Density box tables, sized to the liquid's bounds
	double *boxMass, *boxPx, *boxPy, *boxMixed;
	unsigned char *boxLiquid, *boxNeeded;
	float *boxDepth, *boxFlow;
	int boxCapacity;
	// The tables keep only the columns and rows of cells with liquid or read: each column's and row's rank among those
	// kept, and the column and row each kept one is
	b2Array( int ) boxRank;
	b2Array( int ) boxLines;
	// The ranks each box reaches from each kept column and row, by level
	b2Array( int ) boxBounds;
	// Liquid in parts far apart is measured a part at a time (fluid_adapt.c): the axes that find the parts, the particles
	// of each part in turn, and where each part's run starts in that list
	b2fAxis partAxes[2];
	b2Array( int ) partList;
	b2Array( int ) partStart;
	b2Array( int ) partOf;
	// Scratch for the size pass (fluid_adapt.c): how near a body must come to each particle to make it finer, and the
	// shapes that grade binned into squares, b2fGradeBins: the shapes, each square's largest distance, where each
	// square's list starts and the lists
	b2Array( b2fFloat ) sizeNear;
	b2Array( int ) graders;
	b2Array( b2fFloat ) gradeNear;
	b2Array( int ) gradeStart;
	b2Array( int ) gradeList;
	// Scratch for the exchange at the end of a step (fluid_adapt.c): each giver's partner candidates, found on the workers
	// in the last substep, up to B2F_MERGE_CANDIDATES a particle, and how many, or -1 for a giver with more, which the
	// exchange searches itself; and whether this step's are there
	b2Array( int ) mergeCandidates;
	b2Array( int ) mergeCandidateCount;
	bool candidatesFound;
	// Scratch for building a grid on every worker (fluid_grid.c): each chunk's bounds and largest size, how many of
	// each chunk's particles are in each row of blocks, and with several chunks each particle's row and the particles
	// in row order, and the largest size in each row
	b2Array( b2fGridChunk ) gridChunks;
	b2Array( int ) gridRows;
	b2Array( int ) gridRowOf;
	b2Array( int ) gridRowOrder;
	b2Array( b2fFloat ) gridRowLargest;
	// Scratch for laying out axes: which bins along x and along y hold particles
	b2BitSet axisBits[2];

	// What b2Fluid_BuildSurface made last and its scratch, NULL until it is called (fluid_surface.c)
	struct b2fSurface* surface;

	b2FluidProfile profile;
	// This step's substeps, which ran inside the solver's, for the world's profile
	float subStepTime;
	float measureTime;
	// The size pass's part in the step's last substep (b2fSizeTargets): its time, the substep it ran in, counted from 1,
	// or 0 when it did not run, and the substeps this step runs
	float targetsTime;
	int targetsSubStep;
	int stepSubStepCount;
	// The prepare before a step, which settling spawns divides (b2PrepareFluid): when it began, and the substep the
	// spawns settle at
	uint64_t prepareTicks;
	float prepareH;

	// What the liquid tells the caller after each step (fluid_state.c). Time and substeps the liquid ran this step.
	float stepTime;
	int stepSubSteps;
	b2Array( b2fBodyRecord ) records;
	// The record of each body, by its index in the world, plus one; zero for none. A destroyed body's slot can point
	// at its record until the record goes, so the id in the record is checked.
	b2Array( int ) recordOfBody;
	b2Array( b2fSensor ) sensors;
	// Mass of each liquid within reach of each body in the last substep, to find which liquid a body is in
	b2Array( b2fFloat ) bodyLiquidMass;
	b2Array( b2FluidBodyBeginEvent ) bodyBeginEvents;
	b2Array( b2FluidBodyEndEvent ) bodyEndEvents;
	b2Array( b2FluidSensorBeginEvent ) sensorBeginEvents;
	b2Array( b2FluidSensorEndEvent ) sensorEndEvents;
};

// The substep the solver's moves were tuned at, 4 substeps at 60 Hz. The pressure, near pressure, cohesion and adhesion
// moves are scaled by ( h / B2F_STEP_REFERENCE )^2, Clavet et al. 2005's Δt² in Eq. 3 and 6 with the constant folded
// into the stiffness, so a pool squeezes the same at any substep up to this one (findings 91). The reference is ours.
#define B2F_STEP_REFERENCE ( 1.0f / 240.0f )

// The most the moves are scaled, which keeps them from growing past the reference: a substep longer than 1/240 s, under
// 4 substeps at 60 Hz, moves as at the reference, so liquid there is softer than at 4. Empirical, from default water
// only (findings 91): in a still 10 m pool at 2 substeps, moves scaled up by 1.25, 1.5, 1.78, 2 and 4 keep the floor
// corners ringing at rms 0.030, 0.091, 0.169, 0.226 and 0.830 m/s, where unscaled it settles to 0.0002; at 3 substeps,
// scaled by its own 1.78, findings 78's corner ring holds at 0.05 m/s. The same moves at 4 substeps, under a 1.78 times
// smaller load, settle: the ring is findings 78's limit under load. That the squeezed corners are at the limit of one
// Jacobi substep is a guess, not measured. The cap is relative to each liquid's own stiffness, so a softer liquid is not
// stiffened at long substeps though it might take it, and a stiffer one may ring already at the reference. Ours.
#define B2F_STEP_SCALE_MAX 1.0f

// What the pressure, near pressure, cohesion and adhesion moves are scaled by at substep h
static inline float b2fStepScale( float h )
{
	float ratio = h / B2F_STEP_REFERENCE, scale = ratio * ratio;
	return scale < B2F_STEP_SCALE_MAX ? scale : B2F_STEP_SCALE_MAX;
}

// 0.5 to the power x for x >= 0, from float arithmetic alone so that every platform gets the same bits, which powf
// does not promise: the C libraries round it differently. 2^-x = 2^-n e^-y with y = (x - n) ln 2 in [0, ln 2), where
// a degree 8 Taylor series is off by under 1e-7.
static inline float b2fHalfPower( float x )
{
	float n = floorf( x );
	float y = ( x - n ) * 0.69314718f;
	float e = 1.0f;
	for ( int k = 8; k > 0; --k )
	{
		e = 1.0f - e * y / (float)k;
	}
	return ldexpf( e, -(int)n );
}

// How many times x halves 1, -log2 x for x in (0, 1], from float arithmetic alone like b2fHalfPower. x = m 2^e with m in
// [sqrt(1/2), sqrt(2)), where ln m = 2 atanh s, s = (m - 1) / (m + 1), and five terms of its series are off by under
// 1e-8.
static inline float b2fHalvings( float x )
{
	int e;
	float m = frexpf( x, &e );
	if ( m < 0.70710678f )
	{
		m *= 2.0f;
		e -= 1;
	}
	float s = ( m - 1.0f ) / ( m + 1.0f ), s2 = s * s;
	float ln = 2.0f * s * ( 1.0f + s2 * ( 1.0f / 3.0f + s2 * ( 1.0f / 5.0f + s2 * ( 1.0f / 7.0f + s2 / 9.0f ) ) ) );
	return -( (float)e + ln * 1.44269504f );
}

// The share of its sliding speed a particle touching a shape loses in a substep h, for a friction that is the share it
// loses in B2F_STEP_REFERENCE. What is left multiplies from substep to substep, so over the same time the same is left at
// any shorter substep: ( 1 - friction )^( h / reference ). A longer substep keeps the friction as it is, as the moves
// above keep theirs. Liquid on a slope or round a turning circle already grips more there, and scaled up it gripped more
// still: at friction 0.1 a slab of water on a slope of 10 degrees ran at 1.8 m/s after 2 s with 4 substeps, at 0.8 with
// 2, and scaled up at 0.5 (findings 181).
static inline float b2fWetFriction( float friction, float h )
{
	if ( h >= B2F_STEP_REFERENCE || friction >= 1.0f )
	{
		return friction;
	}
	return 1.0f - b2fHalfPower( h / B2F_STEP_REFERENCE * b2fHalvings( 1.0f - friction ) );
}

// How much of its liquid's cohesion a particle has: with porosity, it goes up to damp and down again to soaked
// (Lenaerts and Dutre 2009, Eq. 6, with none when dry)
static inline float b2fBond( const b2fFluid* f, int i )
{
	if ( ( f->porousLiquids >> f->liquid[i] & 1u ) == 0 )
	{
		return 1.0f;
	}
	float w = f->wetness[i];
	return w < B2F_DAMP ? w * ( 1.0f / B2F_DAMP ) : ( w < 1.0f ? ( 1.0f - w ) * ( 1.0f / ( 1.0f - B2F_DAMP ) ) : 0.0f );
}

// The sine of a grain's friction angle: with porosity it goes from damp to soaked, as the friction of Lenaerts and Dutre 2009
// section 3 does, to what the soaked sand has instead of none
static inline float b2fGrainSine( const b2fFluid* f, int i )
{
	int l = f->liquid[i];
	float sine = f->grainSine[l];
	if ( ( f->porousLiquids >> l & 1u ) != 0 && f->wetness[i] > B2F_DAMP )
	{
		sine += ( f->soakedSine[l] - sine ) * ( ( f->wetness[i] - B2F_DAMP ) * ( 1.0f / ( 1.0f - B2F_DAMP ) ) );
	}
	return sine;
}

// A particle's mass over its area: its liquid's density, and for sand what it has taken in
static inline float b2fDensity( const b2fFluid* f, int i )
{
	float density = f->liquids[f->liquid[i]].def.density;
	return f->porousLiquids != 0 ? density + f->soaked[i] : density;
}

static inline void b2fCopyParticle( b2fFluid* f, int to, int from )
{
#define B2F_COPY_FIELD( type, name ) f->name[to] = f->name[from];
	B2F_PARTICLE_FIELDS( B2F_COPY_FIELD )
	if ( f->adaptMass != NULL )
	{
		B2F_DEPTH_FIELDS( B2F_COPY_FIELD )
	}
	if ( f->speedMemory != NULL )
	{
		B2F_SPEED_FIELDS( B2F_COPY_FIELD )
	}
	if ( f->springFormed != NULL )
	{
		B2F_SPRING_FIELDS( B2F_COPY_FIELD )
	}
	if ( f->shear != NULL )
	{
		B2F_GRAIN_FIELDS( B2F_COPY_FIELD )
	}
	if ( f->viscousChange != NULL )
	{
		B2F_THICK_FIELDS( B2F_COPY_FIELD )
	}
#undef B2F_COPY_FIELD
}

static inline void b2fClearParticle( b2fFluid* f, int i )
{
#define B2F_CLEAR_FIELD( type, name ) f->name[i] = ( type ){ 0 };
	B2F_PARTICLE_FIELDS( B2F_CLEAR_FIELD )
	if ( f->adaptMass != NULL )
	{
		f->adaptDepth[i] = -1.0f;
	}
	if ( f->speedMemory != NULL )
	{
		B2F_SPEED_FIELDS( B2F_CLEAR_FIELD )
	}
	if ( f->springFormed != NULL )
	{
		B2F_SPRING_FIELDS( B2F_CLEAR_FIELD )
	}
	if ( f->shear != NULL )
	{
		B2F_GRAIN_FIELDS( B2F_CLEAR_FIELD )
	}
	if ( f->viscousChange != NULL )
	{
		B2F_THICK_FIELDS( B2F_CLEAR_FIELD )
	}
#undef B2F_CLEAR_FIELD
}

// Every particle in the square of cells within reach cells of particle i's in the grid of awake particles, itself
// included if awake, and then in the square within sleepReach cells of its cell in the sleep grid. Each row of a square
// is one run of particles, since they are sorted by cell along rows. A grid's border is wide enough that no square
// runs off it. A grid with no particles is not searched, nor the sleep grid with a sleepReach below zero.
#define FOR_NEIGHBOURS_WITHIN( f, i, j, reach, sleepReach )                                                                    \
	for ( int g_ = ( f )->activeCount > 0 ? 0 : 1, last_ = ( f )->settledCount > 0 ? 2 : 1; g_ < last_; ++g_ )                 \
		for ( const b2fGrid* grid_ = g_ == 0 ? &( f )->grid : &( f )->sleepGrid; grid_ != NULL; grid_ = NULL )                   \
			for ( int r_ = g_ == 0 ? ( reach ) : ( sleepReach ), row_ = -r_, cell_ = g_ == 0 ? ( f )->cell[i] : ( f )->sleepCell[i]; \
				  row_ <= r_; ++row_ )                                                                                           \
				for ( int j = grid_->start.data[cell_ + row_ * grid_->width - r_], end_ = grid_->start.data[cell_ + row_ * grid_->width + r_ + 1]; \
					  j < end_; ++j )

#define FOR_NEIGHBOURS( f, i, j )                                                                                       \
	FOR_NEIGHBOURS_WITHIN( f, i, j, ( f )->grid.uniformWindow > 0 ? ( f )->grid.uniformWindow : ( f )->window[i], ( f )->sleepWindow[i] )

// The particles of a run: those listed from first to last, or with no list the particles first to last themselves
#define FOR_RUN( list, first, last, i ) for ( int k_ = ( first ), i = 0; k_ < ( last ) && ( i = ( list ) != NULL ? ( list )[k_] : k_, true ); ++k_ )

// A shape's outline where it is now, and its bounds in the world, for testing whether particle centres are inside it.
// Every call that picks particles in a region tests this one outline (b2fPicks), whatever the region's type: a box
// has the type b2_shapeTypeCount and is its bounds alone, so its test is four compares, and a proxy is turned into a
// circle, capsule or polygon once per call.
typedef struct b2fOutline
{
	b2WorldTransform transform;
	b2ShapeType type;
	b2Polygon polygon;
	b2Circle circle;
	b2Capsule capsule;
	b2fCoord minX, minY, maxX, maxY;
} b2fOutline;

// fluid.c
b2fFluid* b2fGetFluid( b2FluidId fluidId );
// A fluid with room for capacity particles and no liquids, as b2CreateFluid makes one
b2fFluid* b2fMakeFluid( struct b2World* world, const b2FluidDef* def, int capacity );
// Rebuilds what the passes read from the liquids' settings
void b2fUpdateLiquids( b2fFluid* f );
// Springs find their partners by id in a table of where each id is this substep (b2fBuildIdMap). The slot is the high
// bits of the id times 2^32 over the golden ratio (Fibonacci hashing). Ids only grow, so after spawns, splits and
// drains the live ids can span many table sizes: the id itself, or the low bits of the product, would put ids that
// differ by a multiple of the table size in the same slot, and a block of such ids would make one long run to probe
// through.
static inline unsigned int b2fIdHash( const b2fFluid* f, int id )
{
	return ( (unsigned int)id * 2654435761u ) >> f->idMapShift;
}

static inline int b2fFindParticle( const b2fFluid* f, int id )
{
	unsigned int slot = b2fIdHash( f, id );
	while ( f->idMap[slot].id != -1 )
	{
		if ( f->idMap[slot].id == id )
		{
			return f->idMap[slot].index;
		}
		slot = ( slot + 1 ) & (unsigned int)f->idMapMask;
	}
	return -1;
}

// Makes the fields only adaptive sizes, adaptiveSpeed or springs use, if not made yet
void b2fAllocateOptional( b2fFluid* f, bool adapt, bool speed, bool springs, bool grains, bool thick );
// Makes room for at least needed particles, doubling, up to maxCapacity. Not during a substep.
// Returns false if needed is past maxCapacity.
bool b2fGrow( b2fFluid* f, int needed );
// Clears marked for the fluid's particles, for the caller to set the bits of those to remove
void b2fClearMarks( b2fFluid* f );
// Removes the particles with their bit set in marked, keeping the order of the rest. The particle fields and the
// carried fields go with each particle; the grid of the last sort no longer holds. Not during a substep. Returns how
// many went.
int b2fRemoveMarked( b2fFluid* f );
// The liquid's index in its fluid
int b2fGetLiquid( b2LiquidId liquidId, b2fFluid** fluid );
// For the calls that act between steps: asserts the world is not locked, and returns whether it is
bool b2fWorldLocked( b2FluidId fluidId );
// The liquid a call that picks particles acts on, or -1 for every liquid when the id is null
int b2fPickLiquid( b2fFluid* f, b2LiquidId liquidId );
// The id of the liquid in a slot
b2LiquidId b2fMakeLiquidId( const b2fFluid* f, int index );
// A bit for each live liquid that collides with a shape of this filter: each one's mask includes the other's category
b2fLiquidSet b2fLiquidsCollidingWith( const b2fFluid* f, b2Filter filter );

// grid.c
// Files the asleep particles if they need it (b2fFileAsleep), and sorts the awake ones (b2fSortAwake). With no
// context, on this thread, as outside a step.
void b2fSortParticles( b2fFluid* f, b2SubStepContext* context );
// Whether particles were added, removed or reordered, or fell asleep or woke, since the asleep ones were last filed
bool b2fNeedsFiling( const b2fFluid* f );
// Puts the awake particles first, in the order they were in, and the asleep ones after them, sorted into the sleep
// grid, and gives those their cells there
void b2fFileAsleep( b2fFluid* f, b2SubStepContext* context );
// Sorts the awake particles into the grid, and gives them their cells there and in the sleep grid
void b2fSortAwake( b2fFluid* f, b2SubStepContext* context );
// Finds which liquids each block of a grid holds, or clears the table of them while every liquid pushes on every other.
// With from, the particles are not in the grid's order yet, and particle from[k] is the one to go to k.
void b2fFindBlockLiquids( b2fFluid* f, b2SubStepContext* context, b2fGrid* grid, const int* from );
// Finds which awake particles need to search further than their windows for those they will meet in the next ahead
// seconds, just after the sort (closingCells)
void b2fFindClosing( b2fFluid* f, b2SubStepContext* context, float ahead );
// Gives the awake particles, moved since the sort, their cells in the sleep grid, for a substep that keeps the order
void b2fFindSleepCells( b2fFluid* f, b2SubStepContext* context );
// The bounds of the particles first to last, or those list holds from first to last, and the part of them a grid of this cell and border covers: all of them,
// and false, when their bounds fit the grid's limits, or when the box found below leaves out more than one particle in
// B2F_BULK_OUTSIDE. Otherwise true, and the bulk is a box that fits and holds as many particles as it can, found along
// each axis in turn, and outside, unless null, is how many particles lie outside it. One thread, in particle order, so
// it does not depend on worker count.
bool b2fFindBulk( const b2fFluid* f, const int* list, int first, int last, float cell, int border, b2fBox* all, b2fBox* bulk,
				  int* outside );
// An axis of one stretch, a cell of this inverse size from origin
void b2fPlainAxis( b2fAxis* axis, b2fCoord origin, float inverse );
// Starts laying out an axis over coordinates from lo to hi in cells of this size, with the bits of the given scratch.
// Each coordinate of a particle is then marked, and b2fFinishAxis lays the axis out.
void b2fBeginAxis( b2fFluid* f, int which, b2fAxisLayout* layout, b2fCoord lo, b2fCoord hi, float cell );
void b2fMarkAxis( b2fAxisLayout* layout, b2fCoord v );
// The bin a coordinate marks
uint32_t b2fAxisBin( const b2fAxisLayout* layout, b2fCoord v );
// Lays out the axis from the marks: border empty cells before the first particle, a stretch for each run of marked bins,
// and gaps of more than gap empty cells between runs cut to gap. Returns the cells from the grid's corner to the last
// particle's, with border cells after it, or more than limit, where it stops.
int b2fFinishAxis( b2fAxis* axis, const b2fAxisLayout* layout, int border, int gap, int limit );
void b2fFreeAxis( b2fAxis* axis );
// Finds the parts of the liquid, apart along x or y by more than gap empty cells of this size: the particles in one
// stretch of each of the axes laid out over them (b2fFinishAxis), kept in partAxes. Lists the particles of each part in
// partList, part after part, each part's in particle order, from partStart[p] to partStart[p + 1], and returns how many
// parts there could be, x stretches times y stretches. Returns 1, listing nothing, for one part, or too many to list.
int b2fFindParts( b2fFluid* f, float cell, int gap );
// Whether a grid of this cell and border over the box fits the limits of a grid over count particles
bool b2fFitsGrid( const b2fBox* box, float cell, int border, int count );

// solver.c
void b2fPredict( b2fFluid* f, b2SubStepContext* context );
void b2fRelaxDensity( b2fFluid* f, b2SubStepContext* context );
void b2fUpdateVelocities( b2fFluid* f, b2SubStepContext* context );
void b2fRelaxSprings( b2fFluid* f, b2SubStepContext* context );
// Frees the pair passes' scratch (fluid_solver.c)
void b2fFreePairs( b2fFluid* f );

// The cells a particle searches in each grid, as offsets from its cell there: columns x0 to x1 of rows y0 to y1,
// spans[0] in the grid of awake particles and spans[1] in the sleep grid
typedef struct b2fSpan
{
	int x0, x1, y0, y1;
} b2fSpan;

// The cells of a particle's window in a grid with uniform sizes, as offsets from its cell, that the square of reach
// around it overlaps: columns x0 to x1 of rows y0 to y1. Cells there are half a radius and a skin wide (BuildGrid), so a
// window is 5 by 5 cells, 2.75 radii a side, and the square cuts it to 4 or 5 rows and columns by where the particle is
// in its cell: the 3 m pool's density pass scanned 41.9 candidates a particle in main's 3 by 3 cells of 1.1 radii, and
// 25.5 in this square (findings 124). Every particle within reach is inside the square, so a pass keeps the same pairs
// as the whole window would, in the same order. That holds while particles are where the grid was built from, which is
// why a liquid with springs, whose pass moves particles after the sort, searches whole windows; so do a cut grid, whose
// cells are not a fixed size apart, and one over the bulk alone, whose edge cells hold particles beyond them. A particle
// outside the grid, clamped into an edge cell, as an asleep one may be, has its square clamped to one cell past the
// window, which keeps every cell of the window its square overlaps. B2F_SPAN_MARGIN, in cells, covers rounding:
// positions in cells are floats up to B2F_GRID_SIDE.
#define B2F_SPAN_MARGIN 0.01f

static inline b2fSpan b2fWindowSpan( const b2fGrid* grid, b2Pos p, float reach, int r, bool trim )
{
	b2fSpan span = { -r, r, -r, r };
	if ( trim == false || r < 0 )
	{
		return span;
	}
	// The particle's cell, as b2fGridCell finds it
	float inv = grid->ax.inverse;
	float tx = (float)( p.x - grid->x ) * inv, ty = (float)( p.y - grid->y ) * inv;
	float lo = (float)grid->border, hiX = (float)( grid->width - 1 - grid->border ), hiY = (float)( grid->height - 1 - grid->border );
	int cx = (int)( tx > lo ? ( tx < hiX ? tx : hiX ) : lo );
	int cy = (int)( ty > lo ? ( ty < hiY ? ty : hiY ) : lo );
	float rc = reach * inv + B2F_SPAN_MARGIN;

	// The square's sides as offsets from the cell, clamped to one cell past the window, then floored: shifted positive
	// first, so the conversion's truncation floors
	float side = (float)( r + 1 ), shift = (float)( r + 2 );
	float fx = tx - (float)cx, fy = ty - (float)cy;
	float ax = b2ClampFloat( fx - rc, -side, side ), bx = b2ClampFloat( fx + rc, -side, side );
	float ay = b2ClampFloat( fy - rc, -side, side ), by = b2ClampFloat( fy + rc, -side, side );
	int x0 = (int)( ax + shift ) - ( r + 2 ), x1 = (int)( bx + shift ) - ( r + 2 );
	int y0 = (int)( ay + shift ) - ( r + 2 ), y1 = (int)( by + shift ) - ( r + 2 );
	span.x0 = x0 > -r ? x0 : -r;
	span.x1 = x1 < r ? x1 : r;
	span.y0 = y0 > -r ? y0 : -r;
	span.y1 = y1 < r ? y1 : r;
	return span;
}

// How the next b2fRelaxDensity has its pairs: again from the lists it has, or from a search for this substep and those of
// the next ahead seconds (b2fPairSettings)
static inline void b2fSetSearch( b2fFluid* f, bool again, float ahead )
{
	f->pairSettings.again = again;
	f->pairSettings.ahead = ahead;
	f->pairSettings.skin = ahead > 0.0f ? 1.0f + B2F_SEARCH_SKIN : 1.0f;
}

// fluid_pairs_wide.inl: the pair passes' loops over one chunk, at width 4 and 8 as the density and move loops below.
// b2fPairSearch lists the chunk's pairs and adds their densities into its sums, from sums; it returns false, and leaves
// the sums, if the chunk's lists were too short, which the caller grows before running it again. b2fPairsAgain adds the
// densities of pairs listed in an earlier substep, from where the particles are now. b2fPairMoves adds the pairs' moves
// into its sums, from sums. Every width gives the same lists and sums, bit for bit.
bool b2fPairSearchW4( const b2fFluid* f, b2fPairChunk* chunk, b2fPairDensity* sums );
bool b2fPairSearchW8( const b2fFluid* f, b2fPairChunk* chunk, b2fPairDensity* sums );
void b2fPairsAgainW4( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairDensity* sums );
void b2fPairsAgainW8( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairDensity* sums );
// Sand's shear stress (fluid_shear.c): the gradients and new stresses, a task a chunk of pairs each, run between the density
// and move passes, and the stress's part of the pairs', asleep neighbours' and walls' moves
b2Vec2 b2fLastMove( const b2fFluid* f, int i );
void b2fShearGradientTask( int start, int end, int worker, void* context );
void b2fShearStressTask( int start, int end, int worker, void* context );
b2Vec2 b2fShearAsleepMove( const b2fFluid* f, int i, int j, float dx, float dy, float l, float q, float ih );
void b2fShearWallMove( const b2fFluid* f, int i, float radius, float friction, b2fContact* contact );

// fluid_viscous.c
void b2fRelaxViscosity( b2fFluid* f, b2SubStepContext* context );
void b2fDestroyViscosity( b2fFluid* f );
// Carry the bodies' viscousChange over the gather, which lists the bodies anew
void b2fKeepViscousBodies( b2fFluid* f );
void b2fReturnViscousBodies( b2fFluid* f );

// The area a particle of this size fills at rest, which b2FluidAmount counts and an emitter pays with
static inline double b2fRestArea( float size )
{
	return 0.8660254 * size * size;
}

// The kernel is ( 6 / ( pi h^2 ) ) q^2, so a pair at q and distance r has the factor 8 x 12 q / ( pi h^3 r ) times the
// viscosity and both areas, 8 being Weiler's 2 ( d + 2 ) in two dimensions. On a lattice at rest that slowed a shear wave at 0.78
// of the rate it should, at any spacing and wavelength tried, which the last factor makes up for.
#define B2F_VISCOUS_KERNEL ( 1.0f / 0.78f * 96.0f / B2_PI )

// The solve's vectors, two floats a particle: the speeds, what is left, the matrix times it, and the directions, all over
// mass; and each particle's mass and one over it, twice
typedef struct b2fViscousFloats
{
	float *x, *u, *out, *p, *s, *mass, *inverse;
} b2fViscousFloats;

// What a pair of particles of liquids a and b weighs, but for the two sizes and the distance: by the harmonic mean of the two
// liquids' viscosities times their densities, which is theirs in one liquid, and nothing beside one that is not thick
static inline float b2fViscousWeight( const b2fFluid* f, int a, int b )
{
	const b2LiquidDef *da = &f->liquids[a].def, *db = &f->liquids[b].def;
	float first = da->viscosity * da->density, second = db->viscosity * db->density;
	float thickness = a == b ? first : ( first > 0.0f && second > 0.0f ? 2.0f * first * second / ( first + second ) : 0.0f );
	float area = (float)b2fRestArea( 1.0f );
	return f->h * thickness / B2F_REST_FILL * area * area * B2F_VISCOUS_KERNEL;
}

// fluid_viscous_wide.inl, a chunk of pairs or a run of floats each
#define B2F_VISCOUS_LOOPS( W )                                                                                                          \
	void b2fViscousLines##W( const b2fFluid* f, const b2fPairChunk* c, const b2Vec2* speeds, int* js, b2Vec2* lines, int* counts,       \
							 b2fPairDensity* turns );                                                                                   \
	void b2fViscousPairs##W( const b2fPairChunk* c, const int* js, const b2Vec2* lines, const int* counts, const b2Vec2* speeds,        \
							 b2Vec2* sums );                                                                                            \
	void b2fViscousDensity##W( const b2fFluid* f, const b2fPairChunk* c, const b2Vec2* moves, b2fPairDensity* sums );                   \
	double b2fViscousOwn##W( const b2fViscousFloats* v, int first, int end, const float* drag );                                        \
	double b2fViscousStep##W( const b2fViscousFloats* v, int first, int end, float alpha, float beta );
B2F_VISCOUS_LOOPS( W4 )
B2F_VISCOUS_LOOPS( W8 )

// fluid_soak.c
// At the end of a step's last substep: sand takes in the liquid beside it and passes it on
void b2fSoak( b2fFluid* f, b2SubStepContext* context );
// After a step's reports and changes of size: removes the particles of liquid that sand has taken in
void b2fRemoveSoaked( b2fFluid* f );
// Makes a new grain this wet, with the weight of the first liquid that soaks into its sand
void b2fSetWetness( b2fFluid* f, int i, float wetness );
// A particle's area at rest, but for what sand has taken in of it
double b2fAreaLeft( const b2fFluid* f, int i );

// Which liquids a list of count of them is, a bit each, or every one for a count of zero. False, with an assert and a log, if
// one is not this fluid's.
bool b2fLiquidMask( const b2fFluid* f, const b2LiquidId* liquids, int count, b2fLiquidSet* mask );
// The size to draw a particle at: that of what is left of liquid that sand has partly taken in
static inline float b2fDrawnSize( const b2fFluid* f, int i )
{
	if ( f->wetness == NULL || ( f->soakingLiquids >> f->liquid[i] & 1u ) == 0 )
	{
		return f->size[i];
	}
	float left = 1.0f - f->wetness[i];
	return left > 0.0f ? sqrtf( left ) * f->size[i] : 0.0f;
}

// fluid_surface.c
void b2fFreeSurface( b2fFluid* f );
// The surface is worked out over a grid of corners fixed in the world, in blocks this many corners a side: a strip of
// blocks along x at a time, holding only the blocks with liquid.
#define B2F_SURFACE_SHIFT 4
#define B2F_SURFACE_BLOCK ( 1 << B2F_SURFACE_SHIFT )
// A particle's blob reaches this many times its size, and is this high at its middle, so that blobs of liquid at rest,
// a particle for each square of its size, add up to 1: scale (1 - r^2 / R^2)^2 has the integral scale pi R^2 / 3
#define B2F_BLOB_REACH 1.5f
#define B2F_BLOB_SCALE ( 3.0f / ( B2_PI * B2F_BLOB_REACH * B2F_BLOB_REACH ) )

// A particle as a blob on the corners: the first corner within its reach and how many there are each way, that corner's
// offset from the particle, in cells, and one over its reach squared, in cells
typedef struct b2fBlob
{
	int column, row, columns, rows;
	float x, y, inverse;
	int liquid;
} b2fBlob;

// The strip being worked out: B2F_SURFACE_BLOCK rows of cells, so one more of corners, the last shared with the next
// strip. Each liquid in it has a plane of corners, rows of stride. columnOf gives each block along x its place in the rows.
typedef struct b2fSurfaceStrip
{
	int firstRow, firstBlock, stride;
	size_t planeSize;
	const int* columnOf;
	const int* planeOf;
	float* planes;
} b2fSurfaceStrip;

// fluid_surface_wide.inl
void b2fAddBlobsW4( const b2fBlob* blobs, const int* list, int count, const b2fSurfaceStrip* strip );
void b2fAddBlobsW8( const b2fBlob* blobs, const int* list, int count, const b2fSurfaceStrip* strip );

void b2fAddEarlierSums( const b2fFluid* f, int c, float* own, const float* all, int floats );

void b2fPairMovesW4( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairMove* sums );
void b2fPairMovesW8( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairMove* sums );
void b2fShearGradientsW4( const b2fFluid* f, const b2fPairChunk* chunk, b2fShearSum* sums );
void b2fShearGradientsW8( const b2fFluid* f, const b2fPairChunk* chunk, b2fShearSum* sums );
void b2fShearMovesW4( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairMove* sums );
void b2fShearMovesW8( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairMove* sums );

// fluid_density_wide.inl: the shell's density loop for particle i over the spans, at width 4 (fluid_wide_w4.c, scalar in
// builds without SIMD) and 8 (fluid_wide_w8.c, AVX2, only where B2_SIMD_HAS_WIDTH_8). Each keeps particle i's pairs
// within reach, the first B2F_PAIRS_PER_PARTICLE in candidate order, and returns how many there are; sums gets the
// density and near density without the wall terms. Every width gives the same results, bit for bit. b2fDensity is
// Density's, with sizes that vary and liquids that may not push on each other; b2fUniformDensity is UniformDensity's,
// for one liquid of uniform size.
int b2fDensityW4( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] );
int b2fUniformDensityW4( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] );
int b2fDensityW8( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] );
int b2fUniformDensityW8( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] );

// boundary.c
void b2fGatherShapes( b2fFluid* f );
void b2fWakeReached( b2fFluid* f );
void b2fUpdateBodies( b2fFluid* f );
void b2fApplyPending( b2fFluid* f );
// The contacts of the awake particles and the shell, which this finds first (b2fFindShell); with all, of every asleep
// particle too, as in the first substep of a step
void b2fFindContacts( b2fFluid* f, b2SubStepContext* context, bool all );
void b2fCollide( b2fFluid* f, b2SubStepContext* context );
void b2fHoldBodies( b2fFluid* f );
void b2fCollideHeld( b2fFluid* f, b2SubStepContext* context );
bool b2fShapeDistance( const b2fShape* s, b2Vec2 p, float* distance, b2Vec2* normal );
// A Box2D shape's outline in its body's frame, into shape's type, p1, p2, radius and polygon; false for a type the
// liquid does not handle
struct b2Shape;
bool b2fShapeOutline( const struct b2Shape* source, b2fShape* shape );

// sleep.c
// Reads whether particles may sleep this step, and wakes them all if they may not or if gravity changed
void b2fPrepareSleep( b2fFluid* f, b2Vec2 gravity );
// Lists the asleep particles that take part in this substep, the shell, before the contacts: those with awake
// particles in their search window, and those filed in this substep
void b2fFindShell( b2fFluid* f, b2SubStepContext* context );
// Adds an asleep particle to the shell, with its cell and window in the grid of awake particles
void b2fAddShell( b2fFluid* f, int i );
// Wakes the asleep particles near awake bodies, before the awake ones move. Returns whether any woke.
bool b2fWakeHeld( b2fFluid* f );
// Counts the asleep particles, and those asleep among the awake or awake among the asleep
void b2fCountAsleep( b2fFluid* f );
void b2fWakeParticle( b2fFluid* f, int i );
void b2fWakeAll( b2fFluid* f );

// A shape's factor on the liquids' adhesion, as set or as its body's type gives it (b2Shape_GetLiquidAdhesion)
struct b2Shape;
float b2fShapeAdhesion( struct b2World* world, const struct b2Shape* shape );

// Wakes the particles of the liquids in liquids, a bit each, whose centres are in a box
void b2fWakeBox( b2fFluid* f, b2fLiquidSet liquids, b2fCoord minX, b2fCoord minY, b2fCoord maxX, b2fCoord maxY );
// Fills the id table for this substep's order (fluid_solver.c)
void b2fBuildIdMap( b2fFluid* f );
// Keeps particles joined by springs asleep or awake together, reading the id table: wakes every asleep particle whose
// springs join it to an awake one, and, with settle, puts to sleep each group whose particles are all B2F_WAKE_CALM
void b2fSpringGroups( b2fFluid* f, bool settle );

// spawn.c
// Adds the rows each enabled emitter owes for a step of this time
void b2fStepEmitters( b2fFluid* f, float timeStep );
// Ends the emitters of a liquid that is being destroyed
void b2fDestroyEmitters( b2fFluid* f, int liquid );

// state.c
// Returns false for shapes with no inside, segments and chains
bool b2fMakeOutline( b2ShapeId shapeId, b2fOutline* outline );
// The outline of a region, or false for a region with no inside: a segment or chain shape, or bad input
bool b2fMakeRegionOutline( const b2FluidRegion* region, b2fOutline* outline );
// A box between two corners, and a circle
b2fOutline b2fMakeBoxOutline( b2Pos lower, b2Pos upper );
b2fOutline b2fMakeCircleOutline( b2Pos center, float radius );
// Whether a point inside the outline's bounds is inside its shape
bool b2fInsideShape( const b2fOutline* outline, b2Pos p );
// Whether a point is inside the outline, testing the shape only for points inside its bounds. A box is its bounds,
// edges included. Inline, since the calls that pick particles test every particle, and most are outside the bounds.
static inline bool b2fInsideOutline( const b2fOutline* s, b2Pos p )
{
	if ( p.x < s->minX || p.x > s->maxX || p.y < s->minY || p.y > s->maxY )
	{
		return false;
	}
	return s->type == b2_shapeTypeCount || b2fInsideShape( s, p );
}

// Whether a call that picks particles in a region takes particle i: one of that liquid, or of any for -1, whose centre
// is inside the outline. The outline is a region, so filters play no part.
static inline bool b2fPicks( const b2fFluid* f, int liquid, const b2fOutline* outline, int i )
{
	return ( liquid < 0 || f->liquid[i] == liquid ) && b2fInsideOutline( outline, f->pos[i] );
}
// Notes a sensor shape near the liquid this step, which counts the liquids in the mask. One that counts none is left out.
void b2fGatherSensor( b2fFluid* f, b2ShapeId shapeId, b2fLiquidSet liquids );
void b2fFinishStep( b2fFluid* f );
void b2fFreeState( b2fFluid* f );

// adapt.c
// The size pass, over the steps of a round. In the step's last substep, on the workers, b2fSizeTargets measures depths or
// works out the particles' target sizes, as the step's place in the round asks. At the end of the step b2fAdaptSizes
// changes sizes toward the targets if this step does. It returns whether the pass had a step to take part in.
void b2fSizeTargets( b2fFluid* f, b2SubStepContext* context );
bool b2fAdaptSizes( b2fFluid* f );
// Whether particle i is one of those that take their sizes at the start of the next step
static inline bool b2fWaitsForSize( const b2fFluid* f, int i )
{
	int l = f->liquid[i], id = f->id[i];
	if ( ( f->coarsenLiquids >> l & 1u ) == 0 || id < f->coarsenFrom[l] )
	{
		return false;
	}
	// The first range that ends past the id
	int low = 0, high = f->coarsenNot.count;
	while ( low < high )
	{
		int middle = ( low + high ) / 2;
		if ( f->coarsenNot.data[middle].end <= id )
		{
			low = middle + 1;
		}
		else
		{
			high = middle;
		}
	}
	return low == f->coarsenNot.count || id < f->coarsenNot.data[low].first;
}
// Whether particles wait since their spawn for their sizes before a step of h a substep; forgets them if none can change
bool b2fSpawnsWaiting( b2fFluid* f, float h );
// Gives them the sizes their depth asks for, with no movement, and settles them, on the workers of the context
// (b2SettleFluidSpawns) or on this thread with none
void b2fCoarsenSpawned( b2fFluid* f, b2SubStepContext* context, float h );
