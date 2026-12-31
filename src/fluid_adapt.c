// SPDX-License-Identifier: MIT
// Adaptive particle sizes: density boxes measure depth, and particles split, merge and trade mass toward the size
// their depth asks for, after Winchenbach et al. 2017.
#include "fluid_internal.h"

#include "physics_world.h"

// Particles are classed by mass relative to the target for their depth, as in Winchenbach et al. 2017.
enum
{
	b2f_tooSmall,	 // gives all its mass away and is removed
	b2f_small,		 // can receive mass
	b2f_good,
	b2f_large,		 // gives its excess to small neighbours
	b2f_tooLarge	 // splits
};

#define B2F_MAX_PARTNERS 6

// Partner candidates a giver keeps for the exchange, found on the workers (FindAllCandidates); one with more searches
// again in the exchange
#define B2F_MERGE_CANDIDATES 8

// How far a partner taking mass may be from the giver, in the partner's lattice sizes, over the liquid's spawnSpacing:
// just past the spawn lattice's pitch, so its nearest neighbours there are in reach and no further (findings 93), 1.1
// at the default 1.09. The reach follows the spacing because a spawn's even lattice past it finds no partner and
// starts fine: with the reach fixed at 1.1, 3 and 10 m pools spawned from 1.105 up first fell by 0.5 and 1.5-2 m.
#define B2F_PARTNER_MARGIN ( 1.1f / 1.09f )

// Children of a split sit this many of their lattice sizes from their neighbours on the ring. The spawn lattice's
// default pitch, but not the liquid's spawnSpacing: that is chosen for how a whole spawn settles, and a split happens in
// liquid that has already settled.
#define B2F_SPLIT_SPACING 1.09f

// Seconds for a particle's remembered speed to halve
#define B2F_SPEED_MEMORY 0.5f
#define B2F_MAX_CHILDREN 7

// Boxes asked per cell when measuring depth by fill, each this much smaller than the last
#define B2F_BOX_LEVELS 8
#define B2F_BOX_STEP 1.5f

// Box grid cells, in units of the finest spacing
#define B2F_BOX_CELL 2.0f

// Half width of the box flow is averaged over, as a fraction of the largest particle
#define B2F_FLOW_BOX 0.87f

// A box this full sits on a flat surface, so depth below the smallest box runs to zero at this fill
#define B2F_SURFACE_FILL 0.5

// Fill a cell on an interface between liquids takes from a box, over the cells along the box's width. At 2 a band
// of such cells across a box leaves it well short of full, so an interface grades sizes as air does. At 1, the
// layers of the Three Liquids scene were still settling after 40 seconds at ratio 10; at 2 they were flat by 20.
#define B2F_INTERFACE_FILL 2.0

// How full liquid at rest packs a lattice at particleSpacing, so that a box counts as full against what the liquid
// holds when still rather than against the spawn lattice. Liquid rests where near pressure's push balances two pulls,
// cohesion's and pressure's below rest density, and its packing follows their sum over the push. In weightless drops
// of cohesion 0.025 to 0.3, tensilePressure 0 to 1, and nearStiffness and stiffness halved and doubled, the 43 that
// held together lie on this line to within 0.05, and 0.085 at worst: 0.94 for the default liquid, 1.04 for oil and
// mercury, 1.21 for honey and 1.29 for slime. It stops rising near 1.3. Drops with a sum below about 0.9 fly apart,
// and pools of such liquid rest at about 0.9, which the floor follows. Weight packs liquid tighter still, so still
// liquid at any depth reads at least this. A fit to the solver's pair rule: a change to the kernel or the terms means
// measuring it again, as the fill within 0.6 of the radius of a weightless drop 3 m across, of uniform particles at
// the default spacing, after 15 s.
#define B2F_PACKING_BASE 0.782f
#define B2F_PACKING_SLOPE 0.17f
#define B2F_PACKING_MIN 0.87f
#define B2F_PACKING_MAX 1.3f
// Pressure's pull, for stiffness times tensilePressure, as cohesion
#define B2F_PACKING_TENSILE 2.5f

static float RestPacking( const b2LiquidTuning* t, float cohesion )
{
	if ( t->nearStiffness <= 0.0f )
	{
		return B2F_PACKING_MAX;
	}
	float pull = ( cohesion + B2F_PACKING_TENSILE * t->stiffness * t->tensilePressure ) / t->nearStiffness;
	float packing = B2F_PACKING_BASE + B2F_PACKING_SLOPE * pull;
	return packing < B2F_PACKING_MIN ? B2F_PACKING_MIN : ( packing > B2F_PACKING_MAX ? B2F_PACKING_MAX : packing );
}

// Mass found in a box, compared with a full one. A box that is all liquid says the particle is at least that deep.
// Going from large to small, the first full box gives the depth. Anything that is not liquid leaves a box short,
// whether air, a wall or a body, so liquid stays fine around all of them. Summed tables make every box four
// lookups, and asking per cell rather than per particle keeps the cost independent of the particle count.
static double BoxSum( const double* table, int stride, int x0, int y0, int x1, int y1 )
{
	return table[y1 * stride + x1] - table[y0 * stride + x1] - table[y1 * stride + x0] + table[y0 * stride + x0];
}

// Which particles a measurement takes: all of them, those near the bulk the grid covers, or the rest
enum
{
	b2f_allParticles,
	b2f_nearBulk,
	b2f_awayFromBulk
};

static inline bool Takes( const b2fFluid* f, int i, int part, const b2fBox* near )
{
	if ( part == b2f_allParticles )
	{
		return true;
	}
	b2Pos p = f->pos[i];
	bool inside = near->minX <= p.x && p.x <= near->maxX && near->minY <= p.y && p.y <= near->maxY;
	return inside == ( part == b2f_nearBulk );
}

// The cell a particle reads depth from, with the three after it along x and y, and how far it is across them. Clamped
// to the outer cells' centres before the weights are taken, so a particle in the outer half cell reads the edge cell
// alone.
static inline void ReadCell( b2Pos p, b2fCoord originX, b2fCoord originY, float cell, int width, int height, int* cx, int* cy, float* fx,
							 float* fy )
{
	float u = (float)( p.x - originX ) / cell - 0.5f, v = (float)( p.y - originY ) / cell - 0.5f;
	u = u < 0.0f ? 0.0f : ( u > (float)( width - 1 ) ? (float)( width - 1 ) : u );
	v = v < 0.0f ? 0.0f : ( v > (float)( height - 1 ) ? (float)( height - 1 ) : v );
	int x = (int)u, y = (int)v;
	x = x > width - 2 ? width - 2 : x;
	y = y > height - 2 ? height - 2 : y;
	*cx = x;
	*cy = y;
	if ( fx != NULL )
	{
		*fx = u - (float)x;
		*fy = v - (float)y;
	}
}

// Whether the size pass works out a particle's size: an awake one, or an asleep one in the shell of the last substep,
// within reach of awake liquid, or every particle while spawns settle. The other asleep particles keep their sizes:
// the liquid round them has been still since they fell asleep, apart from awake liquid out of their reach.
static inline bool Evaluated( const b2fFluid* f, int i, bool settle )
{
	return settle || i < f->activeCount || f->inShell[i] != 0;
}

// For each kept column or row, the ranks a box of each level reaches from it, low then high: the depth levels, then the
// flow box, then the box of the cells round it, so that the cells loop reads a box's bounds instead of working them out
static void LineBounds( const int* rank, const int* lineOf, int lines, int extent, const int* sizes, int levels, int flowSize, int* bounds )
{
	int lineLevels = levels + 2;
	for ( int k0 = 0; k0 < lines; ++k0 )
	{
		int x = lineOf[k0];
		int* b = bounds + 2 * lineLevels * k0;
		for ( int l = 0; l < lineLevels; ++l )
		{
			int k = l < levels ? sizes[l] : ( l == levels ? flowSize : 1 );
			b[2 * l] = rank[x > k ? x - k : 0];
			b[2 * l + 1] = rank[x + k + 1 < extent ? x + k + 1 : extent];
		}
	}
}

// What the workers read to work out the depths of the cells the sized particles read, and to blend them for the
// particles (BoxMeasure)
typedef struct b2fBoxPass
{
	b2fFluid* f;
	float *depth, *flow;
	const int *rankX, *rankY, *list, *boundsX, *boundsY;
	const b2fBox* near;
	b2fCoord originX, originY;
	float cell;
	double fullMass, full;
	b2fLiquidSet measured;
	int width, height, columns, stride, levels, flowSize, first, part;
	int sizes[B2F_BOX_LEVELS];
	bool multi, wantFlow, settle;
} b2fBoxPass;

// The tables' clearing and summing, by whole rows and then by columns
typedef struct b2fTablePass
{
	double* tables[4];
	int count, stride, rows;
} b2fTablePass;

static void ClearTablesTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fTablePass* pass = context;
	for ( int t = 0; t < pass->count; ++t )
	{
		memset( pass->tables[t] + (size_t)start * (size_t)pass->stride, 0, (size_t)( end - start ) * (size_t)pass->stride * sizeof( double ) );
	}
}

// Each row's sums from its left end. Row 0 of a table, and column 0, stay zero.
static void SumRowsTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fTablePass* pass = context;
	for ( int t = 0; t < pass->count; ++t )
	{
		for ( int y = start + 1; y <= end; ++y )
		{
			double* line = pass->tables[t] + (size_t)y * (size_t)pass->stride;
			double sum = 0.0;
			for ( int x = 1; x < pass->stride; ++x )
			{
				sum += line[x];
				line[x] = sum;
			}
		}
	}
}

// Each of columns start to end's row sums, added from the first row up, a row at a time. The additions are those of a
// loop over the whole table, in the same order.
static void SumColumnsTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fTablePass* pass = context;
	for ( int t = 0; t < pass->count; ++t )
	{
		for ( int y = 2; y <= pass->rows; ++y )
		{
			double* line = pass->tables[t] + (size_t)y * (size_t)pass->stride;
			const double* below = line - pass->stride;
			for ( int x = start; x < end; ++x )
			{
				line[x] += below[x];
			}
		}
	}
}

// Nodes of the tables one worker takes at a time at least, so that small tables stay on one
#define B2F_TABLE_RANGE 16384

// Depth, and flow, for the cells of kept rows start to end that a sized particle reads
static void BoxRowTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fBoxPass* pass = context;
	b2fFluid* f = pass->f;
	const int *boundsX = pass->boundsX, *boundsY = pass->boundsY;
	int columns = pass->columns, stride = pass->stride, levels = pass->levels, lineLevels = levels + 2;
	const int* sizes = pass->sizes;
	float cell = pass->cell;
	double fullMass = pass->fullMass, full = pass->full;
	bool multi = pass->multi;
	for ( int r = start; r < end; ++r )
	{
		for ( int k0 = 0; k0 < columns; ++k0 )
		{
			int c = r * columns + k0;
			// Few cells are read where liquid is spread over a wide area, so the others are passed eight at a time
			if ( f->boxNeeded[c] == 0 )
			{
				uint64_t eight;
				while ( k0 + 8 < columns && ( memcpy( &eight, f->boxNeeded + r * columns + k0 + 1, 8 ), eight == 0 ) )
				{
					k0 += 8;
				}
				continue;
			}
			f->boxDepth[c] = 0.0f;
			f->boxFlow[c] = 0.0f;

			// Particles read the four nearest cells, so nothing further from liquid than that is ever asked
			const int* bx = boundsX + 2 * lineLevels * k0;
			const int* by = boundsY + 2 * lineLevels * r;
			int round = 2 * ( levels + 1 );
			if ( BoxSum( f->boxMass, stride, bx[round], by[round], bx[round + 1], by[round + 1] ) <= 0.0 )
			{
				continue;
			}

			// Depth is where the fill crosses full, found between the first full box and the one before it, so it
			// moves smoothly instead of stepping from one box size to the next. Below the smallest box it runs to
			// zero at half full, which is a box sitting on the surface.
			float best = 0.0f, lastHalf = 0.0f;
			double lastFill = 0.0;
			bool found = false;
			for ( int l = 0; l < levels; ++l )
			{
				int k = sizes[l];
				float half = ( (float)k + 0.5f ) * cell;
				int x0 = bx[2 * l], y0 = by[2 * l], x1 = bx[2 * l + 1], y1 = by[2 * l + 1];
				double area = (double)( ( 2 * k + 1 ) * ( 2 * k + 1 ) );
				double fill = BoxSum( f->boxMass, stride, x0, y0, x1, y1 ) / ( area * fullMass );

				// Boxes do not reach across an interface, since coarse particles along one hold its shape: cohesion
				// moves particles in proportion to their size, gravity does not
				if ( multi )
				{
					fill -= BoxSum( f->boxMixed, stride, x0, y0, x1, y1 ) * B2F_INTERFACE_FILL / (double)( 2 * k + 1 );
				}
				if ( fill >= full )
				{
					best = l == 0 ? half : half + ( lastHalf - half ) * (float)( ( fill - full ) / ( fill - lastFill ) );
					found = true;
					break;
				}
				lastHalf = half;
				lastFill = fill;
			}
			if ( found == false && levels > 0 )
			{
				double room = full - B2F_SURFACE_FILL;
				double t = ( lastFill - B2F_SURFACE_FILL ) / ( room > 0.01 ? room : 0.01 );
				t = t < 0.0 ? 0.0 : ( t > 1.0 ? 1.0 : t );
				best = lastHalf * (float)t;
			}
			f->boxDepth[c] = best;

			if ( pass->wantFlow )
			{
				int x0 = bx[2 * levels], y0 = by[2 * levels], x1 = bx[2 * levels + 1], y1 = by[2 * levels + 1];
				double mass = BoxSum( f->boxMass, stride, x0, y0, x1, y1 );
				if ( mass > 0.0 )
				{
					double px = BoxSum( f->boxPx, stride, x0, y0, x1, y1 ), py = BoxSum( f->boxPy, stride, x0, y0, x1, y1 );
					f->boxFlow[c] = (float)( sqrt( px * px + py * py ) / mass );
				}
			}
		}
	}
}

// Depths blended between cells for particles first + start to first + end of the run, so a target does not step as a
// particle crosses one. The four cells a particle reads are kept, and next to each other in the kept tables.
static void BlendTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fBoxPass* pass = context;
	b2fFluid* f = pass->f;
	int columns = pass->columns;
	for ( int k = pass->first + start; k < pass->first + end; ++k )
	{
		int i = pass->list != NULL ? pass->list[k] : k;
		if ( ( pass->measured >> f->liquid[i] & 1u ) == 0 || Takes( f, i, pass->part, pass->near ) == false ||
			 Evaluated( f, i, pass->settle ) == false )
		{
			continue;
		}
		int cx, cy;
		float fx, fy;
		ReadCell( f->pos[i], pass->originX, pass->originY, pass->cell, pass->width, pass->height, &cx, &cy, &fx, &fy );
		int c = pass->rankY[cy] * columns + pass->rankX[cx];
		float a = ( 1.0f - fx ) * ( 1.0f - fy ), b = fx * ( 1.0f - fy ), e = ( 1.0f - fx ) * fy, d = fx * fy;
		pass->depth[i] = a * f->boxDepth[c] + b * f->boxDepth[c + 1] + e * f->boxDepth[c + columns] + d * f->boxDepth[c + columns + 1];
		pass->flow[i] = a * f->boxFlow[c] + b * f->boxFlow[c + 1] + e * f->boxFlow[c + columns] + d * f->boxFlow[c + columns + 1];
	}
}

// Boxes count the particles of the liquids in counted, a bit per liquid, and give depths to those in measured, of the
// particles in part. Returns false, measuring nothing, when part has none of measured that the pass sizes: with liquids
// that pass through each other, part may hold only liquid that is neither counted nor measured, and boxes over it would
// have no cells. Only the particles the pass sizes (Evaluated) need depths: the boxes cover them and the reach of the
// largest box round them, and the depth of a cell is worked out only where one of them reads it. While a spawn's sizes
// settle, before it moves, its particles stand on the spawn lattice and count as liquid at rest, so it takes the sizes
// it keeps once it has loosened or tightened to rest: counted by area, water would read over-full there and honey short.
static bool BoxMeasure( b2fFluid* f, b2SubStepContext* context, float* depth, float* flow, float reach, bool wantFlow,
						b2fLiquidSet counted, b2fLiquidSet measured, int part, const b2fBox* near, const int* list,
						int first, int last, bool settle )
{
	b2fCoord minX = 0.0f, maxX = 0.0f, minY = 0.0f, maxY = 0.0f;
	b2fBox sized = { 0.0f, 0.0f, 0.0f, 0.0f };
	float largest = 0.0f;
	bool any = false, anySized = false, all = true;
	FOR_RUN( list, first, last, i )
	{
		if ( Takes( f, i, part, near ) == false )
		{
			continue;
		}
		b2Pos p = f->pos[i];
		if ( any == false )
		{
			minX = maxX = p.x;
			minY = maxY = p.y;
			any = true;
		}
		minX = minX < p.x ? minX : p.x;
		maxX = maxX > p.x ? maxX : p.x;
		minY = minY < p.y ? minY : p.y;
		maxY = maxY > p.y ? maxY : p.y;
		largest = largest > f->size[i] ? largest : f->size[i];
		if ( Evaluated( f, i, settle ) == false )
		{
			all = false;
			continue;
		}
		if ( ( measured >> f->liquid[i] & 1u ) == 0 )
		{
			continue;
		}
		if ( anySized == false )
		{
			sized = ( b2fBox ){ p.x, p.y, p.x, p.y };
			anySized = true;
		}
		sized.minX = sized.minX < p.x ? sized.minX : p.x;
		sized.maxX = sized.maxX > p.x ? sized.maxX : p.x;
		sized.minY = sized.minY < p.y ? sized.minY : p.y;
		sized.maxY = sized.maxY > p.y ? sized.maxY : p.y;
	}
	if ( anySized == false )
	{
		return false;
	}

	float spacing = f->spacing, cell = B2F_BOX_CELL * spacing;
	float extentX = (float)( maxX - minX ), extentY = (float)( maxY - minY );
	float extent = extentX > extentY ? extentX : extentY;
	while ( extent / cell > 2048.0f )
	{
		cell *= 2.0f;
	}

	// With some particles not sized, the boxes cover those that are and all a box or the four cells they read can reach
	// from them, within the bounds of all
	if ( all == false )
	{
		float grow = reach + B2F_FLOW_BOX * b2fLatticeSize( largest );
		cell = B2F_BOX_CELL * spacing;
		while ( true )
		{
			float margin = grow + 3.0f * cell;
			b2fCoord x0 = sized.minX - margin, y0 = sized.minY - margin, x1 = sized.maxX + margin, y1 = sized.maxY + margin;
			x0 = x0 > minX ? x0 : minX;
			y0 = y0 > minY ? y0 : minY;
			x1 = x1 < maxX ? x1 : maxX;
			y1 = y1 < maxY ? y1 : maxY;
			extentX = (float)( x1 - x0 );
			extentY = (float)( y1 - y0 );
			extent = extentX > extentY ? extentX : extentY;
			if ( extent / cell <= 2048.0f )
			{
				minX = x0;
				minY = y0;
				maxX = x1;
				maxY = y1;
				break;
			}
			cell *= 2.0f;
		}
	}

	// At least two cells each way, since each particle reads the four cells around it: liquid in one row, such as an
	// emitter's first row in a fluid with nothing else, would otherwise read before the tables
	int width = (int)( extentX / cell ) + 1, height = (int)( extentY / cell ) + 1;
	width = width > 2 ? width : 2;
	height = height > 2 ? height : 2;
	b2fCoord originX = minX, originY = minY;

	// The tables keep only the columns and rows of cells that hold liquid or that a sized particle reads. A box's sum
	// changes only across those, so over the rest the tables would hold copies of their neighbours: in liquid spread
	// thin, such as drops sprayed far apart, nearly all of them. A column's rank is how many kept columns come before
	// it, so a box from column x0 up to x1 sums ranks x0 to x1 in the kept tables, and the same for rows.
	b2fArray_ResizeGrow( f->boxRank, width + height + 2 );
	int* rankX = f->boxRank.data;
	int* rankY = rankX + width + 1;
	memset( rankX, 0, (size_t)( width + height + 2 ) * sizeof( int ) );
	FOR_RUN( list, first, last, i )
	{
		if ( Takes( f, i, part, near ) == false )
		{
			continue;
		}
		b2Pos p = f->pos[i];
		bool counts = ( counted >> f->liquid[i] & 1u ) != 0 && ( all || ( minX <= p.x && p.x <= maxX && minY <= p.y && p.y <= maxY ) );
		if ( counts )
		{
			rankX[(int)( (float)( p.x - originX ) / cell )] = 1;
			rankY[(int)( (float)( p.y - originY ) / cell )] = 1;
		}
		if ( ( measured >> f->liquid[i] & 1u ) != 0 && Evaluated( f, i, settle ) )
		{
			int cx, cy;
			ReadCell( p, originX, originY, cell, width, height, &cx, &cy, NULL, NULL );
			rankX[cx] = rankX[cx + 1] = 1;
			rankY[cy] = rankY[cy + 1] = 1;
		}
	}
	int columns = 0, rows = 0;
	for ( int x = 0; x < width; ++x )
	{
		int kept = rankX[x];
		rankX[x] = columns;
		columns += kept;
	}
	rankX[width] = columns;
	for ( int y = 0; y < height; ++y )
	{
		int kept = rankY[y];
		rankY[y] = rows;
		rows += kept;
	}
	rankY[height] = rows;
	b2fArray_ResizeGrow( f->boxLines, columns + rows );
	int* columnOf = f->boxLines.data;
	int* rowOf = columnOf + columns;
	for ( int x = 0; x < width; ++x )
	{
		if ( rankX[x + 1] > rankX[x] )
		{
			columnOf[rankX[x]] = x;
		}
	}
	for ( int y = 0; y < height; ++y )
	{
		if ( rankY[y + 1] > rankY[y] )
		{
			rowOf[rankY[y]] = y;
		}
	}

	int stride = columns + 1, nodes = stride * ( rows + 1 );
	if ( nodes > f->boxCapacity )
	{
		int old = f->boxCapacity, capacity = 2 * nodes;
		f->boxMass = b2fGrowArray( f->boxMass, old, capacity, sizeof( double ) );
		f->boxPx = b2fGrowArray( f->boxPx, old, capacity, sizeof( double ) );
		f->boxPy = b2fGrowArray( f->boxPy, old, capacity, sizeof( double ) );
		f->boxMixed = b2fGrowArray( f->boxMixed, old, capacity, sizeof( double ) );
		f->boxLiquid = b2fGrowArray( f->boxLiquid, old, capacity, 1 );
		f->boxDepth = b2fGrowArray( f->boxDepth, old, capacity, sizeof( float ) );
		f->boxFlow = b2fGrowArray( f->boxFlow, old, capacity, sizeof( float ) );
		f->boxNeeded = b2fGrowArray( f->boxNeeded, old, capacity, 1 );
		f->boxCapacity = capacity;
	}

	// The momentum tables only where some liquid is sized by its speed, and the mixed one with several liquids
	bool multi = f->liquidCount > 1;
	b2fTablePass tables = { .tables = { f->boxMass }, .count = 1, .stride = stride, .rows = rows };
	if ( wantFlow )
	{
		tables.tables[tables.count++] = f->boxPx;
		tables.tables[tables.count++] = f->boxPy;
	}
	if ( multi )
	{
		tables.tables[tables.count++] = f->boxMixed;
	}
	int rowRange = b2MaxInt( 1, B2F_TABLE_RANGE / stride ), columnRange = b2MaxInt( 8, B2F_TABLE_RANGE / rows );
	b2SubStep_ParallelFor( context, ClearTablesTask, rows + 1, rowRange, &tables );

	// Mass here is the area a particle fills at rest, whatever its liquid's density, over how full that liquid packs
	// when still, so each liquid fills a box to 1 at rest
	// A spawn waiting for its sizes is still its lattice, which packs as tightly as its liquid's spawnSpacing lays it
	float fineSize = f->def.particleSpacing, inverse[B2F_MAX_LIQUIDS], spawnInverse[B2F_MAX_LIQUIDS];
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		const b2LiquidDef* def = &f->liquids[l].def;
		inverse[l] = 1.0f / ( fineSize * fineSize * RestPacking( &def->tuning, def->cohesion ) );
		// spawnSpacing is in the solver's lattice spacings and particleSpacing is B2F_REST_PITCH of them, so the spawn
		// lattice packs one at particleSpacing this squared
		float pitch = B2F_REST_PITCH / def->tuning.spawnSpacing;
		spawnInverse[l] = 1.0f / ( fineSize * fineSize * pitch * pitch );
	}
	FOR_RUN( list, first, last, i )
	{
		if ( ( counted >> f->liquid[i] & 1u ) == 0 || Takes( f, i, part, near ) == false )
		{
			continue;
		}
		b2Pos p = f->pos[i];
		if ( all == false && ( p.x < minX || p.x > maxX || p.y < minY || p.y > maxY ) )
		{
			continue;
		}
		int cx = (int)( (float)( p.x - originX ) / cell ), cy = (int)( (float)( p.y - originY ) / cell );
		int c = ( rankY[cy] + 1 ) * stride + rankX[cx] + 1;
		int l = f->liquid[i];
		bool spawned = settle && b2fWaitsForSize( f, i );
		double m = f->fineArea * f->size[i] * f->size[i] * ( spawned ? spawnInverse[l] : inverse[l] );
		f->boxMass[c] += m;
		if ( wantFlow )
		{
			f->boxPx[c] += m * f->vx[i];
			f->boxPy[c] += m * f->vy[i];
		}
	}

	// With several liquids, a cell holding more than one is on an interface. Interfaces count as surface, so particles
	// stay fine along them as they do at air.
	if ( multi )
	{
		memset( f->boxLiquid, 0xFF, (size_t)nodes );
		FOR_RUN( list, first, last, i )
		{
			if ( ( counted >> f->liquid[i] & 1u ) == 0 || Takes( f, i, part, near ) == false )
			{
				continue;
			}
			b2Pos p = f->pos[i];
			if ( all == false && ( p.x < minX || p.x > maxX || p.y < minY || p.y > maxY ) )
			{
				continue;
			}
			int cx = (int)( (float)( p.x - originX ) / cell ), cy = (int)( (float)( p.y - originY ) / cell );
			int c = ( rankY[cy] + 1 ) * stride + rankX[cx] + 1;
			unsigned char seen = f->boxLiquid[c];
			f->boxLiquid[c] = seen == 0xFF || seen == f->liquid[i] ? f->liquid[i] : 0xFE;
		}
		for ( int c = 0; c < nodes; ++c )
		{
			f->boxMixed[c] = f->boxLiquid[c] == 0xFE ? 1.0 : 0.0;
		}
	}

	b2SubStep_ParallelFor( context, SumRowsTask, rows, rowRange, &tables );
	b2SubStep_ParallelFor( context, SumColumnsTask, stride, columnRange, &tables );

	// Half widths in cells, large to small
	int sizes[B2F_BOX_LEVELS], levels = 0;
	for ( float k = reach / cell; k >= 1.0f && levels < B2F_BOX_LEVELS; k /= B2F_BOX_STEP )
	{
		sizes[levels++] = (int)k;
	}
	int flowSize = (int)( B2F_FLOW_BOX * b2fLatticeSize( largest ) / cell + 0.5f );
	flowSize = flowSize < 1 ? 1 : flowSize;
	int lineLevels = levels + 2;
	b2fArray_ResizeGrow( f->boxBounds, 2 * lineLevels * ( columns + rows ) );
	int* boundsX = f->boxBounds.data;
	int* boundsY = boundsX + 2 * lineLevels * columns;
	LineBounds( rankX, columnOf, columns, width, sizes, levels, flowSize, boundsX );
	LineBounds( rankY, rowOf, rows, height, sizes, levels, flowSize, boundsY );

	// The cells the sized particles read, below, by kept column and row
	memset( f->boxNeeded, 0, (size_t)( columns * rows ) );
	FOR_RUN( list, first, last, i )
	{
		if ( ( measured >> f->liquid[i] & 1u ) == 0 || Takes( f, i, part, near ) == false || Evaluated( f, i, settle ) == false )
		{
			continue;
		}
		int cx, cy;
		ReadCell( f->pos[i], originX, originY, cell, width, height, &cx, &cy, NULL, NULL );
		int c = rankY[cy] * columns + rankX[cx];
		f->boxNeeded[c] = f->boxNeeded[c + 1] = f->boxNeeded[c + columns] = f->boxNeeded[c + columns + 1] = 1;
	}

	// A cell's mass when full: a lattice at particleSpacing, which mass over packing makes liquid at rest
	b2fBoxPass pass = {
		.f = f,
		.depth = depth,
		.flow = flow,
		.rankX = rankX,
		.rankY = rankY,
		.boundsX = boundsX,
		.boundsY = boundsY,
		.list = list,
		.near = near,
		.originX = originX,
		.originY = originY,
		.cell = cell,
		.fullMass = f->fineArea / ( 0.8660254 * fineSize * fineSize ) * cell * cell,
		.full = f->def.adaptiveFullBox,
		.measured = measured,
		.width = width,
		.height = height,
		.columns = columns,
		.stride = stride,
		.levels = levels,
		.flowSize = flowSize,
		.first = first,
		.part = part,
		.multi = multi,
		.wantFlow = wantFlow,
		.settle = settle,
	};
	memcpy( pass.sizes, sizes, sizeof( sizes ) );
	b2SubStep_ParallelFor( context, BoxRowTask, rows, 4, &pass );
	b2SubStep_ParallelFor( context, BlendTask, last - first, 512, &pass );
	return true;
}

// Liquid in parts further apart along x or y than any box reaches is measured a part at a time, each in boxes over its
// own bounds. No box over one part holds liquid of another, so depths come out as in boxes over all of it, apart from
// where the cells fall, without the cells between, which liquid spread far apart would otherwise make coarse for every
// particle. Parts are found in box cells, with gaps three cells wider than the widest box: the largest level of the depth
// boxes, or the flow box of the largest particle. Only looked for when boxes over all the liquid would be many next to
// the particles, more than 16 a particle as in the grid: looking every time added half to the measuring of Far Tanks
// with its tanks 1 m apart, where there is one part.
static int FindParts( b2fFluid* f, float reach )
{
	int n = f->count;
	if ( n == 0 )
	{
		return 1;
	}
	// The bounds the last sort found, of the awake particles and of the asleep ones, unless particles came or went since.
	// They are only for the test, so a step's movement since does not matter.
	float cell = B2F_BOX_CELL * f->spacing, largest = 0.0f;
	b2fBox box;
	if ( f->gridStale == false && f->activeCount + f->settledCount == n )
	{
		const b2fBox* a = &f->grid.all;
		const b2fBox* s = &f->sleepGrid.all;
		box = f->activeCount > 0 ? *a : *s;
		if ( f->activeCount > 0 && f->settledCount > 0 )
		{
			box = ( b2fBox ){ a->minX < s->minX ? a->minX : s->minX, a->minY < s->minY ? a->minY : s->minY,
							  a->maxX > s->maxX ? a->maxX : s->maxX, a->maxY > s->maxY ? a->maxY : s->maxY };
		}
	}
	else
	{
		box = ( b2fBox ){ f->pos[0].x, f->pos[0].y, f->pos[0].x, f->pos[0].y };
		for ( int i = 0; i < n; ++i )
		{
			b2Pos p = f->pos[i];
			box.minX = box.minX < p.x ? box.minX : p.x;
			box.maxX = box.maxX > p.x ? box.maxX : p.x;
			box.minY = box.minY < p.y ? box.minY : p.y;
			box.maxY = box.maxY > p.y ? box.maxY : p.y;
		}
	}
	double boxes = ( (double)( box.maxX - box.minX ) / cell + 2.0 ) * ( (double)( box.maxY - box.minY ) / cell + 2.0 );
	if ( boxes <= 16.0 * (double)n )
	{
		return 1;
	}
	for ( int i = 0; i < n; ++i )
	{
		largest = largest > f->size[i] ? largest : f->size[i];
	}
	float k = reach / cell, flow = B2F_FLOW_BOX * b2fLatticeSize( largest ) / cell + 0.5f;
	k = k > flow ? k : flow;
	return b2fFindParts( f, cell, (int)( k < 1.0e6f ? k : 1.0e6f ) + 3 );
}

// Depth for the particles of the liquids in measured, counting those in counted. Where the grid covers only the bulk of
// the liquid, liquid far from it would make the cells coarse for every particle, so the bulk, and particles within the
// grid's border of it, are measured apart from the rest, each in cells over their own bounds. Particles away from the
// bulk count only each other, so a stray drop reads as a drop, and a pool far away as a pool, with cells as coarse as
// the spread of everything outside the bulk takes. Otherwise liquid in parts far apart is measured a part at a time
// (FindParts).
static void MeasureDepth( b2fFluid* f, b2SubStepContext* context, float reach, bool wantFlow, b2fLiquidSet counted,
						  b2fLiquidSet measured, bool settle )
{
	if ( f->activeCount == 0 || f->grid.bulkOnly == false )
	{
		int parts = FindParts( f, reach );
		if ( parts == 1 )
		{
			BoxMeasure( f, context, f->adaptDepth, f->adaptFlow, reach, wantFlow, counted, measured, b2f_allParticles, NULL,
						NULL, 0, f->count, settle );
			return;
		}
		for ( int p = 0; p < parts; ++p )
		{
			if ( f->partStart.data[p] < f->partStart.data[p + 1] )
			{
				BoxMeasure( f, context, f->adaptDepth, f->adaptFlow, reach, wantFlow, counted, measured, b2f_allParticles,
							NULL, f->partList.data, f->partStart.data[p], f->partStart.data[p + 1], settle );
			}
		}
		return;
	}

	float margin = (float)f->grid.border * f->grid.cell;
	b2fBox near = { f->grid.bulk.minX - margin, f->grid.bulk.minY - margin, f->grid.bulk.maxX + margin, f->grid.bulk.maxY + margin };
	BoxMeasure( f, context, f->adaptDepth, f->adaptFlow, reach, wantFlow, counted, measured, b2f_nearBulk, &near, NULL, 0,
				f->count, settle );
	BoxMeasure( f, context, f->adaptDepth, f->adaptFlow, reach, wantFlow, counted, measured, b2f_awayFromBulk, &near,
				NULL, 0, f->count, settle );
}

// What the size pass reads per liquid
typedef struct b2fLiquidSizes
{
	float baseMass, ratio, reach, fastSpeed, tolerance, limit, rate, partnerReach;
} b2fLiquidSizes;

// The shapes of the bodies that grade, binned into squares over the particles the size pass sizes, so that a particle
// tests only the shapes that can come within its distance of it (ChangeSizes). A shape is listed in every square where
// its bounds, grown by the largest distance of the square's particles, reach the square. About four squares a shape
// that grades, and no more than one for every 16 particles, so the listing never costs more than the particles' tests
// it saves. The lists are the fluid's, kept from step to step.
typedef struct b2fGradeBins
{
	b2fCoord x, y;	 // lower corner
	float inverse;	 // one over a square's side
	int width, height;
	int count;		 // squares, 0 when no shape grades
	int* graders;	 // the shapes that grade
	b2fFloat* squareNear;
	int* start;		 // where each square's list starts in shapes, count + 1 of them
	int* shapes;
} b2fGradeBins;

static inline int GradeColumn( const b2fGradeBins* bins, b2fCoord x )
{
	float u = (float)( x - bins->x ) * bins->inverse;
	return u < 0.0f ? 0 : ( u >= (float)( bins->width - 1 ) ? bins->width - 1 : (int)u );
}

static inline int GradeRow( const b2fGradeBins* bins, b2fCoord y )
{
	float v = (float)( y - bins->y ) * bins->inverse;
	return v < 0.0f ? 0 : ( v >= (float)( bins->height - 1 ) ? bins->height - 1 : (int)v );
}

static inline int SquareOfGrader( const b2fGradeBins* bins, b2Pos p )
{
	return GradeRow( bins, p.y ) * bins->width + GradeColumn( bins, p.x );
}

// Lists, or with list false counts into start, the squares each shape that grades reaches. Columns and rows come from
// the same rounding as the particles' squares, so every particle within a shape's grown bounds is in a square that lists
// it.
static int ListGraders( const b2fFluid* f, b2fGradeBins* bins, int graderCount, float largest, bool list )
{
	int total = 0;
	for ( int g = 0; g < graderCount; ++g )
	{
		const b2fShape* shape = f->shapes.data + bins->graders[g];
		int x0 = GradeColumn( bins, shape->minX - largest ), x1 = GradeColumn( bins, shape->maxX + largest );
		int y0 = GradeRow( bins, shape->minY - largest ), y1 = GradeRow( bins, shape->maxY + largest );
		for ( int y = y0; y <= y1; ++y )
		{
			for ( int x = x0; x <= x1; ++x )
			{
				int q = y * bins->width + x;
				float d = bins->squareNear[q];
				if ( d < 0.0f || x < GradeColumn( bins, shape->minX - d ) || x > GradeColumn( bins, shape->maxX + d ) ||
					 y < GradeRow( bins, shape->minY - d ) || y > GradeRow( bins, shape->maxY + d ) )
				{
					continue;
				}
				if ( list )
				{
					bins->shapes[bins->start[q]++] = bins->graders[g];
				}
				else
				{
					bins->start[q + 1] += 1;
				}
				total += 1;
			}
		}
	}
	return total;
}

// Bins the shapes of the bodies that grade over the particles with a distance in nearOf, within bounds
static void BinGraders( b2fFluid* f, const float* nearOf, const b2fBox* bounds, bool anySized, b2fGradeBins* bins )
{
	*bins = ( b2fGradeBins ){ 0 };
	b2fArray_ResizeGrow( f->graders, f->shapes.count );
	bins->graders = f->graders.data;
	int graderCount = 0;
	for ( int si = 0; si < f->shapes.count && anySized; ++si )
	{
		if ( f->bodies.data[f->shapes.data[si].bodyIndex].grades )
		{
			bins->graders[graderCount++] = si;
		}
	}
	if ( graderCount == 0 )
	{
		return;
	}

	int n = f->count, wanted = 4 * graderCount < n / 16 ? 4 * graderCount : n / 16;
	wanted = wanted > 1 ? wanted : 1;
	float w = (float)( bounds->maxX - bounds->minX ), h = (float)( bounds->maxY - bounds->minY );
	float side = sqrtf( w * h / (float)wanted ), least = ( w > h ? w : h ) / (float)wanted;
	side = side > least ? side : least;
	side = side > f->spacing ? side : f->spacing;
	bins->x = bounds->minX;
	bins->y = bounds->minY;
	bins->inverse = 1.0f / side;
	bins->width = (int)( w * bins->inverse ) + 1;
	bins->height = (int)( h * bins->inverse ) + 1;
	int squares = bins->width * bins->height;
	bins->count = squares;

	b2fArray_ResizeGrow( f->gradeNear, squares );
	bins->squareNear = f->gradeNear.data;
	for ( int q = 0; q < squares; ++q )
	{
		bins->squareNear[q] = -1.0f;
	}
	float largest = 0.0f;
	for ( int i = 0; i < n; ++i )
	{
		float near = nearOf[i];
		if ( near < 0.0f )
		{
			continue;
		}
		int q = SquareOfGrader( bins, f->pos[i] );
		bins->squareNear[q] = bins->squareNear[q] > near ? bins->squareNear[q] : near;
		largest = largest > near ? largest : near;
	}

	b2fArray_ResizeGrow( f->gradeStart, squares + 1 );
	bins->start = f->gradeStart.data;
	memset( bins->start, 0, (size_t)( squares + 1 ) * sizeof( int ) );
	int total = ListGraders( f, bins, graderCount, largest, false );
	for ( int q = 0; q < squares; ++q )
	{
		bins->start[q + 1] += bins->start[q];
	}
	b2fArray_ResizeGrow( f->gradeList, total );
	bins->shapes = f->gradeList.data;
	ListGraders( f, bins, graderCount, largest, true );
	for ( int q = squares; q > 0; --q )
	{
		bins->start[q] = bins->start[q - 1];
	}
	bins->start[0] = 0;
}

// What the workers read to work out the particles' targets and classes (SizeTargets)
typedef struct b2fTargetPass
{
	b2fFluid* f;
	const b2fLiquidSizes* sizes;
	const float* nearOf;
	const b2fGradeBins* bins;
	bool settle;
} b2fTargetPass;

// Targets and classes for particles start to end, of those with a distance: the size the depth asks for, finer near a
// body that grades, and finer still while fast
static void TargetTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fTargetPass* pass = context;
	b2fFluid* f = pass->f;
	const b2fGradeBins* bins = pass->bins;
	float fineSize = f->def.particleSpacing, fineArea = f->fineArea;
	for ( int i = start; i < end; ++i )
	{
		float near = pass->nearOf[i];
		if ( near < 0.0f )
		{
			continue;
		}
		const b2fLiquidSizes* liquid = pass->sizes + f->liquid[i];
		float fastSpeed = liquid->fastSpeed, limit = liquid->limit, tolerance = liquid->tolerance;
		float target = f->adaptTarget[i];
		float slope = ( liquid->ratio - 1.0f ) / liquid->reach;
		b2Pos p = f->pos[i];
		bool filtered = f->shapesFiltered;
		int square = bins->count > 0 ? SquareOfGrader( bins, p ) : 0;
		for ( int k = bins->count > 0 ? bins->start[square] : 0, last = bins->count > 0 ? bins->start[square + 1] : 0; k < last; ++k )
		{
			const b2fShape* shape = f->shapes.data + bins->shapes[k];
			const b2fBody* body = f->bodies.data + shape->bodyIndex;
			// A body the liquid passes through is not there for it
			if ( ( filtered && ( shape->liquids >> f->liquid[i] & 1u ) == 0 ) || p.x < shape->minX - near || p.x > shape->maxX + near || p.y < shape->minY - near || p.y > shape->maxY + near )
			{
				continue;
			}

			float distance;
			b2Vec2 normal;
			if ( b2fShapeDistance( shape, b2InvRotateVector( body->motion.rotation, b2SubPos( p, body->origin ) ), &distance, &normal ) && distance < near )
			{
				near = distance > 0.0f ? distance : 0.0f;
				float size = 1.0f + slope * near;
				target = fineArea * size * size;
			}
		}

		// Remembering recent speed means a particle near the threshold does not split and merge over and over
		if ( fastSpeed > 0.0f )
		{
			float k = 2.0f * f->speedMemory[i] / fastSpeed - 1.0f;
			k = k < 0.0f ? 0.0f : ( k > 1.0f ? 1.0f : k );
			target += ( fineArea - target ) * k;
		}

		float s = f->size[i] / fineSize;
		float mass = fineArea * s * s;
		float relative = mass / target;
		f->adaptMass[i] = mass;
		f->adaptTarget[i] = target;
		f->adaptUsed[i] = 0;
		// Settling, nothing moves, so a small particle would never be given mass and the liquid would stay finer than
		// its depth asks, with half as many particles again as when it is graded as it spawns. So it merges away too,
		// into neighbours that are small as well.
		bool small = relative <= 1.0f - tolerance;
		f->adaptClass[i] = relative < 1.0f / limit || ( pass->settle && small ) ? b2f_tooSmall : small ? b2f_small : relative < 1.0f + tolerance ? b2f_good : relative <= limit ? b2f_large : b2f_tooLarge;
	}
}

// What the size pass reads per liquid, the reach of the deepest box, and whether the flow is read
static void LiquidSizes( const b2fFluid* f, b2fLiquidSizes* sizes, float* deepestOut, bool* wantFlowOut )
{
	float fineArea = f->fineArea;
	float deepest = 0.0f;
	bool wantFlow = false;
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		const b2LiquidDef* def = &f->liquids[l].def;
		float ratio = def->tuning.adaptiveRatio > 1.0f ? def->tuning.adaptiveRatio : 1.0f;
		// Depth is measured by boxes, the same way in every direction, so neither gravity's direction nor its strength
		// matters
		float reach = f->def.adaptiveDepth;
		sizes[l] = ( b2fLiquidSizes ){
			.baseMass = fineArea * ratio * ratio,
			.ratio = ratio,
			.reach = reach,
			// At uniform sizes every target is the finest, so the flow is not read: with no liquid adaptive the boxes
			// that measure it are skipped, and adaptFlow is another particle's from an earlier step
			.fastSpeed = ratio > 1.0f ? def->tuning.adaptiveSpeed : 0.0f,
			.tolerance = def->tuning.adaptiveTolerance,
			.limit = def->tuning.adaptiveLimit,
			.rate = def->tuning.adaptiveRate,
			.partnerReach = def->tuning.spawnSpacing * B2F_PARTNER_MARGIN,
		};
		if ( ratio > 1.0f )
		{
			deepest = deepest > reach ? deepest : reach;
			wantFlow = wantFlow || def->tuning.adaptiveSpeed > 0.0f;
		}
	}

	if ( deepestOut != NULL )
	{
		*deepestOut = deepest;
		*wantFlowOut = wantFlow;
	}
}

// 0.5 to the power x for x >= 0, from float arithmetic alone so that every platform gets the same bits, which powf
// does not promise: the C libraries round it differently. 2^-x = 2^-n e^-y with y = (x - n) ln 2 in [0, ln 2), where
// a degree 8 Taylor series is off by under 1e-7.
static float HalfPower( float x )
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

// Where child c of a ring of the given count goes round its parent, from the parent's id: the ring turns by the golden
// angle from one id to the next, worked out in fixed point so that the angle stays within a turn however large ids
// grow. Cosine and sine come from b2ComputeCosSin rather than the C library's, so a split places its children the
// same on every platform.
static b2CosSin RingDirection( int id, int c, int count )
{
	float turn = (float)( (uint32_t)id * 2654435769u >> 8 ) * ( 1.0f / 16777216.0f ) + (float)c / (float)count;
	return b2ComputeCosSin( 2.0f * B2_PI * turn );
}

// What the workers read to note what the boxes measured
typedef struct b2fRememberPass
{
	b2fFluid* f;
	const b2fLiquidSizes* sizes;
	float decay;
	bool settle;
} b2fRememberPass;

// A particle that was not measured gets a depth below zero, and keeps its size at the next change. The flow goes into
// the memory of speed at once, so only depths wait for the change. Settling, a particle that keeps its size keeps its
// memory too.
static void RememberTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	const b2fRememberPass* pass = context;
	b2fFluid* f = pass->f;
	for ( int i = start; i < end; ++i )
	{
		bool sized = pass->settle ? b2fWaitsForSize( f, i ) : Evaluated( f, i, false );
		if ( f->adaptiveLiquids == false )
		{
			f->adaptDepth[i] = 0.0f;
		}
		if ( sized == false )
		{
			if ( pass->settle )
			{
				continue;
			}
			f->adaptDepth[i] = -1.0f;
		}
		if ( pass->sizes[f->liquid[i]].fastSpeed > 0.0f )
		{
			// Asleep out of reach of awake liquid, the flow round it is none, so its memory of speed fades
			float memory = f->speedMemory[i] * pass->decay;
			f->speedMemory[i] = sized && f->adaptFlow[i] > memory ? f->adaptFlow[i] : memory;
		}
	}
}

// The first half of the size pass: how deep each particle is, and its memory of the flow, faded by the seconds since the
// last time. Reads the particles and the grid as the step's last substep leaves them, and changes nothing the step's
// reports read, so the last substep runs it on the workers (b2fSizeTargets). With no context, on this thread. Each
// particle's part is worked out on its own, so it does not depend on the worker count.
static void MeasureSizes( b2fFluid* f, b2SubStepContext* context, float elapsed, bool settle )
{
	b2fLiquidSizes sizes[B2F_MAX_LIQUIDS];
	float deepest;
	bool wantFlow;
	LiquidSizes( f, sizes, &deepest, &wantFlow );

	// Depth goes by the liquid a particle's liquid pushes on: liquid it passes through neither holds it up nor makes an
	// interface with it, so with liquids that pass through each other the boxes are measured once for each set of
	// liquids that push on the same liquids, counting those alone. With no liquid adaptive any more, only leftover
	// sizes, every particle aims at the finest size whatever its depth, so none is measured.
	uint64_t ticks = b2GetTicks();
	if ( f->adaptiveLiquids && f->liquidsFiltered == false )
	{
		MeasureDepth( f, context, deepest, wantFlow, B2F_ALL_LIQUIDS, B2F_ALL_LIQUIDS, settle );
	}
	else if ( f->adaptiveLiquids )
	{
		b2fLiquidSet done = 0;
		for ( int l = 0; l < f->liquidCount; ++l )
		{
			if ( f->liquids[l].alive == false || ( done >> l & 1u ) != 0 )
			{
				continue;
			}
			b2fLiquidSet measured = 0;
			for ( int k = l; k < f->liquidCount; ++k )
			{
				measured |= f->liquids[k].alive && f->liquidSees[k] == f->liquidSees[l] ? b2fLiquidBit( k ) : 0u;
			}
			MeasureDepth( f, context, deepest, wantFlow, f->liquidSees[l], measured, settle );
			done |= measured;
		}
	}
	b2fRememberPass pass = { f, sizes, HalfPower( elapsed / B2F_SPEED_MEMORY ), settle };
	b2SubStep_ParallelFor( context, RememberTask, f->count, 1024, &pass );
	f->measureTime = b2GetMilliseconds( ticks );
}

// Marks the bodies that grade the liquid round them, in every step the size pass has a part in, whichever part
static void MarkGraders( b2fFluid* f, bool settle )
{
	// A body that moves, by forces or kinematic, grades the liquid once liquid has come within reach of it, a
	// contact's, in some substep of a step, and from then on for as long as it is gathered in every step the size pass
	// runs, asleep or awake, in the liquid or out of it. Shapes are gathered well past the liquid, and a crate made
	// dynamic in the air over a settled pool, within the near distance of the deep particles under it, re-graded the
	// whole pool in the next step and threw it about. Stopping the grade when the liquid left the body's reach threw it
	// about as badly when a crate was lifted out, so once begun the grade fades with distance as it always did. A
	// kinematic body grades as well, so that one held in the liquid and then made dynamic is graded already, rather than
	// re-grading the liquid round it in one step. Static bodies are walls and never grade. Settling a spawn runs before
	// the step, so every body that moves counts then.
	int serial = settle ? f->gradeSerial : ++f->gradeSerial;
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		b2fBody* body = f->bodies.data + b;
		if ( body->isStatic || settle )
		{
			body->grades = body->isStatic == false;
			continue;
		}
		int k = 2 * ( body->id.index1 - 1 );
		b2fGrowTable( &f->gradedBodies, k + 1, 0 );
		int* entry = f->gradedBodies.data + k;
		body->grades = body->stepWet || ( entry[0] == serial - 1 && entry[1] == (int)body->id.generation + 1 );
		if ( body->grades )
		{
			entry[0] = serial;
			entry[1] = (int)body->id.generation + 1;
		}
	}
}

// Each particle's target and class, from the depths and speeds measured and the bodies where they are now. Like the
// measuring, the last substep runs it on the workers, and it does not depend on their count.
static void SizeTargets( b2fFluid* f, b2SubStepContext* context, bool settle )
{
	int n = f->count;

	// Mass linear in depth, as in Winchenbach et al. 2017, reaching the coarsest size at adaptiveDepth. That grows
	// sizes fastest right at a surface, twice the finest within 0.4 m at the default settings, which keeps small, soft
	// particles to a thin layer along a deep floor. Next to a moving body it cost lift, a quarter of it for a crate near
	// the floor, so there size grows in a line with distance instead. Masses are the areas particles fill at rest,
	// whatever the liquid.
	float fineSize = f->def.particleSpacing, fineArea = f->fineArea;
	b2fLiquidSizes sizes[B2F_MAX_LIQUIDS];
	LiquidSizes( f, sizes, NULL, NULL );

	// First the size each particle's depth asks for, and how near a body must come to make it finer: about the depth
	// itself, so up to the liquid's reach. Particles that keep their sizes get a negative distance.
	b2fArray_ResizeGrow( f->sizeNear, n );
	float* nearOf = f->sizeNear.data;
	b2fBox bounds = { 0.0f, 0.0f, 0.0f, 0.0f };
	bool anySized = false;
	for ( int i = 0; i < n; ++i )
	{
		const b2fLiquidSizes* liquid = sizes + f->liquid[i];
		bool stays = settle ? b2fWaitsForSize( f, i ) == false : f->adaptDepth[i] < 0.0f || Evaluated( f, i, false ) == false;
		if ( stays )
		{
			float s = f->size[i] / fineSize;
			f->adaptMass[i] = f->adaptTarget[i] = fineArea * s * s;
			f->adaptUsed[i] = 0;
			f->adaptClass[i] = b2f_good;
			nearOf[i] = -1.0f;
			continue;
		}

		float t = f->adaptDepth[i] / liquid->reach;
		t = t < 1.0f ? t : 1.0f;
		float target = fineArea + ( liquid->baseMass - fineArea ) * t;

		// Around a moving body in the liquid, size grows in a line with distance from it instead, at the rate that
		// reaches the coarsest size at the reach. A body within this distance of the particle makes it finer than its
		// depth asks.
		float slope = ( liquid->ratio - 1.0f ) / liquid->reach;
		f->adaptTarget[i] = target;
		nearOf[i] = slope > 0.0f ? ( sqrtf( target / fineArea ) - 1.0f ) / slope : 0.0f;
		b2Pos p = f->pos[i];
		if ( anySized == false )
		{
			bounds = ( b2fBox ){ p.x, p.y, p.x, p.y };
			anySized = true;
		}
		bounds.minX = bounds.minX < p.x ? bounds.minX : p.x;
		bounds.maxX = bounds.maxX > p.x ? bounds.maxX : p.x;
		bounds.minY = bounds.minY < p.y ? bounds.minY : p.y;
		bounds.maxY = bounds.maxY > p.y ? bounds.maxY : p.y;
	}

	b2fGradeBins bins;
	BinGraders( f, nearOf, &bounds, anySized, &bins );

	b2fTargetPass pass = { f, sizes, nearOf, &bins, settle };
	b2SubStep_ParallelFor( context, TargetTask, n, 256, &pass );
}

// How much mass giver i gives in this change, and whether it is removed: at most its rate per second over the time since
// the last change,
// so its size and its neighbours' change a little at a time. One that is merging away is only removed once what is
// left is that small, or a quarter of the finest, so it never shrinks to a speck with too short a reach to find
// neighbours. Reads only the giver, which nothing changes before its own merge.
static float Give( const b2fFluid* f, int i, const b2fLiquidSizes* liquid, float elapsed, bool settle, bool* removing )
{
	int cls = f->adaptClass[i];
	float cap = ( settle ? 1.0f : liquid->rate * elapsed ) * f->adaptTarget[i];
	float last = cap > B2F_REMOVE_FLOOR * f->fineArea ? cap : B2F_REMOVE_FLOOR * f->fineArea;
	*removing = cls == b2f_tooSmall && f->adaptMass[i] <= last;
	float excess = cls == b2f_tooSmall ? f->adaptMass[i] : f->adaptMass[i] - f->adaptTarget[i];
	float give = *removing ? excess : ( excess < cap ? excess : cap );
	if ( cls == b2f_tooSmall && *removing == false && f->adaptMass[i] - give < last )
	{
		give = f->adaptMass[i] - last;
	}
	return give;
}

// Whether j can take mass from giver i by every test of the exchange that the merges before i's cannot change: a
// merge changes only the giver and its partners, which are then used and take no part again, so for a j still unused
// its class, liquid, mass, size and position are as the size targets left them. Of the mass test, which depends on how
// many partners i has found, this is the loosest form: a share of give over B2F_MAX_PARTNERS, or over 1 if give is not
// above zero, is the smallest share any count can give, and rounded division and addition keep the order of their
// arguments, so a j that fails it fails every count.
static inline bool MayPartner( const b2fFluid* f, int i, int j, const b2fLiquidSizes* liquid, float give, float reach2 )
{
	int cls = f->adaptClass[i];
	if ( j == i || f->adaptClass[j] > b2f_small || f->liquid[j] != f->liquid[i] )
	{
		return false;
	}

	// A particle merging away goes into neighbours at least as heavy, not into a lighter one merging away too: two such
	// with no other neighbour to take mass, among liquid at its size, otherwise passed the same mass back and forth
	// every step, each moved toward the other and back, for as long as it lasted
	if ( cls == b2f_tooSmall && f->adaptClass[j] == b2f_tooSmall &&
		 ( f->adaptMass[j] < f->adaptMass[i] || ( f->adaptMass[j] == f->adaptMass[i] && f->id[j] < f->id[i] ) ) )
	{
		return false;
	}

	// Only partners near enough, as Winchenbach et al. 2017 take them (Sec. 6.2: within h_j / 2, since merging over long
	// distances tends to be unstable). A partner moves toward the giver by its share of the distance, so this bounds
	// the move by its share of the partner's own size. Out to the giver's reach, a small partner of a large giver moved
	// by up to eleven times its size, and the step after it pushed it back (findings 93). Half our reach is one lattice
	// size, just under the spawn lattice's pitch, the liquid's spawnSpacing, so there an even lattice found no partner at
	// all and fine liquid never coarsened; the limit is the nearest neighbours of such a lattice instead
	// (B2F_PARTNER_MARGIN). At 1.25 the liquid was as lively as with no limit. Partners are of the giver's liquid, so
	// its spacing is theirs.
	float dx = (float)( f->pos[j].x - f->pos[i].x ), dy = (float)( f->pos[j].y - f->pos[i].y ), d2 = dx * dx + dy * dy;
	float partnerReach = liquid->partnerReach * b2fLatticeSize( f->size[j] );
	float least = give / (float)( give > 0.0f ? B2F_MAX_PARTNERS : 1 );
	return d2 < reach2 && d2 < partnerReach * partnerReach && f->adaptMass[j] + least < liquid->baseMass;
}

static inline bool IsGiver( const b2fFluid* f, int i )
{
	return f->adaptClass[i] == b2f_tooSmall || f->adaptClass[i] == b2f_large;
}

// The neighbours that may take i's mass, in the order the exchange meets them. Particles have moved since the grid was
// last sorted, up to def.searchSubSteps substeps ago, mostly by under one cell, so the search goes one cell further. It
// misses partners that moved more. Returns how many, or -1 when there are more than room for.
static int FindCandidates( const b2fFluid* f, int i, const b2fLiquidSizes* liquid, float give, int* out, int room )
{
	float reachI = 2.0f * b2fLatticeSize( f->size[i] ), reach2 = reachI * reachI;
	int count = 0;
	FOR_NEIGHBOURS_WITHIN( f, i, j, f->window[i] + 1, f->sleepWindow[i] < 0 ? -1 : f->sleepWindow[i] + 1 )
	{
		if ( MayPartner( f, i, j, liquid, give, reach2 ) )
		{
			if ( count == room )
			{
				return -1;
			}
			out[count++] = j;
		}
	}
	return count;
}

typedef struct b2fCandidatePass
{
	b2fFluid* f;
	b2fLiquidSizes sizes[B2F_MAX_LIQUIDS];
	float elapsed;
} b2fCandidatePass;

static void CandidateTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	b2fCandidatePass* pass = context;
	b2fFluid* f = pass->f;
	int* counts = f->mergeCandidateCount.data;
	for ( int i = start; i < end; ++i )
	{
		counts[i] = 0;
		if ( IsGiver( f, i ) )
		{
			bool removing;
			const b2fLiquidSizes* liquid = pass->sizes + f->liquid[i];
			float give = Give( f, i, liquid, pass->elapsed, false, &removing );
			counts[i] = FindCandidates( f, i, liquid, give, f->mergeCandidates.data + i * B2F_MERGE_CANDIDATES, B2F_MERGE_CANDIDATES );
		}
	}
}

// The exchange's neighbour searches, which are most of its time, on the workers: each giver's candidates, the
// neighbours that pass every test the merges before it cannot change (MayPartner). Each giver's list depends only on
// the targets and the sort, so it does not depend on the worker count, and the exchange then picks from it in particle
// order exactly as the full search would.
static void FindAllCandidates( b2fFluid* f, b2SubStepContext* context, float elapsed )
{
	int n = f->count;
	b2fArray_ResizeGrow( f->mergeCandidateCount, n );
	b2fArray_ResizeGrow( f->mergeCandidates, n * B2F_MERGE_CANDIDATES );
	b2fCandidatePass pass = { .f = f, .elapsed = elapsed };
	LiquidSizes( f, pass.sizes, NULL, NULL );
	b2SubStep_ParallelFor( context, CandidateTask, n, 256, &pass );
	f->candidatesFound = true;
}

// The second half: particles trade mass with their neighbours toward their targets, those left with none are removed
// and those too large split. Runs at the end of a step, or before one when settling, on one thread, in particle order.
// At the end of a step it picks from the candidates FindAllCandidates found in the last substep; otherwise each giver
// searches its neighbours here. Settling a spawn searches here too: there most particles give, and most of them take
// mass before their own turn, so a search for every giver ahead of time costs more than it saves (the Tank's spawn took
// 60 ms at one worker against 49). It reads the grid of the sort just before it. Sizes change by as much
// as elapsed seconds allow. Settling, they change as far as one pass can, and only for the particles waiting since
// their spawn; the rest stand still and take no part.
static void ExchangeMass( b2fFluid* f, float elapsed, bool settle, bool listed )
{
	f->sizeChanges = 0;
	int n = f->count;
	float fineSize = f->def.particleSpacing, fineArea = f->fineArea;
	b2fLiquidSizes sizes[B2F_MAX_LIQUIDS];
	LiquidSizes( f, sizes, NULL, NULL );
	B2_ASSERT( listed == false || f->mergeCandidateCount.count == n );
	const int* counts = f->mergeCandidateCount.data;

	// Removing one particle at a time gives n+1 to n merges, which can always find partners
	for ( int i = 0; i < n; ++i )
	{
		int cls = f->adaptClass[i];

		// Splits happen after this pass, but count as changes here
		if ( cls == b2f_tooLarge && f->adaptUsed[i] == 0 )
		{
			f->sizeChanges += 1;
			continue;
		}

		// Most givers have no candidate at all (FindAllCandidates), and take no partner
		if ( ( listed && counts[i] == 0 ) || IsGiver( f, i ) == false || f->adaptUsed[i] )
		{
			continue;
		}

		const b2fLiquidSizes* liquid = sizes + f->liquid[i];
		bool removing;
		float give = Give( f, i, liquid, elapsed, settle, &removing );

		// Of the candidates, the first up to B2F_MAX_PARTNERS that no earlier merge has used and that the share of give
		// so far leaves lighter than the coarsest. A giver with more candidates than its list holds searches again.
		int partners[B2F_MAX_PARTNERS], count = 0;
		if ( listed && counts[i] >= 0 )
		{
			const int* list = f->mergeCandidates.data + i * B2F_MERGE_CANDIDATES;
			for ( int k = 0; k < counts[i] && count < B2F_MAX_PARTNERS; ++k )
			{
				int j = list[k];
				if ( f->adaptUsed[j] == 0 && f->adaptMass[j] + give / (float)( count + 1 ) < liquid->baseMass )
				{
					partners[count++] = j;
				}
			}
		}
		else
		{
			float reachI = 2.0f * b2fLatticeSize( f->size[i] ), reach2 = reachI * reachI;
			FOR_NEIGHBOURS_WITHIN( f, i, j, f->window[i] + 1, f->sleepWindow[i] < 0 ? -1 : f->sleepWindow[i] + 1 )
			{
				if ( count < B2F_MAX_PARTNERS && f->adaptUsed[j] == 0 && MayPartner( f, i, j, liquid, give, reach2 ) &&
					 f->adaptMass[j] + give / (float)( count + 1 ) < liquid->baseMass )
				{
					partners[count++] = j;
				}
			}
		}
		if ( count == 0 )
		{
			continue;
		}

		// Partners move to the mass weighted mean of their own and the giver's position and velocity (Winchenbach et
		// al. 2017, Eq. 6 and 8), which keeps the centre of mass and linear momentum
		b2fCoord x = f->pos[i].x, y = f->pos[i].y;
		float share = give / (float)count;
		for ( int k = 0; k < count; ++k )
		{
			int j = partners[k];
			float m = f->adaptMass[j], total = m + share;
			f->pos[j].x = ( f->pos[j].x * m + x * share ) / total;
			f->pos[j].y = ( f->pos[j].y * m + y * share ) / total;
			f->vx[j] = ( f->vx[j] * m + f->vx[i] * share ) / total;
			f->vy[j] = ( f->vy[j] * m + f->vy[i] * share ) / total;
			if ( f->shear != NULL )
			{
				f->shear[j].x = ( f->shear[j].x * m + f->shear[i].x * share ) / total;
				f->shear[j].y = ( f->shear[j].y * m + f->shear[i].y * share ) / total;
				f->wetness[j] = ( f->wetness[j] * m + f->wetness[i] * share ) / total;
				f->soaked[j] = ( f->soaked[j] * m + f->soaked[i] * share ) / total;
			}
			f->adaptMass[j] = total;
			f->adaptUsed[j] = 1;
		}

		f->sizeChanges += 1;

		f->adaptUsed[i] = 1;
		f->adaptMass[i] -= give;
		if ( removing )
		{
			f->adaptMass[i] = 0.0f;
		}
	}

	// Particles take the sizes of their new masses, and those with none left are removed; the classes and targets go
	// with the rest for the splits below. Asleep particles of the shell, within reach of awake ones, are sized as the
	// rest are, so liquid that has settled has none to change, and one whose size changes wakes, with what it splits
	// into. Keeping them out of the pass instead left an awake particle beside sleeping ones with only one neighbour to
	// trade mass with, and the two passed it back and forth every step, each moved toward the other and back, 4 cm at
	// 1.5 m/s when partners could be as far as the giver's reach.
	b2fClearMarks( f );
	for ( int i = 0; i < n; ++i )
	{
		if ( f->adaptMass[i] <= 0.0f )
		{
			b2SetBit( &f->marked, (uint32_t)i );
		}
		else
		{
			f->size[i] = fineSize * sqrtf( f->adaptMass[i] / fineArea );
		}
		if ( f->asleep[i] != 0 && f->adaptUsed[i] )
		{
			b2fWakeParticle( f, i );
		}
	}
	int kept = n - b2fRemoveMarked( f );

	// Children sit on a ring, with one in the middle past four, and copy the parent's velocity
	for ( int i = 0; i < kept; ++i )
	{
		if ( f->adaptClass[i] != b2f_tooLarge )
		{
			continue;
		}

		float s = f->size[i] / fineSize;
		float mass = fineArea * s * s;
		int children = (int)ceilf( mass / f->adaptTarget[i] );
		children = children < B2F_MAX_CHILDREN ? children : B2F_MAX_CHILDREN;
		// No substep is running, so the fluid can grow here; it stays whole only at maxCapacity
		if ( children < 2 || b2fGrow( f, f->count + children - 1 ) == false )
		{
			continue;
		}

		// The children's size, and the same on the solver's lattice, which the distances here go by
		float child = f->size[i] / sqrtf( (float)children ), latticeChild = b2fLatticeSize( child );
		int ring = children > 4 ? children - 1 : children;
		float radius = latticeChild * B2F_SPLIT_SPACING * 0.5f / b2ComputeCosSin( B2_PI / (float)ring ).sine;
		int parentId = f->id[i];
		b2fCoord x = f->pos[i].x, y = f->pos[i].y;

		// A child inside a shape reads as a deep collision and would kick the body, so stay whole until clear
		bool clear = true;
		for ( int si = 0; si < f->shapes.count && clear; ++si )
		{
			const b2fShape* shape = f->shapes.data + si;
			float reachOut = radius + latticeChild;
			if ( ( f->shapesFiltered && ( shape->liquids >> f->liquid[i] & 1u ) == 0 ) || x + reachOut < shape->minX || x - reachOut > shape->maxX || y + reachOut < shape->minY || y - reachOut > shape->maxY )
			{
				continue;
			}

			const b2fBody* body = f->bodies.data + shape->bodyIndex;
			for ( int c = 0; c < ring && clear; ++c )
			{
				b2CosSin d = RingDirection( parentId, c, ring );
				b2Pos point = { x + radius * d.cosine, y + radius * d.sine };
				b2Vec2 local = b2InvRotateVector( body->motion.rotation, b2SubPos( point, body->origin ) );
				float distance;
				b2Vec2 normal;
				if ( b2fShapeDistance( shape, local, &distance, &normal ) && distance < 0.5f * latticeChild )
				{
					clear = false;
				}
			}
		}

		if ( clear == false )
		{
			continue;
		}
		b2fWakeParticle( f, i );

		for ( int c = 0; c < children; ++c )
		{
			int index = c == 0 ? i : f->count++;
			f->gridStale = true;
			if ( index != i )
			{
				b2fCopyParticle( f, index, i );
				f->id[index] = f->nextParticleId++;
				// A new particle has no springs: those in the table are to the parent's id, which stays with the
				// parent. It forms its own in its first substep, in a liquid without formSpringsAfterSpawn too.
				if ( f->springFormed != NULL )
				{
					f->springFormed[index] = false;
				}
			}
			bool centre = children > 4 && c == children - 1;
			b2CosSin d = RingDirection( parentId, c, ring );
			f->pos[index].x = centre ? x : x + radius * d.cosine;
			f->pos[index].y = centre ? y : y + radius * d.sine;
			f->size[index] = child;
		}
	}
}

// Whether sizes change at the end of this step. A step of no time ran no substeps, so there is no grid of this step's
// particles, and with every particle asleep no size can change.
static bool SizesChange( const b2fFluid* f )
{
	return f->adaptive && f->stepSubSteps > 0 && f->stepTime > 0.0f && f->h > 0.0f && f->count > 0 && f->asleepCount != f->count;
}

// Sizes change once a round of adaptiveSteps steps. The round's first step measures depths and the one half a round later
// changes sizes by them, so that from two steps a round on no step does both halves, which cost about the same. Half a
// round apart rather than in steps next to each other, so that with several steps a frame and a round of two frames each
// frame does one of them. Between the two the depths go with their particles.
static bool MeasureDue( const b2fFluid* f )
{
	return f->sizeStep == 0;
}

static bool ChangeDue( const b2fFluid* f )
{
	return f->depthsReady && f->sizeStep == f->def.adaptiveSteps / 2;
}

// This step's part of the pass up to the change itself
static void PrepareChange( b2fFluid* f, b2SubStepContext* context )
{
	if ( MeasureDue( f ) )
	{
		MeasureSizes( f, context, f->measureElapsed + f->stepTime, false );
		f->depthsReady = true;
	}
	MarkGraders( f, false );
	if ( ChangeDue( f ) )
	{
		SizeTargets( f, context, false );
	}
}

void b2fSizeTargets( b2fFluid* f, b2SubStepContext* context )
{
	f->targetsSubStep = 0;
	f->candidatesFound = false;
	f->measureTime = 0.0f;
	if ( SizesChange( f ) )
	{
		uint64_t ticks = b2GetTicks();
		// A round made shorter since the last step starts again
		f->sizeStep = f->sizeStep < f->def.adaptiveSteps ? f->sizeStep : 0;
		PrepareChange( f, context );
		if ( ChangeDue( f ) )
		{
			FindAllCandidates( f, context, f->changeElapsed + f->stepTime );
		}
		f->targetsSubStep = f->stepSubSteps;
		f->targetsTime = b2GetMilliseconds( ticks );
	}
}

bool b2fAdaptSizes( b2fFluid* f )
{
	int targetsSubStep = f->targetsSubStep;
	f->targetsSubStep = 0;
	bool listed = f->candidatesFound && targetsSubStep == f->stepSubSteps;
	f->candidatesFound = false;
	f->sizeChanges = 0;
	if ( SizesChange( f ) == false )
	{
		return false;
	}

	// The last substep did all up to the change, unless no substep reached it, as when every particle slept through the
	// last one; then here, and timed with the rest
	if ( targetsSubStep != f->stepSubSteps )
	{
		f->measureTime = 0.0f;
		f->targetsTime = 0.0f;
		f->sizeStep = f->sizeStep < f->def.adaptiveSteps ? f->sizeStep : 0;
		PrepareChange( f, NULL );
	}

	f->measureElapsed = MeasureDue( f ) ? 0.0f : f->measureElapsed + f->stepTime;
	f->changeElapsed += f->stepTime;
	if ( ChangeDue( f ) )
	{
		ExchangeMass( f, f->changeElapsed, false, listed );
		f->changeElapsed = 0.0f;
		f->depthsReady = false;
	}
	f->sizeStep = f->sizeStep + 1 < f->def.adaptiveSteps ? f->sizeStep + 1 : 0;
	return true;
}

// A spawned particle that took mass from its neighbours while its size settled. The spawn's particles that did not,
// and all other liquid, stay where they are while the merged ones settle.
static bool IsMerged( const b2fFluid* f, int i )
{
	return f->size[i] > 1.0001f * f->def.particleSpacing && b2fWaitsForSize( f, i );
}

// Settling stops once no merged particle moves more than this share of its lattice size in an iteration, or after this
// many iterations. Each costs about one substep of the solver, on one thread.
#define B2F_SETTLE_MOVE 0.02f
#define B2F_SETTLE_ITERATIONS 64

// What settling's own loops share: where each particle started, and each worker's largest move of a merged particle.
// The largest of those is the same however the particles are split, so the test does not depend on the worker count.
typedef struct b2fSettlePass
{
	b2fFluid* f;
	const int* from;
	int* to;
	float largest[B2_MAX_WORKERS];
} b2fSettlePass;

// Where each particle started, carried through the sort that just ran: the awake ones moved by its permutation
static void SettleFromTask( int start, int end, int worker, void* context )
{
	B2_UNUSED( worker );
	b2fSettlePass* pass = context;
	const b2fFluid* f = pass->f;
	int a = f->activeCount;
	for ( int i = start; i < end; ++i )
	{
		pass->to[i] = i < a ? pass->from[f->permutation[i]] : pass->from[i];
	}
}

// Velocities back to zero, the particles that did not merge back where they were, and the largest move of those that did
static void SettleResetTask( int start, int end, int worker, void* context )
{
	b2fSettlePass* pass = context;
	b2fFluid* f = pass->f;
	float largest = pass->largest[worker];
	for ( int i = start; i < end; ++i )
	{
		f->vx[i] = 0.0f;
		f->vy[i] = 0.0f;
		if ( IsMerged( f, i ) == false )
		{
			f->pos[i] = f->prev[i];
			continue;
		}
		float dx = (float)( f->pos[i].x - f->prev[i].x ), dy = (float)( f->pos[i].y - f->prev[i].y );
		float move = sqrtf( dx * dx + dy * dy ) / b2fLatticeSize( f->size[i] );
		largest = move > largest ? move : largest;
	}
	pass->largest[worker] = largest;
}

// A merged particle sits at the mean of where its mass came from, so merged liquid is unevenly spaced, and in its first
// step the pressure that evens it out threw the pool about, at 2 to 4 m/s rms. So before it moves, the solver's own
// passes run on the merged particles alone, with gravity, each from rest: every iteration predicts, sorts, finds
// contacts, relaxes density and pushes out of shapes, and then velocities go back to zero. The spawn's particles that
// did not merge, which line its outline, and all other liquid, are put back after each iteration, and bodies stand
// where they are and feel nothing. Velocities are then what they were before, so only positions change. The passes run
// on the step's workers, as in a substep, and compute the same at any worker count.
static void SettleMerged( b2fFluid* f, b2SubStepContext* context )
{
	int n = f->count;
	bool any = false;
	for ( int i = 0; i < n && any == false; ++i )
	{
		any = IsMerged( f, i );
	}
	if ( any == false )
	{
		return;
	}

	// Filed first, so the sorts below move only the awake particles
	b2fSortParticles( f, context );

	// Sorts move particles, so each keeps where it started, to take back its velocity from there. Scratch on the world's
	// arena, freed in reverse order below; from and scratch swap during the iterations, so the frees use the originals.
	b2Stack* stack = &f->world->stack;
	int floats = n * (int)sizeof( float ), ints = n * (int)sizeof( int );
	float* startVx = b2StackAlloc( stack, floats, "settle vx" );
	float* startVy = b2StackAlloc( stack, floats, "settle vy" );
	int* const fromBlock = b2StackAlloc( stack, ints, "settle from" );
	int* const scratchBlock = b2StackAlloc( stack, ints, "settle scratch" );
	int* from = fromBlock;
	int* scratch = scratchBlock;
	memcpy( startVx, f->vx, (size_t)floats );
	memcpy( startVy, f->vy, (size_t)floats );
	for ( int i = 0; i < n; ++i )
	{
		from[i] = i;
		f->vx[i] = 0.0f;
		f->vy[i] = 0.0f;
	}

	// Springs would form between particles that are still moving into place
	bool springy = f->springy;
	f->springy = false;
	b2fKeepViscousBodies( f );
	b2fGatherShapes( f );
	b2fReturnViscousBodies( f );

	// Every iteration sorts, and searches for itself alone
	b2fSetSearch( f, false, 0.0f );
	f->closing = false;
	b2fSettlePass pass = { .f = f };
	for ( int iteration = 0; iteration < B2F_SETTLE_ITERATIONS; ++iteration )
	{
		b2fPredict( f, context );
		b2fSortAwake( f, context );
		pass.from = from;
		pass.to = scratch;
		b2SubStep_ParallelFor( context, SettleFromTask, n, 256, &pass );
		int* swap = from;
		from = scratch;
		scratch = swap;
		b2fHoldBodies( f );
		b2fFindContacts( f, context, false );
		b2fRelaxDensity( f, context );
		b2fCollideHeld( f, context );

		memset( pass.largest, 0, sizeof( pass.largest ) );
		b2SubStep_ParallelFor( context, SettleResetTask, n, 256, &pass );
		float largest = 0.0f;
		for ( int w = 0; w < B2_MAX_WORKERS; ++w )
		{
			largest = pass.largest[w] > largest ? pass.largest[w] : largest;
		}
		if ( largest < B2F_SETTLE_MOVE )
		{
			break;
		}
	}

	for ( int i = 0; i < n; ++i )
	{
		f->vx[i] = startVx[from[i]];
		f->vy[i] = startVy[from[i]];
	}
	b2StackFree( stack, scratchBlock );
	b2StackFree( stack, fromBlock );
	b2StackFree( stack, startVy );
	b2StackFree( stack, startVx );
	f->springy = springy;
}

// A pass can only merge a particle into neighbours that are not merging themselves, so coarsening fine liquid by a
// mass ratio r takes about log r / log( 7 / 6 ) passes; 100 takes 30
#define B2F_COARSEN_PASSES 64

// Particles do not move between passes, so this is the sizes the liquid would settle to if it held still, by the rules
// of the passes during steps: those within the split and merge limits of their targets stay as they are. Each pass sorts
// again, since merges and splits change the particles and their sizes.
bool b2fSpawnsWaiting( b2fFluid* f, float h )
{
	// A step of no time, as an app takes while it is paused, moves nothing, so the spawns go on waiting
	if ( h <= 0.0f )
	{
		return false;
	}
	if ( f->coarsenLiquids == 0 || f->adaptive == false || f->count == 0 )
	{
		f->coarsenLiquids = 0;
		b2Array_Clear( f->coarsenNot );
		return false;
	}
	return true;
}

void b2fCoarsenSpawned( b2fFluid* f, b2SubStepContext* context, float h )
{
	if ( b2fSpawnsWaiting( f, h ) == false )
	{
		return;
	}

	// The sorts and the size passes' measuring and targets run on the workers; the exchanges run on this thread, in
	// particle order, as at the end of a step
	f->h = h;
	for ( int pass = 0; pass < B2F_COARSEN_PASSES; ++pass )
	{
		b2fSortParticles( f, context );
		MeasureSizes( f, context, 0.0f, true );
		MarkGraders( f, true );
		SizeTargets( f, context, true );
		ExchangeMass( f, 0.0f, true, false );
		if ( f->sizeChanges == 0 )
		{
			break;
		}
	}

	SettleMerged( f, context );
	f->coarsenLiquids = 0;
	b2Array_Clear( f->coarsenNot );
}
