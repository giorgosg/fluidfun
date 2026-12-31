// SPDX-License-Identifier: MIT
// Sorts particles into grid cells, so neighbours are found in the cells around a particle. Cells fit the finest
// particles, and each particle searches as many cells around its own as its largest possible neighbour needs.
#include "fluid_internal.h"

#include "bitset.h"
#include "physics_world.h"
#include "platform.h"

// The grid has at most this many cells a side, and this many in all for n particles
#define B2F_GRID_SIDE 8192
static int64_t CellLimit( int n )
{
	return 16 * (int64_t)n > ( 1 << 16 ) ? 16 * (int64_t)n : ( 1 << 16 );
}

// Cells along one side of a grid over a box, border included, or more than B2F_GRID_SIDE for any side too long, without
// overflowing the conversion for a particle however far away. The same arithmetic as the grid's own.
static int CellsAcross( b2fCoord lo, b2fCoord hi, float cell, int border )
{
	float t = (float)( hi - lo ) / cell;
	return t < (float)B2F_GRID_SIDE ? (int)t + 1 + 2 * border : B2F_GRID_SIDE + 1;
}

static bool GridFits( const b2fBox* box, float cell, int border, int64_t limit )
{
	int width = CellsAcross( box->minX, box->maxX, cell, border ), height = CellsAcross( box->minY, box->maxY, cell, border );
	return width <= B2F_GRID_SIDE && height <= B2F_GRID_SIDE && (int64_t)width * height <= limit;
}

void b2fPlainAxis( b2fAxis* axis, b2fCoord origin, float inverse )
{
	b2Array_Clear( axis->stretches );
	b2Array_Push( axis->stretches, ( (b2fStretch){ origin, 0 } ) );
	axis->inverse = inverse;
}

void b2fFreeAxis( b2fAxis* axis )
{
	b2Array_Destroy( axis->stretches );
	*axis = ( b2fAxis ){ 0 };
}

// Bins of this many cells mark where particles are along an axis, coarser when the axis is long, so there are at most
// B2F_AXIS_BINS of them: 2^22 bits, 512 KB, which at the default spacing reaches over 10,000 km
#define B2F_AXIS_BIN_CELLS 8
#define B2F_AXIS_BINS ( 1u << 22 )

void b2fBeginAxis( b2fFluid* f, int which, b2fAxisLayout* layout, b2fCoord lo, b2fCoord hi, float cell )
{
	int binCells = B2F_AXIS_BIN_CELLS;
	double extent = (double)( hi - lo );
	while ( extent / ( (double)binCells * (double)cell ) >= (double)( B2F_AXIS_BINS - 1 ) )
	{
		binCells *= 2;
	}
	*layout = ( b2fAxisLayout ){
		.lo = lo,
		.hi = hi,
		.cell = cell,
		.binCells = binCells,
		.inverseBin = 1.0 / ( (double)binCells * (double)cell ),
		.binCount = (uint32_t)( extent / ( (double)binCells * (double)cell ) ) + 1,
		.bits = f->axisBits + which,
	};
	b2SetBitCountAndClear( layout->bits, layout->binCount );
}

uint32_t b2fAxisBin( const b2fAxisLayout* layout, b2fCoord v )
{
	double t = (double)( v - layout->lo ) * layout->inverseBin;
	return t > 0.0 ? ( t < (double)( layout->binCount - 1 ) ? (uint32_t)t : layout->binCount - 1 ) : 0;
}

void b2fMarkAxis( b2fAxisLayout* layout, b2fCoord v )
{
	b2SetBit( layout->bits, b2fAxisBin( layout, v ) );
}

// Walks the marked bins in order. A stretch starts at the liquid's first bin, border cells into the grid, and runs while
// the empty space between marked bins is no more than gap cells. Past that the next marked bin starts a stretch gap
// cells after the last one's end. Within a stretch cells are a cell size apart in the world, as in a grid of one stretch,
// and the map from coordinates to cells keeps their order and never moves two apart (b2fAxis). The last bin past a
// stretch's end is where its particles end; rounding can put one a cell further, which the next stretch's first cell
// still holds off.
int b2fFinishAxis( b2fAxis* axis, const b2fAxisLayout* layout, int border, int gap, int limit )
{
	float cell = layout->cell;
	double binLength = (double)layout->binCells * (double)cell;
	b2fPlainAxis( axis, layout->lo - (b2fCoord)border * cell, 1.0f / cell );

	// The current stretch's first cell and first bin; the first stretch's bins start at the border
	int64_t stretchFirst = border, stretchBin = 0, previous = -1;
	const b2BitSet* bits = layout->bits;
	for ( uint32_t block = 0; block < bits->blockCount; ++block )
	{
		uint64_t word = bits->bits[block];
		while ( word != 0 )
		{
			int64_t bin = (int64_t)block * 64 + b2CTZ64( word );
			word &= word - 1;
			if ( previous >= 0 && ( bin - previous - 1 ) * layout->binCells > gap )
			{
				int64_t end = stretchFirst + ( previous + 1 - stretchBin ) * layout->binCells;
				int64_t start = end + gap;
				if ( start > limit )
				{
					return limit + 1;
				}
				b2fStretch stretch = { layout->lo + (b2fCoord)( (double)bin * binLength ), (int)start };
				b2Array_Push( axis->stretches, stretch );
				stretchFirst = start;
				stretchBin = bin;
			}
			previous = bin;
		}
	}

	float last = b2fAxisCoord( axis, layout->hi );
	if ( last + 1.0f + (float)border > (float)limit )
	{
		return limit + 1;
	}
	return (int)last + 1 + border;
}

static inline b2fCoord Along( const b2fFluid* f, int i, int axis )
{
	return axis == 0 ? f->pos[i].x : f->pos[i].y;
}

// Bins of the histogram that finds the bulk along an axis
#define B2F_BULK_BINS 4096
// A window this many bins long or longer is placed by the histogram; a shorter one is first zoomed into
#define B2F_BULK_ZOOM 64

// Along one axis, the stretch no longer than length that holds the most particles, from a histogram over [lo, hi],
// which every particle is in at first: bounds of the particles in the run of bins that fits in length and holds the
// most, the first such run. Where the bins are too coarse to place it well, the histogram is taken again over the run
// that holds the most, two bins longer than what fits, which narrows the range by at least B2F_BULK_BINS / 66 a time.
static void DensestRun( const b2fFluid* f, const int* list, int first, int last, int axis, double length, b2fCoord* lo, b2fCoord* hi )
{
	int counts[B2F_BULK_BINS];
	b2fCoord a = *lo, b = *hi;
	for ( int zoom = 0; zoom < 8 && (double)( b - a ) > length; ++zoom )
	{
		double bin = (double)( b - a ) / B2F_BULK_BINS;
		memset( counts, 0, sizeof( counts ) );
		FOR_RUN( list, first, last, i )
		{
			b2fCoord v = Along( f, i, axis );
			if ( a <= v && v <= b )
			{
				int k = (int)( (double)( v - a ) / bin );
				counts[k < B2F_BULK_BINS ? k : B2F_BULK_BINS - 1] += 1;
			}
		}

		int fit = (int)( length / bin );
		bool placed = fit >= B2F_BULK_ZOOM;
		int run = placed ? fit : ( fit > 1 ? fit : 1 ) + 2;
		run = run < B2F_BULK_BINS ? run : B2F_BULK_BINS;
		int sum = 0, best = -1, start = 0;
		for ( int k = 0; k < B2F_BULK_BINS; ++k )
		{
			sum += counts[k] - ( k >= run ? counts[k - run] : 0 );
			if ( k >= run - 1 && sum > best )
			{
				best = sum;
				start = k - run + 1;
			}
		}
		b2fCoord na = a + (b2fCoord)( start * bin ), nb = start + run < B2F_BULK_BINS ? a + (b2fCoord)( ( start + run ) * bin ) : b;
		a = na;
		b = nb;
		if ( placed )
		{
			break;
		}
	}

	// The particles in the stretch, from their own bounds
	b2fCoord low = b, high = a;
	FOR_RUN( list, first, last, i )
	{
		b2fCoord v = Along( f, i, axis );
		if ( a <= v && v <= b )
		{
			low = v < low ? v : low;
			high = v > high ? v : high;
		}
	}
	*lo = low;
	*hi = high;
}

// Sets the bulk along one axis to the stretch of all that holds the most particles within cells cells of the grid's
// side, border included. Returns false if that leaves no room.
static bool Widen( const b2fFluid* f, const int* list, int first, int last, int axis, int64_t cells, float cell, int border, const b2fBox* all,
				   b2fBox* bulk )
{
	int64_t room = ( cells < B2F_GRID_SIDE ? cells : B2F_GRID_SIDE ) - 2 - 2 * border;
	if ( room < 1 )
	{
		return false;
	}
	b2fCoord* lo = axis == 0 ? &bulk->minX : &bulk->minY;
	b2fCoord* hi = axis == 0 ? &bulk->maxX : &bulk->maxY;
	*lo = axis == 0 ? all->minX : all->minY;
	*hi = axis == 0 ? all->maxX : all->maxY;
	DensestRun( f, list, first, last, axis, (double)cell * (double)room, lo, hi );
	return true;
}

static b2fBox Bounds( const b2fFluid* f, const int* list, int first, int last )
{
	int i0 = list != NULL ? list[first] : first;
	b2fBox box = { f->pos[i0].x, f->pos[i0].y, f->pos[i0].x, f->pos[i0].y };
	FOR_RUN( list, first + 1, last, i )
	{
		box.minX = box.minX < f->pos[i].x ? box.minX : f->pos[i].x;
		box.maxX = box.maxX > f->pos[i].x ? box.maxX : f->pos[i].x;
		box.minY = box.minY < f->pos[i].y ? box.minY : f->pos[i].y;
		box.maxY = box.maxY > f->pos[i].y ? box.maxY : f->pos[i].y;
	}
	return box;
}

bool b2fFindBulk( const b2fFluid* f, const int* list, int first, int last, float cell, int border, b2fBox* all, b2fBox* bulk,
				  int* outside )
{
	b2fBox box = Bounds( f, list, first, last );
	*all = box;
	*bulk = box;
	int64_t limit = CellLimit( last - first );
	if ( GridFits( &box, cell, border, limit ) )
	{
		return false;
	}

	// First the most particles each axis holds within the side of a square grid, which finds the densest part of the
	// liquid along each. Then along x the most within the width that part's height leaves, and along y the most
	// within the height that width leaves, so a long pool is not cut short. Each run's bounds are its particles', which
	// leaves the other axis all the room it can have. Two cells short of each limit, for rounding.
	int64_t square = (int64_t)sqrt( (double)limit );
	if ( Widen( f, list, first, last, 0, square, cell, border, &box, bulk ) == false ||
		 Widen( f, list, first, last, 1, square, cell, border, &box, bulk ) == false ||
		 Widen( f, list, first, last, 0, limit / CellsAcross( bulk->minY, bulk->maxY, cell, border ), cell, border, &box, bulk ) == false ||
		 Widen( f, list, first, last, 1, limit / CellsAcross( bulk->minX, bulk->maxX, cell, border ), cell, border, &box, bulk ) == false )
	{
		*bulk = box;
		return false;
	}
	if ( GridFits( bulk, cell, border, limit ) == false )
	{
		*bulk = box;
		return false;
	}

	// Liquid split into parts of similar size has no bulk: filed into edge cells, the rest would cost more than larger
	// cells do
	int count = 0;
	FOR_RUN( list, first, last, i )
	{
		b2Pos p = f->pos[i];
		count += p.x < bulk->minX || p.x > bulk->maxX || p.y < bulk->minY || p.y > bulk->maxY ? 1 : 0;
	}
	if ( count > ( last - first ) / B2F_BULK_OUTSIDE )
	{
		*bulk = box;
		return false;
	}
	if ( outside != NULL )
	{
		*outside = count;
	}
	return true;
}


// The most parts b2fFindParts lists: stretches along x times stretches along y
#define B2F_MAX_PARTS 4096

int b2fFindParts( b2fFluid* f, float cell, int gap )
{
	int n = f->count;
	if ( n == 0 )
	{
		return 1;
	}
	b2fBox box = Bounds( f, NULL, 0, n );
	if ( (float)( box.maxX - box.minX ) / cell <= (float)gap && (float)( box.maxY - box.minY ) / cell <= (float)gap )
	{
		return 1;
	}

	b2fAxisLayout layouts[2];
	b2fBeginAxis( f, 0, layouts, box.minX, box.maxX, cell );
	b2fBeginAxis( f, 1, layouts + 1, box.minY, box.maxY, cell );
	for ( int i = 0; i < n; ++i )
	{
		b2fMarkAxis( layouts, f->pos[i].x );
		b2fMarkAxis( layouts + 1, f->pos[i].y );
	}
	b2fFinishAxis( f->partAxes, layouts, 0, gap, INT_MAX / 2 );
	b2fFinishAxis( f->partAxes + 1, layouts + 1, 0, gap, INT_MAX / 2 );
	int nx = f->partAxes[0].stretches.count, ny = f->partAxes[1].stretches.count;
	if ( nx * ny == 1 || (int64_t)nx * ny > B2F_MAX_PARTS )
	{
		return 1;
	}

	int parts = nx * ny;
	b2fArray_ResizeGrow( f->partStart, parts + 1 );
	b2fArray_ResizeGrow( f->partList, n );
	b2fArray_ResizeGrow( f->partOf, n );
	memset( f->partStart.data, 0, (size_t)( parts + 1 ) * sizeof( int ) );

	// A particle's stretch goes by its bin, as the marks did, so one on the edge of a bin is in the stretch of that bin
	for ( int i = 0; i < n; ++i )
	{
		int s[2];
		for ( int a = 0; a < 2; ++a )
		{
			const b2fAxis* axis = f->partAxes + a;
			const b2fAxisLayout* layout = layouts + a;
			uint32_t bin = b2fAxisBin( layout, a == 0 ? f->pos[i].x : f->pos[i].y );
			int lo = 0, hi = axis->stretches.count - 1;
			while ( lo < hi )
			{
				int mid = ( lo + hi + 1 ) >> 1;
				if ( b2fAxisBin( layout, axis->stretches.data[mid].origin ) <= bin )
				{
					lo = mid;
				}
				else
				{
					hi = mid - 1;
				}
			}
			s[a] = lo;
		}
		int part = s[1] * nx + s[0];
		f->partOf.data[i] = part;
		f->partStart.data[part + 1] += 1;
	}
	for ( int p = 0; p < parts; ++p )
	{
		f->partStart.data[p + 1] += f->partStart.data[p];
	}
	for ( int i = 0; i < n; ++i )
	{
		f->partList.data[f->partStart.data[f->partOf.data[i]]++] = i;
	}
	for ( int p = parts; p > 0; --p )
	{
		f->partStart.data[p] = f->partStart.data[p - 1];
	}
	f->partStart.data[0] = 0;
	return parts;
}

bool b2fFitsGrid( const b2fBox* box, float cell, int border, int count )
{
	return GridFits( box, cell, border, CellLimit( count ) );
}

// The largest particle any liquid can have, on the solver's lattice: adaptive sizes merge up to adaptiveRatio times the
// finest. The sleep grid's border makes room for it, so an awake particle grown since the grid was made still finds
// its neighbours there.
static float LargestPossible( const b2fFluid* f )
{
	float largest = 0.5f * f->radius;
	if ( f->adaptive )
	{
		for ( int l = 0; l < f->liquidCount; ++l )
		{
			float ratio = f->liquids[l].def.tuning.adaptiveRatio;
			float size = b2fLatticeSize( ratio * f->def.particleSpacing );
			largest = f->liquids[l].alive && size > largest ? size : largest;
		}
	}
	return largest;
}

// Building a grid over a run of particles, first to last of list (or of the particles themselves, with no list), on
// every worker. The run is cut into chunks, each a stretch of the run in its order, and the passes over particles
// take a chunk at a time; the passes over cells take a row of blocks at a time. Nothing here depends on how the
// chunks fall, so the grid is the same at any worker count.
typedef struct b2fGridBuild
{
	b2fFluid* f;
	b2fGrid* grid;
	const int* list;
	int first, count, chunkSize, chunkCount;
	// Whether the run is put in row order before it is sorted into cells, which takes more than one chunk
	bool byRows;
	// With the axes cut, where the particles are along each (CutGrid)
	b2fAxisLayout lx, ly;
	// The grid's blocks across and down
	int bw, bh;
} b2fGridBuild;

#define FOR_CHUNK( build, chunk, k, i )                                                                                \
	for ( int k = ( chunk ) * ( build )->chunkSize, end_ = b2MinInt( k + ( build )->chunkSize, ( build )->count ), i = 0; \
		  k < end_ && ( i = ( build )->list != NULL ? ( build )->list[( build )->first + k] : ( build )->first + k, true ); ++k )

// Each chunk's bounds and, with sizes that vary, its largest size on the solver's lattice
static void ChunkBoundsTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fGridBuild* build = context;
	const b2fFluid* f = build->f;
	bool adaptive = f->adaptive;
	for ( int chunk = start; chunk < end; ++chunk )
	{
		int i0 = build->list != NULL ? build->list[build->first + chunk * build->chunkSize] : build->first + chunk * build->chunkSize;
		b2fBox box = { f->pos[i0].x, f->pos[i0].y, f->pos[i0].x, f->pos[i0].y };
		float largest = 0.0f;
		FOR_CHUNK( build, chunk, k, i )
		{
			box.minX = box.minX < f->pos[i].x ? box.minX : f->pos[i].x;
			box.maxX = box.maxX > f->pos[i].x ? box.maxX : f->pos[i].x;
			box.minY = box.minY < f->pos[i].y ? box.minY : f->pos[i].y;
			box.maxY = box.maxY > f->pos[i].y ? box.maxY : f->pos[i].y;
			if ( adaptive )
			{
				float size = b2fLatticeSize( f->size[i] );
				largest = largest > size ? largest : size;
			}
		}
		build->f->gridChunks.data[chunk] = ( b2fGridChunk ){ box, largest };
	}
}

// Marks the bins along each axis that hold a particle, as b2fMarkAxis does, on several workers at once. A word is read
// before it is written, so once a bin is marked the workers only read it.
static inline void MarkAxisShared( b2fAxisLayout* layout, b2fCoord v )
{
	uint32_t bin = b2fAxisBin( layout, v );
	uint64_t* word = layout->bits->bits + bin / 64;
	uint64_t bit = (uint64_t)1 << ( bin % 64 );
	if ( ( b2AtomicLoadU64Raw( word ) & bit ) == 0 )
	{
		b2AtomicOrU64( word, bit );
	}
}

static void ChunkMarkTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fGridBuild* build = context;
	const b2fFluid* f = build->f;
	for ( int chunk = start; chunk < end; ++chunk )
	{
		FOR_CHUNK( build, chunk, k, i )
		{
			MarkAxisShared( &build->lx, f->pos[i].x );
			MarkAxisShared( &build->ly, f->pos[i].y );
		}
	}
}

// Lays out the grid's axes over the run at this cell, with the empty space between parts of the liquid cut to a gap
// one cell wider than the border, so no search window reaches across it. Returns whether the grid fits its limits,
// and its size.
static bool CutGrid( b2fGridBuild* build, b2SubStepContext* context, float cell, int border, int64_t limit, int* width, int* height )
{
	b2fFluid* f = build->f;
	b2fGrid* grid = build->grid;
	b2fBeginAxis( f, 0, &build->lx, grid->all.minX, grid->all.maxX, cell );
	b2fBeginAxis( f, 1, &build->ly, grid->all.minY, grid->all.maxY, cell );
	b2SubStep_ParallelFor( context, ChunkMarkTask, build->chunkCount, 1, build );
	int gap = border + 1;
	*width = b2fFinishAxis( &grid->ax, &build->lx, border, gap, B2F_GRID_SIDE );
	*height = b2fFinishAxis( &grid->ay, &build->ly, border, gap, B2F_GRID_SIDE );
	return *width <= B2F_GRID_SIDE && *height <= B2F_GRID_SIDE && (int64_t)*width * *height <= limit;
}

// Each particle's cell and block, and how many of each chunk's particles are in each row of blocks. A grid that is not
// cut keeps its corner and cell in locals, as stores to the cells could otherwise change them for the compiler: reading
// them through the axes for every particle made the Tank's sort 7% slower. Clamped in float before the conversion, so
// a particle however far out is in range.
static void ChunkCellTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fGridBuild* build = context;
	b2fFluid* f = build->f;
	const b2fGrid* grid = build->grid;
	bool cut = grid->cut, adaptive = f->adaptive, byRows = build->byRows;
	b2fCoord gx = grid->x, gy = grid->y;
	float inv = 1.0f / grid->cell;
	int width = grid->width, height = grid->height, bw = build->bw, bh = build->bh, border = grid->border;
	float firstCell = (float)border, lastX = (float)( width - 1 - border ), lastY = (float)( height - 1 - border );
	int* rowOf = f->gridRowOf.data;
	for ( int chunk = start; chunk < end; ++chunk )
	{
		int* rows = f->gridRows.data + chunk * bh;
		memset( rows, 0, (size_t)bh * sizeof( int ) );
		FOR_CHUNK( build, chunk, k, i )
		{
			float tx, ty;
			if ( cut )
			{
				tx = b2fAxisCoord( &grid->ax, f->pos[i].x );
				ty = b2fAxisCoord( &grid->ay, f->pos[i].y );
			}
			else
			{
				tx = (float)( f->pos[i].x - gx ) * inv;
				ty = (float)( f->pos[i].y - gy ) * inv;
			}
			int cx = (int)( tx > firstCell ? ( tx < lastX ? tx : lastX ) : firstCell );
			int cy = (int)( ty > firstCell ? ( ty < lastY ? ty : lastY ) : firstCell );
			int by = cy >> B2F_BLOCK_SHIFT;
			f->sortCell[i] = cy * width + cx;
			rows[by] += 1;
			if ( byRows )
			{
				rowOf[k] = by;
			}
			if ( adaptive )
			{
				f->sortBlock[i] = by * bw + ( cx >> B2F_BLOCK_SHIFT );
			}
		}
	}
}

// Lists each chunk's particles by row of blocks, after those of the same row in the chunks before it, so the run is in
// row order and, within a row, in its own order
static void ChunkRowTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fGridBuild* build = context;
	b2fFluid* f = build->f;
	const int* rowOf = f->gridRowOf.data;
	int* order = f->gridRowOrder.data;
	for ( int chunk = start; chunk < end; ++chunk )
	{
		int* next = f->gridRows.data + chunk * build->bh;
		FOR_CHUNK( build, chunk, k, i )
		{
			order[next[rowOf[k]]++] = i;
		}
	}
}

// For each range of rows of blocks, a counting sort of its particles into their cells, keeping their order within a
// cell, which gives the cells' starts and the permutation there. Placed from the last particle back, each cell's count
// runs down from its end to its start. With sizes that vary, also the largest particle in each block, kept in
// blockReach until SpreadTask, and how far along its row each block's reaches. With one chunk the whole grid is one
// range and its particles are the run in its own order.
static void BlockRowSortTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fGridBuild* build = context;
	b2fFluid* f = build->f;
	b2fGrid* grid = build->grid;
	bool adaptive = f->adaptive;
	int width = grid->width, height = grid->height, bw = build->bw;
	const int* rowStart = f->gridRows.data + build->chunkCount * build->bh;
	const int* order = build->byRows ? f->gridRowOrder.data : build->list != NULL ? build->list + build->first : NULL;
	int* cellStart = grid->start.data;
	float blockLength = B2F_BLOCK_CELLS * grid->cell;
	int c0 = ( start << B2F_BLOCK_SHIFT ) * width, c1 = b2MinInt( end << B2F_BLOCK_SHIFT, height ) * width;
	int k0 = rowStart[start], k1 = rowStart[end];
	memset( cellStart + c0, 0, (size_t)( c1 - c0 ) * sizeof( int ) );
	float* sizes = grid->blockReach.data;
	if ( adaptive )
	{
		memset( sizes + start * bw, 0, (size_t)( ( end - start ) * bw ) * sizeof( float ) );
	}
	for ( int k = k0; k < k1; ++k )
	{
		int i = order != NULL ? order[k] : build->first + k;
		cellStart[f->sortCell[i]] += 1;
		if ( adaptive )
		{
			float size = b2fLatticeSize( f->size[i] ), *s = sizes + f->sortBlock[i];
			*s = *s > size ? *s : size;
		}
	}
	int run = build->first + k0;
	for ( int c = c0; c < c1; ++c )
	{
		run += cellStart[c];
		cellStart[c] = run;
	}
	for ( int k = k1 - 1; k >= k0; --k )
	{
		int i = order != NULL ? order[k] : build->first + k;
		f->permutation[--cellStart[f->sortCell[i]]] = i;
	}

	if ( adaptive == false )
	{
		return;
	}
	for ( int by = start; by < end; ++by )
	{
		const float* own = sizes + by * bw;
		float* along = grid->blockSize.data + by * bw;
		memset( along, 0, (size_t)bw * sizeof( float ) );
		float largest = 0.0f;
		for ( int bx = 0; bx < bw; ++bx )
		{
			float size = own[bx];
			if ( size > 0.0f )
			{
				int k = (int)ceilf( 2.0f * size / blockLength );
				int x0 = bx > k ? bx - k : 0, x1 = bx + k < bw - 1 ? bx + k : bw - 1;
				for ( int x = x0; x <= x1; ++x )
				{
					along[x] = along[x] > size ? along[x] : size;
				}
				largest = largest > size ? largest : size;
			}
		}
		f->gridRowLargest.data[by] = largest;
	}
}

// Particles i and j interact closer than s_i + s_j, with sizes on the solver's lattice, as everywhere in this file. If
// j is the larger, they are closer than 2 s_j, so each block takes the size of the largest particle within twice its
// size of the block. A particle's reach is then its own size plus the larger of its own and its block's, which finds
// every neighbour, so pairs are always found from both sides.
// Points k blocks apart are at least k - 1 blocks apart, so a size reaches ceil( 2 size / block ) blocks, as far down
// and up as across. BlockRowSortTask spreads each size along its row of blocks; here each block takes the largest of
// those in its column that reach it. That is the largest that reaches it at all: a larger size reaches at least as far,
// so the size each row passes on is the one that reaches furthest from there. Rows whose largest reaches no further
// than the row before them are skipped.
static void SpreadTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fGridBuild* build = context;
	b2fFluid* f = build->f;
	b2fGrid* grid = build->grid;
	int bw = build->bw, bh = build->bh;
	float blockLength = B2F_BLOCK_CELLS * grid->cell;
	int far = (int)ceilf( 2.0f * grid->sizeLargest / blockLength );
	const float* along = grid->blockSize.data;
	const float* rowLargest = f->gridRowLargest.data;
	for ( int by = start; by < end; ++by )
	{
		int y0 = by > far ? by - far : 0, y1 = by + far < bh - 1 ? by + far : bh - 1;
		float* reach = grid->blockReach.data + by * bw;
		memset( reach, 0, (size_t)bw * sizeof( float ) );
		for ( int y = y0; y <= y1; ++y )
		{
			int dy = y > by ? y - by : by - y;
			if ( rowLargest[y] == 0.0f || (int)ceilf( 2.0f * rowLargest[y] / blockLength ) < dy )
			{
				continue;
			}
			const float* row = along + y * bw;
			for ( int bx = 0; bx < bw; ++bx )
			{
				float size = row[bx];
				if ( size > reach[bx] && (int)ceilf( 2.0f * size / blockLength ) >= dy )
				{
					reach[bx] = size;
				}
			}
		}
	}
}

// Particles a chunk takes at least, and chunks a worker at most. A run of one chunk, as on one worker, is sorted into
// its cells in one pass on this thread, as the cost of handing out the passes outweighs what they share there. At 2048
// a chunk, a liquid of a few thousand particles was two or three chunks, and the chunk passes left most workers idle;
// 1024 took 1-5% off the step at 12 workers in most scenes and changed none at 6 (box2d-fluids findings 130).
#define B2F_GRID_CHUNK 1024
#define B2F_GRID_CHUNKS_PER_WORKER 4

// Lays a grid over the particles first to last and counts them into its cells: their cells in sortCell, and in
// permutation, from first on, the particle each sorted place takes. The border makes room for particles as large as
// room, as well as the largest in the run. Runs on the workers of the substep, or on this thread with no context.
static void BuildGrid( b2fFluid* f, b2SubStepContext* context, b2fGrid* grid, const int* list, int first, int last, float room )
{
	int count = last - first;
	int workers = context != NULL ? f->world->workerCount : 1;
	int chunkCount = b2MaxInt( 1, b2MinInt( B2F_GRID_CHUNKS_PER_WORKER * workers, ( count + B2F_GRID_CHUNK - 1 ) / B2F_GRID_CHUNK ) );
	chunkCount = workers > 1 ? chunkCount : 1;
	b2fGridBuild build = {
		.f = f,
		.grid = grid,
		.list = list,
		.first = first,
		.count = count,
		.chunkSize = ( count + chunkCount - 1 ) / chunkCount,
	};
	build.chunkCount = ( count + build.chunkSize - 1 ) / build.chunkSize;
	build.byRows = build.chunkCount > 1;
	b2fArray_ResizeGrow( f->gridChunks, build.chunkCount );
	b2SubStep_ParallelFor( context, ChunkBoundsTask, build.chunkCount, 1, &build );

	bool adaptive = f->adaptive;
	b2fBox box = f->gridChunks.data[0].box;
	float largest = 0.5f * f->radius;
	for ( int chunk = 0; chunk < build.chunkCount; ++chunk )
	{
		b2fGridChunk c = f->gridChunks.data[chunk];
		box.minX = box.minX < c.box.minX ? box.minX : c.box.minX;
		box.maxX = box.maxX > c.box.maxX ? box.maxX : c.box.maxX;
		box.minY = box.minY < c.box.minY ? box.minY : c.box.minY;
		box.maxY = box.maxY > c.box.maxY ? box.maxY : c.box.maxY;
		largest = largest > c.largest ? largest : c.largest;
	}
	grid->sizeLargest = largest;
	largest = largest > room ? largest : room;
	grid->largest = largest;

	// The border holds the widest search: a reach of at most twice the largest size, and one more cell for the merge
	// search, which runs after particles have moved. Uniform sizes have cells half as wide, with the same skin, and search
	// two cells each side, which reach as far as one cell of the full size, so they keep two border cells. The finer cells
	// fit the circle of the interaction radius better: the density pass searches the cells of a square round the particle
	// (WindowSpan), which cut the 3 m pool's density pass by 19% and the Jelly And Dough's, which searches whole windows
	// of them, by 9% (findings 124). With sizes that vary the windows are 5-9 cells of the full size already, and halving
	// them made the Tank's density pass 33% slower in a prototype, as the rows doubled.
	// The grid covers every particle when that fits at the smallest cell. Otherwise it covers the bulk of the
	// liquid when that fits (b2fFindBulk), and the particles outside go in the cells along its edge, the nearest to
	// them. Cells only gather candidates, which every pass accepts by their distance, so a particle in the wrong cell
	// is still right: it finds no neighbours. Clamping keeps the order of coordinates, and moves two points no further
	// apart in cells, so particles out there still find each other. Liquid spread thinly over a wide area, with no
	// bulk that fits, gets larger cells, so the grid stays in proportion to the particle count.
	//
	// When the liquid is in parts far apart, the empty space between them along each axis is cut out first, which keeps
	// the smallest cell however far apart the parts are (b2fAxis). Only where that does not fit either, as with spray
	// over a wide area, does the grid fall back to the bulk and to larger cells.
	float cs = adaptive ? f->cellSize : 0.5f * f->cellSize;
	int border = adaptive ? (int)ceilf( 2.0f * largest / cs ) + 1 : 2;
	int64_t cellLimit = CellLimit( count );
	grid->all = box;
	grid->bulkOnly = false;
	grid->cut = false;
	int width = 0, height = 0;
	if ( GridFits( &box, cs, border, cellLimit ) == false && CutGrid( &build, context, cs, border, cellLimit, &width, &height ) )
	{
		grid->cut = true;
		grid->x = grid->ax.stretches.data[0].origin;
		grid->y = grid->ay.stretches.data[0].origin;
	}
	else
	{
		if ( GridFits( &box, cs, border, cellLimit ) == false )
		{
			grid->bulkOnly = b2fFindBulk( f, list, first, last, cs, border, &grid->all, &box, NULL );
		}
		while ( true )
		{
			border = adaptive ? (int)ceilf( 2.0f * largest / cs ) + 1 : 2;
			width = CellsAcross( box.minX, box.maxX, cs, border );
			height = CellsAcross( box.minY, box.maxY, cs, border );
			if ( width <= B2F_GRID_SIDE && height <= B2F_GRID_SIDE && (int64_t)width * height <= cellLimit )
			{
				break;
			}
			cs *= 2.0f;
		}
		grid->x = box.minX - border * cs;
		grid->y = box.minY - border * cs;
		b2fPlainAxis( &grid->ax, grid->x, 1.0f / cs );
		b2fPlainAxis( &grid->ay, grid->y, 1.0f / cs );
	}
	grid->bulk = box;
	grid->cell = cs;
	grid->border = border;
	grid->uniformWindow = adaptive ? 0 : (int)ceilf( f->radius / cs );
	grid->width = width;
	grid->height = height;

	int cellCount = width * height;
	b2fArray_ResizeGrow( grid->start, cellCount + 2 );
	build.bw = ( width + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT;
	build.bh = ( height + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT;
	if ( adaptive )
	{
		b2fArray_ResizeGrow( grid->blockSize, build.bw * build.bh );
		b2fArray_ResizeGrow( grid->blockReach, build.bw * build.bh );
		b2fArray_ResizeGrow( f->gridRowLargest, build.bh );
	}

	// Each chunk counts its particles into rows. Then, row by row and chunk by chunk, where each chunk's particles of
	// each row go in row order, and where each row starts, after the chunks' counts.
	b2fArray_ResizeGrow( f->gridRows, ( build.chunkCount + 1 ) * build.bh + 1 );
	b2fArray_ResizeGrow( f->gridRowOf, count );
	b2fArray_ResizeGrow( f->gridRowOrder, count );
	b2SubStep_ParallelFor( context, ChunkCellTask, build.chunkCount, 1, &build );
	int* rows = f->gridRows.data;
	int* rowStart = rows + build.chunkCount * build.bh;
	int run = 0;
	for ( int by = 0; by < build.bh; ++by )
	{
		rowStart[by] = run;
		for ( int chunk = 0; chunk < build.chunkCount; ++chunk )
		{
			int n = rows[chunk * build.bh + by];
			rows[chunk * build.bh + by] = run;
			run += n;
		}
	}
	rowStart[build.bh] = run;

	// The run in row order, then each row of blocks sorted into its cells
	int rowRange = build.byRows ? 1 : build.bh;
	if ( build.byRows )
	{
		b2SubStep_ParallelFor( context, ChunkRowTask, build.chunkCount, 1, &build );
	}
	b2SubStep_ParallelFor( context, BlockRowSortTask, build.bh, rowRange, &build );
	grid->start.data[cellCount] = last;
	grid->start.data[cellCount + 1] = 0;

	if ( adaptive )
	{
		b2SubStep_ParallelFor( context, SpreadTask, build.bh, rowRange, &build );
	}
}

// How many cells each side of its own a particle of this size in this block searches in a grid: its own size plus the
// larger of its own and the largest whose reach touches the block
static inline int GridWindow( const b2fGrid* grid, int block, float size )
{
	float near = grid->blockReach.data[block], s = b2fLatticeSize( size ), reach = s + ( near > s ? near : s );
	return (int)ceilf( reach / grid->cell );
}

// The particles of a row of a block's cells are one run
static inline int BlockRun( const b2fGrid* grid, int bx, int y, int* end )
{
	const int* row = grid->start.data + y * grid->width;
	*end = row[b2MinInt( ( bx + 1 ) << B2F_BLOCK_SHIFT, grid->width )];
	return row[bx << B2F_BLOCK_SHIFT];
}

typedef struct b2fBlockLiquidsPass
{
	const b2fFluid* f;
	b2fGrid* grid;
	const int* from;
	int bw;
} b2fBlockLiquidsPass;

static void BlockLiquidsTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fBlockLiquidsPass* pass = context;
	const unsigned char* liquids = pass->f->liquid;
	b2fGrid* grid = pass->grid;
	for ( int by = start; by < end; ++by )
	{
		int y0 = by << B2F_BLOCK_SHIFT, y1 = b2MinInt( y0 + B2F_BLOCK_CELLS, grid->height );
		for ( int bx = 0; bx < pass->bw; ++bx )
		{
			b2fLiquidSet holds = 0;
			for ( int y = y0; y < y1; ++y )
			{
				int last, k = BlockRun( grid, bx, y, &last );
				for ( ; k < last; ++k )
				{
					holds |= b2fLiquidBit( liquids[pass->from != NULL ? pass->from[k] : k] );
				}
			}
			grid->blockLiquids.data[by * pass->bw + bx] = holds;
		}
	}
}

void b2fFindBlockLiquids( b2fFluid* f, b2SubStepContext* context, b2fGrid* grid, const int* from )
{
	if ( f->liquidsFiltered == false )
	{
		grid->blockLiquids.count = 0;
		grid->liquids = B2F_ALL_LIQUIDS;
		return;
	}
	int bw = ( grid->width + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT;
	int bh = ( grid->height + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT;
	b2fArray_ResizeGrow( grid->blockLiquids, bw * bh );
	b2fBlockLiquidsPass pass = { f, grid, from, bw };
	b2SubStep_ParallelFor( context, BlockLiquidsTask, bh, b2MaxInt( 1, 16384 / ( bw * B2F_BLOCK_CELLS ) ), &pass );
	grid->liquids = 0;
	for ( int b = 0; b < bw * bh; ++b )
	{
		grid->liquids |= grid->blockLiquids.data[b];
	}
}

// A particle's cell and window in the sleep grid, from where it is. One far enough outside the asleep particles that
// it can reach none of them searches no cells there, nor does one that passes through every asleep liquid near it: the
// blocks looked at go a cell past the window, as the size pass searches once the substep has moved the particles. The
// window never passes the border, which made room for the largest particle any liquid can have; one larger than that,
// which the next sort files again for, finds only those within the border's reach for a substep.
static void FindSleepCell( b2fFluid* f, int i, b2Pos p, float size, int liquid )
{
	const b2fGrid* grid = &f->sleepGrid;
	float s = b2fLatticeSize( size ), reach = s + ( grid->largest > s ? grid->largest : s ) + grid->cell;
	b2fLiquidSet sees = f->liquidSees[liquid];
	if ( ( grid->liquids & sees ) == 0 || p.x < grid->all.minX - reach || p.x > grid->all.maxX + reach ||
		 p.y < grid->all.minY - reach || p.y > grid->all.maxY + reach )
	{
		f->sleepCell[i] = grid->border * grid->width + grid->border;
		f->sleepWindow[i] = -1;
		return;
	}

	int cx, cy;
	f->sleepCell[i] = b2fGridCell( grid, p, &cx, &cy );
	int window = grid->uniformWindow;
	if ( window == 0 )
	{
		int bw = ( grid->width + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT;
		window = GridWindow( grid, ( cy >> B2F_BLOCK_SHIFT ) * bw + ( cx >> B2F_BLOCK_SHIFT ), size );
		window = window < grid->border - 1 ? window : grid->border - 1;
	}
	f->sleepWindow[i] = b2fBlocksHold( grid, cx, cy, window + 1, sees ) ? window : -1;
}

typedef struct b2fReorder
{
	b2fFluid* f;
	int first;
	bool sleepFields;
} b2fReorder;

// Moves each particle of a run to its sorted place. Awake particles take their cells in both grids and, with sizes that
// vary, how many cells around them to search in the grid of awake ones; asleep ones their cells in the sleep grid.
static void ReorderTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fReorder* reorder = context;
	b2fFluid* f = reorder->f;
	bool sleepFields = reorder->sleepFields;
	int active = f->activeCount;
	for ( int k = start; k < end; ++k )
	{
		int i = reorder->first + k;
		int p = f->permutation[i];
#define B2F_REORDER_FIELD( type, name ) f->sorted.name[i] = f->name[p];
		B2F_CORE_FIELDS( B2F_REORDER_FIELD )
		if ( sleepFields )
		{
			B2F_SLEEP_FIELDS( B2F_REORDER_FIELD )
		}
		if ( f->depthsReady )
		{
			B2F_DEPTH_FIELDS( B2F_REORDER_FIELD )
		}
		if ( f->speedMemory != NULL )
		{
			B2F_SPEED_FIELDS( B2F_REORDER_FIELD )
		}
		if ( f->springFormed != NULL )
		{
			B2F_SPRING_FIELDS( B2F_REORDER_FIELD )
		}
		if ( f->shear != NULL )
		{
			B2F_GRAIN_FIELDS( B2F_REORDER_FIELD )
		}
		if ( f->viscousChange != NULL )
		{
			B2F_THICK_FIELDS( B2F_REORDER_FIELD )
		}
#undef B2F_REORDER_FIELD

		if ( i < active )
		{
			f->cell[i] = f->sortCell[p];
			if ( f->grid.uniformWindow == 0 )
			{
				f->window[i] = GridWindow( &f->grid, f->sortBlock[p], f->size[p] );
			}
			if ( f->settledCount > 0 )
			{
				FindSleepCell( f, i, f->pos[p], f->size[p], f->liquid[p] );
			}
		}
		else
		{
			// It holds still where it is, as prediction holds an asleep particle among the awake
			const b2fGrid* grid = &f->sleepGrid;
			f->sorted.prev[i] = f->pos[p];
			f->sleepCell[i] = f->sortCell[p];
			f->sleepWindow[i] = grid->uniformWindow > 0 ? grid->uniformWindow : GridWindow( grid, f->sortBlock[p], f->size[p] );
		}
	}
}

// After a reorder of the run first to last: the sorted arrays hold it, and take the place of the others when the run is
// every particle. Otherwise the run is copied back, so the particles outside it, which the sorted arrays do not hold,
// stay as they are.
static void FinishReorder( b2fFluid* f, int first, int last, bool sleepFields )
{
	if ( first == 0 && last == f->count )
	{
#define B2F_SWAP_FIELD( type, name )                                                                                   \
	{                                                                                                                  \
		type* t = f->name;                                                                                             \
		f->name = f->sorted.name;                                                                                      \
		f->sorted.name = t;                                                                                            \
	}
		B2F_CORE_FIELDS( B2F_SWAP_FIELD )
		if ( sleepFields )
		{
			B2F_SLEEP_FIELDS( B2F_SWAP_FIELD )
		}
		if ( f->depthsReady )
		{
			B2F_DEPTH_FIELDS( B2F_SWAP_FIELD )
		}
		if ( f->speedMemory != NULL )
		{
			B2F_SPEED_FIELDS( B2F_SWAP_FIELD )
		}
		if ( f->springFormed != NULL )
		{
			B2F_SPRING_FIELDS( B2F_SWAP_FIELD )
		}
		if ( f->shear != NULL )
		{
			B2F_GRAIN_FIELDS( B2F_SWAP_FIELD )
		}
		if ( f->viscousChange != NULL )
		{
			B2F_THICK_FIELDS( B2F_SWAP_FIELD )
		}
#undef B2F_SWAP_FIELD
		return;
	}

	size_t n = (size_t)( last - first );
#define B2F_COPY_BACK( type, name ) memcpy( f->name + first, f->sorted.name + first, n * sizeof( type ) );
	B2F_CORE_FIELDS( B2F_COPY_BACK )
	if ( sleepFields )
	{
		B2F_SLEEP_FIELDS( B2F_COPY_BACK )
	}
	if ( f->depthsReady )
	{
		B2F_DEPTH_FIELDS( B2F_COPY_BACK )
	}
	if ( f->speedMemory != NULL )
	{
		B2F_SPEED_FIELDS( B2F_COPY_BACK )
	}
	if ( f->springFormed != NULL )
	{
		B2F_SPRING_FIELDS( B2F_COPY_BACK )
	}
	if ( f->shear != NULL )
	{
		B2F_GRAIN_FIELDS( B2F_COPY_BACK )
	}
	if ( f->viscousChange != NULL )
	{
		B2F_THICK_FIELDS( B2F_COPY_BACK )
	}
#undef B2F_COPY_BACK
}

static void Reorder( b2fFluid* f, b2SubStepContext* context, int first, int last, bool sleepFields )
{
	b2fReorder reorder = { f, first, sleepFields };
	b2SubStep_ParallelFor( context, ReorderTask, last - first, 256, &reorder );
	FinishReorder( f, first, last, sleepFields );
}

bool b2fNeedsFiling( const b2fFluid* f )
{
	return f->gridStale || f->asleepActive > 0 || f->awakeSettled > 0 || f->activeCount + f->settledCount != f->count;
}

// The order filing puts the particles in, awake ones first, in order, and asleep ones after, sorted into the sleep grid,
// takes effect with the next sort of the awake particles, which moves every particle once (b2fSortAwake). Until then
// order lists the awake particles and then the asleep ones, each in the order they still are in, and the sleep grid
// holds the asleep ones by where they will be: particle permutation[k] is to go to k.
void b2fFileAsleep( b2fFluid* f, b2SubStepContext* context )
{
	int n = f->count;
	f->pairsListed = false;
	f->gridStale = false;
	f->asleepActive = 0;
	f->awakeSettled = 0;
	f->shellCount = 0;

	int awake = 0;
	for ( int i = 0; i < n; ++i )
	{
		awake += f->asleep[i] == 0 ? 1 : 0;
	}
	f->asleepCount = n - awake;
	f->activeCount = awake;
	f->settledCount = n - awake;
	f->filedNow = awake < n;
	if ( awake == n )
	{
		// None asleep: they are in order already
		f->filePending = false;
		return;
	}

	// Room for the largest awake particle too, which a ratio lowered at run time leaves larger than its ratio allows
	float room = LargestPossible( f );
	for ( int i = 0, a = 0, k = awake; i < n; ++i )
	{
		if ( f->asleep[i] == 0 )
		{
			float size = f->adaptive ? b2fLatticeSize( f->size[i] ) : 0.0f;
			room = size > room ? size : room;
			f->order[a++] = i;
		}
		else
		{
			f->order[k++] = i;
		}
	}
	BuildGrid( f, context, &f->sleepGrid, f->order, awake, n, room );
	b2fFindBlockLiquids( f, context, &f->sleepGrid, f->permutation );
	f->filePending = true;
}

void b2fSortAwake( b2fFluid* f, b2SubStepContext* context )
{
	int a = f->activeCount, n = f->count;
	bool pending = f->filePending;
	f->filePending = false;
	f->pairsListed = false;
	if ( a == 0 )
	{
		if ( pending )
		{
			Reorder( f, context, 0, n, true );
		}
		return;
	}

	// The border makes room for the asleep particles that search this grid too, the shell
	bool asleep = f->settledCount > 0;
	BuildGrid( f, context, &f->grid, pending ? f->order : NULL, 0, a, asleep ? f->sleepGrid.sizeLargest : 0.0f );
	if ( f->adaptive )
	{
		f->maxRadius = 2.0f * f->grid.largest;
	}
	if ( pending )
	{
		Reorder( f, context, 0, n, true );
	}
	else
	{
		Reorder( f, context, 0, a, f->sleepOn );
	}

	// One grown larger than the sleep grid made room for has the asleep particles filed again with room for it
	if ( asleep )
	{
		f->gridStale = f->gridStale || f->grid.sizeLargest > f->sleepGrid.largest;
	}
}

typedef struct b2fClosingPass
{
	b2fFluid* f;
	int bw, bh;
	float ahead;
} b2fClosingPass;

static void BlockSpeedTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fClosingPass* pass = context;
	b2fFluid* f = pass->f;
	const b2fGrid* grid = &f->grid;
	const float *vx = f->vx, *vy = f->vy;
	for ( int by = start; by < end; ++by )
	{
		int y0 = by << B2F_BLOCK_SHIFT, y1 = b2MinInt( y0 + B2F_BLOCK_CELLS, grid->height );
		for ( int bx = 0; bx < pass->bw; ++bx )
		{
			b2fBlockSpeeds s = { FLT_MAX, -FLT_MAX, FLT_MAX, -FLT_MAX };
			for ( int y = y0; y < y1; ++y )
			{
				int last;
				for ( int i = BlockRun( grid, bx, y, &last ); i < last; ++i )
				{
					s.minX = vx[i] < s.minX ? vx[i] : s.minX;
					s.maxX = vx[i] > s.maxX ? vx[i] : s.maxX;
					s.minY = vy[i] < s.minY ? vy[i] : s.minY;
					s.maxY = vy[i] > s.maxY ? vy[i] : s.maxY;
				}
			}
			f->blockSpeeds.data[by * pass->bw + bx] = s;
		}
	}
}

// How fast something in block a and something in block b, offset blocks from it along an axis, may be closing in on each
// other along it, from the least and greatest velocities there. In the same row or column either may be ahead.
static inline float ClosingSpeed( float minA, float maxA, float minB, float maxB, int offset )
{
	float right = maxA - minB, left = maxB - minA;
	return offset > 0 ? right : ( offset < 0 ? left : ( right > left ? right : left ) );
}

static void ClosingTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fClosingPass* pass = context;
	b2fFluid* f = pass->f;
	const b2fGrid* grid = &f->grid;
	const b2fBlockSpeeds* speeds = f->blockSpeeds.data;
	int bw = pass->bw, bh = pass->bh;
	float blockLength = B2F_BLOCK_CELLS * grid->cell, slack = B2F_CLOSING_SLACK * f->radius;
	// A substep leaves no particle moving more than half the interaction radius a substep (ApplyTask), so two close in on
	// each other by at most the radius. The caller may have set one going faster, which counts as that.
	float reach = 2.0f * grid->sizeLargest, limit = pass->ahead / f->h * f->radius;
	int far = 1 + (int)( ( reach + limit ) / blockLength );
	for ( int by = start; by < end; ++by )
	{
		int y0 = by << B2F_BLOCK_SHIFT, y1 = b2MinInt( y0 + B2F_BLOCK_CELLS, grid->height );
		for ( int bx = 0; bx < bw; ++bx )
		{
			b2fBlockSpeeds s = speeds[by * bw + bx];
			if ( s.minX > s.maxX )
			{
				continue;
			}
			float most = 0.0f;
			for ( int oy = b2MaxInt( -far, -by ); oy <= b2MinInt( far, bh - 1 - by ); ++oy )
			{
				for ( int ox = b2MaxInt( -far, -bx ); ox <= b2MinInt( far, bw - 1 - bx ); ++ox )
				{
					b2fBlockSpeeds o = speeds[( by + oy ) * bw + bx + ox];
					if ( o.minX > o.maxX )
					{
						continue;
					}
					float x = pass->ahead * ClosingSpeed( s.minX, s.maxX, o.minX, o.maxX, ox );
					float y = pass->ahead * ClosingSpeed( s.minY, s.maxY, o.minY, o.maxY, oy );
					// Blocks further apart than they close in and reach do not meet
					bool meet = (float)( b2AbsInt( ox ) - 1 ) * blockLength < reach + x &&
								(float)( b2AbsInt( oy ) - 1 ) * blockLength < reach + y;
					float larger = x > y ? x : y;
					most = meet && larger > most ? larger : most;
				}
			}
			most = most < limit ? most : limit;
			int cells = most > slack ? (int)ceilf( ( most - slack ) / grid->cell ) : 0;
			for ( int y = y0; y < y1; ++y )
			{
				int last;
				for ( int i = BlockRun( grid, bx, y, &last ); i < last; ++i )
				{
					f->closingCells.data[i] = cells;
				}
			}
		}
	}
}

// A particle's window holds those within its reach now, and little more. Two that close in on each other fast may start
// outside each other's windows, and be deep in each other by the next search: two blocks of liquid that met at 15 m/s
// each came apart with half as much energy again as with a search every substep. So where the velocities in the blocks
// around a particle's let any close in by more than B2F_CLOSING_SLACK, it searches as many cells further.
void b2fFindClosing( b2fFluid* f, b2SubStepContext* context, float ahead )
{
	f->closing = false;
	if ( ahead == 0.0f || f->activeCount == 0 )
	{
		return;
	}

	const b2fGrid* grid = &f->grid;
	b2fClosingPass pass = {
		.f = f,
		.bw = ( grid->width + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT,
		.bh = ( grid->height + B2F_BLOCK_CELLS - 1 ) >> B2F_BLOCK_SHIFT,
		.ahead = ahead,
	};
	int blocks = pass.bw * pass.bh;
	b2fArray_ResizeGrow( f->blockSpeeds, blocks );
	int range = f->world->workerCount > 1 ? 4 : pass.bh;
	b2SubStep_ParallelFor( context, BlockSpeedTask, pass.bh, range, &pass );
	b2fBlockSpeeds all = { FLT_MAX, -FLT_MAX, FLT_MAX, -FLT_MAX };
	for ( int b = 0; b < blocks; ++b )
	{
		b2fBlockSpeeds s = f->blockSpeeds.data[b];
		all.minX = s.minX < all.minX ? s.minX : all.minX;
		all.maxX = s.maxX > all.maxX ? s.maxX : all.maxX;
		all.minY = s.minY < all.minY ? s.minY : all.minY;
		all.maxY = s.maxY > all.maxY ? s.maxY : all.maxY;
	}
	float x = all.maxX - all.minX, y = all.maxY - all.minY;
	if ( ahead * ( x > y ? x : y ) <= B2F_CLOSING_SLACK * f->radius )
	{
		return;
	}
	f->closing = true;
	b2fArray_ResizeGrow( f->closingCells, f->activeCount );
	b2SubStep_ParallelFor( context, ClosingTask, pass.bh, range, &pass );
}

static void SleepCellTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	for ( int i = start; i < end; ++i )
	{
		FindSleepCell( f, i, f->pos[i], f->size[i], f->liquid[i] );
	}
}

void b2fFindSleepCells( b2fFluid* f, b2SubStepContext* context )
{
	if ( f->settledCount > 0 )
	{
		b2SubStep_ParallelFor( context, SleepCellTask, f->activeCount, 256, f );
	}
}

void b2fSortParticles( b2fFluid* f, b2SubStepContext* context )
{
	b2fCountAsleep( f );
	if ( b2fNeedsFiling( f ) )
	{
		b2fFileAsleep( f, context );
	}
	b2fSortAwake( f, context );
}
