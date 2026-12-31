// SPDX-License-Identifier: MIT
// The liquids' surface, to draw them as filled shapes: triangles and outlines, without a shader.
//
// Each particle is a soft blob, added up over a grid of corners fixed in the world, as the metaballs of Blinn 1982, with
// a kernel that ends; liquid is where the sum is over a threshold, cut along the grid's cells with marching squares
// (Lorensen and Cline 1987, in the plane). Where liquids meet, each corner goes to the liquid with the most there, and
// the cut between two corners is put where the two liquids' sums are equal, so both sides share it exactly. A cell with
// three kinds at its corners, air counted as one, is cut from a point in its middle, so nothing is left open or covered twice.
//
// The grid is worked out a strip of B2F_SURFACE_BLOCK rows at a time, holding only the blocks along x that liquid
// reaches, so memory goes by the liquid's width, not by how far its drops have flown. The corners between two strips are
// worked out in both, with the same sums in the same order, so they come out the same and the outlines join.
#include "fluid_internal.h"

#include "container.h"
#include "core.h"
#include "physics_world.h"

#include "box2d/fluidfun.h"

#include <float.h>
#include <math.h>
#include <string.h>

// Liquid further than this many cells from the origin is left out: a float cannot place a corner there to a
// sixteenth of a cell
#define B2F_SURFACE_FAR ( 1 << 20 )
// The smallest cell, as a share of particleSpacing
#define B2F_SURFACE_FINEST ( 1.0f / 16.0f )

// A point of an outline and the one after it, with the liquid on the left
typedef struct b2fSurfacePoint
{
	b2Vec2 point;
	int next;
} b2fSurfacePoint;

// Where the side of a cell is cut, and the outline points there of the liquids at its lower and its higher corner
typedef struct b2fSurfaceCut
{
	b2Vec2 point;
	int below, above;
} b2fSurfaceCut;

b2DeclareArray( b2fBlob );
b2DeclareArray( b2fSurfacePoint );
b2DeclareArray( b2fSurfaceCut );
b2DeclareArray( b2Vec2 );
b2DeclareArray( b2FluidSurfacePart );
b2DeclareArray( b2FluidSurfaceLoop );

typedef struct b2fSurface
{
	// What the caller gets
	b2Array( b2FluidSurfacePart ) parts;
	b2Array( b2Vec2 ) vertices;
	b2Array( b2FluidSurfaceLoop ) loops;
	b2Array( b2Vec2 ) points;

	// Each liquid's triangles and outline points as the strips find them
	b2Array( b2Vec2 ) triangles[B2F_MAX_LIQUIDS];
	b2Array( b2fSurfacePoint ) outlines[B2F_MAX_LIQUIDS];

	b2Array( b2fBlob ) blobs;
	// The blobs in each strip, in the particles' order, and where each strip's start
	b2Array( int ) stripStart;
	b2Array( int ) stripList;
	// This strip's and the last one's: where each block along x is in the rows, or -1, and the cuts along the shared row
	b2Array( int ) columns[2];
	b2Array( b2fSurfaceCut ) cuts[2];
	b2Array( b2fFloat ) planes;
	b2Array( b2fFloat ) cornerX;
	b2Array( int ) labels;
} b2fSurface;

// What the strips share
typedef struct b2fSurfaceBuild
{
	b2fSurface* s;
	double cell, offsetX, offsetY;	 // corner (0, 0) from the caller's origin
	float threshold;
	bool triangles, outlines;
	int columns, stride;	 // corners in a row, and from one row to the next
	size_t planeSize;
	int planeCount;
	int liquidOf[B2F_MAX_LIQUIDS];	 // of each plane
	float* planes;
	const float* total;	 // of all planes
} b2fSurfaceBuild;

b2FluidSurfaceDef b2DefaultFluidSurfaceDef( void )
{
	b2FluidSurfaceDef def = { 0 };
	def.view = ( b2AABB ){ { -FLT_MAX, -FLT_MAX }, { FLT_MAX, FLT_MAX } };
	def.threshold = 0.35f;
	def.triangles = true;
	def.outlines = true;
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

void b2fFreeSurface( b2fFluid* f )
{
	b2fSurface* s = f->surface;
	if ( s == NULL )
	{
		return;
	}
	b2Array_Destroy( s->parts );
	b2Array_Destroy( s->vertices );
	b2Array_Destroy( s->loops );
	b2Array_Destroy( s->points );
	for ( int i = 0; i < B2F_MAX_LIQUIDS; ++i )
	{
		b2Array_Destroy( s->triangles[i] );
		b2Array_Destroy( s->outlines[i] );
	}
	b2Array_Destroy( s->blobs );
	b2Array_Destroy( s->stripStart );
	b2Array_Destroy( s->stripList );
	for ( int i = 0; i < 2; ++i )
	{
		b2Array_Destroy( s->columns[i] );
		b2Array_Destroy( s->cuts[i] );
	}
	b2Array_Destroy( s->planes );
	b2Array_Destroy( s->cornerX );
	b2Array_Destroy( s->labels );
	b2Free( s, sizeof( b2fSurface ) );
	f->surface = NULL;
}

// For numbers within twice B2F_SURFACE_FAR, without floor, which is a call where there is no instruction for it
static inline int FloorToInt( double v )
{
	return (int)( v + 2.0 * B2F_SURFACE_FAR ) - 2 * B2F_SURFACE_FAR;
}

// The sizes a typical particle is rounded to: steps of the square root of two from particleSpacing up, so that liquid of
// one size has the cells it asks for, and the grid stays put while a median drifts within a step
#define B2F_SURFACE_STEPS 32
static inline float StepSize( int step )
{
	return (float)( 1 << ( step >> 1 ) ) * ( ( step & 1 ) != 0 ? 1.41421356f : 1.0f );
}
static inline int NearestStep( float size )
{
	// Twice the logarithm of the size to base two, rounded, is the exponent of its square times the square root of two
	float v = 1.41421356f * size * size;
	uint32_t bits;
	memcpy( &bits, &v, sizeof( bits ) );
	return b2ClampInt( (int)( bits >> 23 ) - 127, 0, B2F_SURFACE_STEPS - 1 );
}

// The cell for b2FluidSurfaceDef::cellsPerParticle: from the median size of the particles in the view, rounded to a step,
// or the last one again while the median is within B2F_SURFACE_HOLD of what it was for. A step's edge is 1.19 from its
// middle, so the median has to go a tenth past it, and as far back again, for the cell to change twice.
#define B2F_SURFACE_HOLD 1.3f
static float FitCell( const b2fFluid* f, const b2FluidSurfaceDef* def, b2fLiquidSet liquids )
{
	const float spacing = f->def.particleSpacing, inverse = 1.0f / spacing;
	// What the last cell was for, if it was a step's. One made with another setting does not count.
	float last = def->lastCellSize * def->cellsPerParticle * inverse;
	last = last > 0.5f && last < FLT_MAX && fabsf( last - StepSize( NearestStep( last ) ) ) < 1e-3f * last ? last : 0.0f;
	const float low = last / B2F_SURFACE_HOLD, high = last * B2F_SURFACE_HOLD;

	const double lowX = (double)def->origin.x + (double)def->view.lowerBound.x, highX = (double)def->origin.x + (double)def->view.upperBound.x;
	const double lowY = (double)def->origin.y + (double)def->view.lowerBound.y, highY = (double)def->origin.y + (double)def->view.upperBound.y;
	int counts[B2F_SURFACE_STEPS] = { 0 }, total = 0, under = 0, over = 0;
	for ( int i = 0; i < f->count; ++i )
	{
		float size = b2fDrawnSize( f, i );
		double x = (double)f->pos[i].x, y = (double)f->pos[i].y, reach = (double)( B2F_BLOB_REACH * size );
		if ( ( liquids >> f->liquid[i] & 1u ) == 0 || size <= 0.0f || x + reach <= lowX || x - reach >= highX || y + reach <= lowY || y - reach >= highY )
		{
			continue;
		}
		size *= inverse;
		counts[NearestStep( size )] += 1;
		under += size < low ? 1 : 0;
		over += size > high ? 1 : 0;
		total += 1;
	}
	if ( last > 0.0f && 2 * under <= total && 2 * over <= total )
	{
		return def->lastCellSize;
	}
	int step = 0;
	// Without any particles it stays at the finest
	for ( int below = counts[0]; 2 * below < total; below += counts[step] )
	{
		step += 1;
	}
	return StepSize( step ) * spacing / def->cellsPerParticle;
}

typedef struct b2fSurfaceBounds
{
	int minX, minY, maxX, maxY;
} b2fSurfaceBounds;

// Lists the particles to draw as blobs on the grid, whose corner (0, 0) is base cells from the world's. Returns the
// bounds of their corners.
static b2fSurfaceBounds MakeBlobs( const b2fFluid* f, b2fSurface* s, const b2FluidSurfaceDef* def, b2fLiquidSet liquids,
								   double cell, double baseX, double baseY )
{
	b2fSurfaceBounds bounds = { INT_MAX, INT_MAX, INT_MIN, INT_MIN };
	const double inverse = 1.0 / cell, most = (double)B2F_SURFACE_FAR;
	// The view in cells of the grid, a cell more each way, so that the cells across its edge are right
	double originX = (double)def->origin.x * inverse - baseX, originY = (double)def->origin.y * inverse - baseY;
	double lowX = originX + (double)def->view.lowerBound.x * inverse - 1.0, highX = originX + (double)def->view.upperBound.x * inverse + 1.0;
	double lowY = originY + (double)def->view.lowerBound.y * inverse - 1.0, highY = originY + (double)def->view.upperBound.y * inverse + 1.0;
	lowX = lowX > -most ? lowX : -most;
	lowY = lowY > -most ? lowY : -most;
	highX = highX < most ? highX : most;
	highY = highY < most ? highY : most;

	b2fArray_ResizeGrow( s->blobs, f->count );
	int count = 0;
	for ( int i = 0; i < f->count; ++i )
	{
		int l = f->liquid[i];
		if ( ( liquids >> l & 1u ) == 0 )
		{
			continue;
		}
		double x = (double)f->pos[i].x * inverse - baseX, y = (double)f->pos[i].y * inverse - baseY;
		double reach = (double)( B2F_BLOB_REACH * b2fDrawnSize( f, i ) ) * inverse;
		// Written so that a position that is not a number is left out too
		if ( ( reach > 0.0 && x + reach > lowX && x - reach < highX && y + reach > lowY && y - reach < highY && fabs( x ) + reach < most &&
			   fabs( y ) + reach < most ) == false )
		{
			continue;
		}

		// The corners within reach, with the ones on its edge left out where they come out whole. One so small that it falls
		// between them adds to none.
		int x0 = FloorToInt( x - reach ) + 1, x1 = FloorToInt( x + reach ), y0 = FloorToInt( y - reach ) + 1, y1 = FloorToInt( y + reach );
		if ( x0 > x1 || y0 > y1 )
		{
			continue;
		}
		s->blobs.data[count++] = ( b2fBlob ){
			.column = x0,
			.row = y0,
			.columns = x1 - x0 + 1,
			.rows = y1 - y0 + 1,
			.x = (float)( (double)x0 - x ),
			.y = (float)( (double)y0 - y ),
			.inverse = (float)( 1.0 / ( reach * reach ) ),
			.liquid = l,
		};
		// The liquid's edge is at most one corner out from these
		bounds.minX = x0 - 1 < bounds.minX ? x0 - 1 : bounds.minX;
		bounds.minY = y0 - 1 < bounds.minY ? y0 - 1 : bounds.minY;
		bounds.maxX = x1 + 1 > bounds.maxX ? x1 + 1 : bounds.maxX;
		bounds.maxY = y1 + 1 > bounds.maxY ? y1 + 1 : bounds.maxY;
	}
	s->blobs.count = count;
	return bounds;
}

// The first and the last strip with a corner that a blob reaches. A strip's last row of corners is the next one's first.
static inline int FirstStrip( const b2fBlob* blob )
{
	return ( blob->row - 1 ) >> B2F_SURFACE_SHIFT;
}
static inline int LastStrip( const b2fBlob* blob )
{
	return ( blob->row + blob->rows - 1 ) >> B2F_SURFACE_SHIFT;
}

// Files the blobs by strip, each in every strip with a corner it reaches, in the particles' order
static void FileStrips( b2fSurface* s, int firstStrip, int stripCount )
{
	b2fArray_ResizeGrow( s->stripStart, stripCount + 2 );
	int* start = s->stripStart.data;
	memset( start, 0, (size_t)( stripCount + 2 ) * sizeof( int ) );
	int blobCount = s->blobs.count;
	const b2fBlob* blobs = s->blobs.data;
	// Counted two places on, so that filling moves each strip's start to its place
	for ( int i = 0; i < blobCount; ++i )
	{
		int last = LastStrip( blobs + i );
		for ( int k = FirstStrip( blobs + i ); k <= last; ++k )
		{
			start[k - firstStrip + 2] += 1;
		}
	}
	for ( int k = 2; k < stripCount + 2; ++k )
	{
		start[k] += start[k - 1];
	}
	b2fArray_ResizeGrow( s->stripList, start[stripCount + 1] );
	for ( int i = 0; i < blobCount; ++i )
	{
		int last = LastStrip( blobs + i );
		for ( int k = FirstStrip( blobs + i ); k <= last; ++k )
		{
			s->stripList.data[start[k - firstStrip + 1]++] = i;
		}
	}
}

static inline void PushTriangle( b2fSurface* s, int liquid, b2Vec2 a, b2Vec2 b, b2Vec2 c )
{
	// The row made room (ReserveRow)
	b2Vec2* v = s->triangles[liquid].data + s->triangles[liquid].count;
	v[0] = a;
	v[1] = b;
	v[2] = c;
	s->triangles[liquid].count += 3;
}

static inline int PushPoint( b2fSurface* s, int liquid, b2Vec2 point )
{
	int index = s->outlines[liquid].count++;
	s->outlines[liquid].data[index] = ( b2fSurfacePoint ){ point, -1 };
	return index;
}

static inline void Link( b2fSurface* s, int liquid, int from, int to )
{
	if ( from >= 0 && to >= 0 )
	{
		s->outlines[liquid].data[from].next = to;
	}
}

// Room for the most a row of cells can add: 8 triangles a cell, and an outline point on its upper and its right side and up
// to 4 in its middle
static void ReserveRow( const b2fSurfaceBuild* b )
{
	b2fSurface* s = b->s;
	for ( int p = 0; p < b->planeCount; ++p )
	{
		int liquid = b->liquidOf[p];
		if ( b->triangles )
		{
			b2Array_Grow( s->triangles[liquid], s->triangles[liquid].count + 24 * b->columns );
		}
		if ( b->outlines )
		{
			b2Array_Grow( s->outlines[liquid], s->outlines[liquid].count + 6 * b->columns );
		}
	}
}

// How much more there is of label a than of label b at a corner. Labels are planes counted from 1, and 0 is air, which
// has the threshold where a liquid has the sum of all of them.
static inline float Lead( const b2fSurfaceBuild* b, int a, int other, size_t corner )
{
	if ( other == 0 )
	{
		return b->total[corner] - b->threshold;
	}
	if ( a == 0 )
	{
		return b->threshold - b->total[corner];
	}
	return b->planes[(size_t)( a - 1 ) * b->planeSize + corner] - b->planes[(size_t)( other - 1 ) * b->planeSize + corner];
}

// Cuts the side from the corner low, of label a, at p, to the corner high, of label c, at q
static inline b2fSurfaceCut MakeCut( const b2fSurfaceBuild* b, size_t low, size_t high, int a, int c, b2Vec2 p, b2Vec2 q )
{
	float atLow = Lead( b, a, c, low ), atHigh = Lead( b, c, a, high );
	float sum = atLow + atHigh, t = sum > 0.0f ? atLow / sum : 0.5f;
	b2fSurfaceCut cut = { { p.x + t * ( q.x - p.x ), p.y + t * ( q.y - p.y ) }, -1, -1 };
	if ( b->outlines )
	{
		cut.below = a > 0 ? PushPoint( b->s, b->liquidOf[a - 1], cut.point ) : -1;
		cut.above = c > 0 ? PushPoint( b->s, b->liquidOf[c - 1], cut.point ) : -1;
	}
	return cut;
}

// A cell's corners and sides go counter-clockwise from its lower left: side k is from corner k to corner k + 1. Sides 0
// and 1 run up their axis, 2 and 3 down it, so there the corner the side starts at is the cut's higher one.
static inline int CutStart( const b2fSurfaceCut* cut, int side )
{
	return side < 2 ? cut->below : cut->above;
}
static inline int CutEnd( const b2fSurfaceCut* cut, int side )
{
	return side < 2 ? cut->above : cut->below;
}

static void AddCell( const b2fSurfaceBuild* b, const int labels[4], const size_t corners[4], const b2Vec2 at[4],
					 const b2fSurfaceCut* const cuts[4] )
{
	b2fSurface* s = b->s;
	int first = labels[0], second = -1, sides = 0;
	bool two = true;
	for ( int k = 0; k < 4; ++k )
	{
		sides += labels[k] != labels[( k + 1 ) & 3] ? 1 : 0;
		if ( labels[k] != first && labels[k] != second )
		{
			two = second < 0;
			second = second < 0 ? labels[k] : second;
			if ( two == false )
			{
				break;
			}
		}
	}

	if ( two && sides == 2 )
	{
		// One line across the cell, with a run of corners on each side. The run after side e ends at side x.
		int e = labels[0] != labels[1] ? 0 : labels[1] != labels[2] ? 1 : 2;
		int x = labels[3] != labels[0] ? 3 : labels[2] != labels[3] ? 2 : 1;
		for ( int half = 0; half < 2; ++half )
		{
			int in = half == 0 ? e : x, out = half == 0 ? x : e;
			int label = labels[( in + 1 ) & 3];
			if ( label == 0 )
			{
				continue;
			}
			int liquid = b->liquidOf[label - 1];
			if ( b->triangles )
			{
				b2Vec2 from = cuts[in]->point, previous = at[( in + 1 ) & 3];
				for ( int k = ( in + 1 ) & 3; k != out; )
				{
					k = ( k + 1 ) & 3;
					PushTriangle( s, liquid, from, previous, at[k] );
					previous = at[k];
				}
				PushTriangle( s, liquid, from, previous, cuts[out]->point );
			}
			Link( s, liquid, CutStart( cuts[out], out ), CutEnd( cuts[in], in ) );
		}
		return;
	}

	if ( two )
	{
		// Each kind at two opposite corners: the one with the lead over the cell's four corners is joined through the middle
		float lead = 0.0f;
		for ( int k = 0; k < 4; ++k )
		{
			lead += Lead( b, first, second, corners[k] );
		}
		int joined = lead > 0.0f ? 0 : 1;
		for ( int k = 0; k < 4; ++k )
		{
			int label = labels[k], before = ( k + 3 ) & 3;
			if ( label == 0 )
			{
				continue;
			}
			int liquid = b->liquidOf[label - 1];
			if ( b->triangles )
			{
				PushTriangle( s, liquid, at[k], cuts[k]->point, cuts[before]->point );
			}
			if ( ( k & 1 ) != joined )
			{
				Link( s, liquid, CutStart( cuts[k], k ), CutEnd( cuts[before], before ) );
				continue;
			}
			// To the cut the opposite corner's piece starts at
			int across = ( k + 1 ) & 3;
			Link( s, liquid, CutStart( cuts[k], k ), CutEnd( cuts[across], across ) );
			if ( b->triangles && k < 2 )
			{
				PushTriangle( s, liquid, cuts[before]->point, cuts[k]->point, cuts[across]->point );
				PushTriangle( s, liquid, cuts[before]->point, cuts[across]->point, cuts[( k + 2 ) & 3]->point );
			}
		}
		return;
	}

	// Three kinds or four, cut from the middle of the cuts
	b2Vec2 middle = { 0.0f, 0.0f };
	sides = 0;
	for ( int k = 0; k < 4; ++k )
	{
		if ( labels[k] != labels[( k + 1 ) & 3] )
		{
			middle = b2Add( middle, cuts[k]->point );
			sides += 1;
		}
	}
	middle = b2MulSV( 1.0f / (float)sides, middle );
	for ( int k = 0; k < 4; ++k )
	{
		int next = ( k + 1 ) & 3, a = labels[k], c = labels[next];
		bool cut = a != c;
		if ( b->triangles && a > 0 )
		{
			PushTriangle( s, b->liquidOf[a - 1], middle, at[k], cut ? cuts[k]->point : at[next] );
		}
		if ( b->triangles && cut && c > 0 )
		{
			PushTriangle( s, b->liquidOf[c - 1], middle, cuts[k]->point, at[next] );
		}
		if ( b->outlines && cut && c > 0 )
		{
			// The run of corners that starts after this side, to the side it ends at, and back through the middle
			int out = next;
			while ( labels[out] == labels[( out + 1 ) & 3] )
			{
				out = ( out + 1 ) & 3;
			}
			int liquid = b->liquidOf[c - 1];
			int point = PushPoint( s, liquid, middle );
			Link( s, liquid, CutStart( cuts[out], out ), point );
			Link( s, liquid, point, CutEnd( cuts[k], k ) );
		}
	}
}

// Eight labels a word, to pass over eight cells of one kind at once
static inline uint64_t LoadLabels( const uint8_t* labels )
{
	uint64_t word;
	memcpy( &word, labels, sizeof( word ) );
	return word;
}

// A row of cells: the corners of rows r and r + 1. low holds the cuts along row r, and high gets those along row r + 1.
static void AddRow( const b2fSurfaceBuild* b, const uint8_t* labels, int firstRow, int r, const b2fSurfaceCut* low, b2fSurfaceCut* high )
{
	ReserveRow( b );
	b2fSurface* s = b->s;
	const uint8_t *below = labels + (size_t)r * b->stride, *above = below + b->stride;
	const size_t row = (size_t)r * b->stride, rowAbove = row + b->stride;
	const float* xs = s->cornerX.data;
	float y0 = (float)( b->offsetY + (double)( firstRow + r ) * b->cell ), y1 = (float)( b->offsetY + (double)( firstRow + r + 1 ) * b->cell );
	b2fSurfaceCut left = { { 0.0f, 0.0f }, -1, -1 }, right = left;
	int run = -1;
	for ( int x = 0; x < b->columns - 1; )
	{
		int l0 = below[x], l1 = below[x + 1], l2 = above[x + 1], l3 = above[x];
		if ( l0 == l1 && l0 == l2 && l0 == l3 )
		{
			// All of one kind, as are most: rectangles for runs of them
			run = l0 > 0 && run < 0 ? x : run;
			uint64_t word = LoadLabels( below + x );
			x += word == LoadLabels( above + x ) && word == LoadLabels( below + x + 1 ) && word == LoadLabels( above + x + 1 ) ? 8 : 1;
			x = x < b->columns - 1 ? x : b->columns - 1;
			continue;
		}

		if ( run >= 0 )
		{
			if ( b->triangles )
			{
				int liquid = b->liquidOf[l0 - 1];
				b2Vec2 p0 = { xs[run], y0 }, p1 = { xs[x], y0 }, p2 = { xs[x], y1 }, p3 = { xs[run], y1 };
				PushTriangle( s, liquid, p0, p1, p2 );
				PushTriangle( s, liquid, p0, p2, p3 );
			}
			run = -1;
		}

		const int kinds[4] = { l0, l1, l2, l3 };
		const size_t corners[4] = { row + x, row + x + 1, rowAbove + x + 1, rowAbove + x };
		const b2Vec2 at[4] = { { xs[x], y0 }, { xs[x + 1], y0 }, { xs[x + 1], y1 }, { xs[x], y1 } };
		if ( l1 != l2 )
		{
			right = MakeCut( b, corners[1], corners[2], l1, l2, at[1], at[2] );
		}
		if ( l3 != l2 )
		{
			high[x] = MakeCut( b, corners[3], corners[2], l3, l2, at[3], at[2] );
		}
		const b2fSurfaceCut* const cuts[4] = { low + x, &right, high + x, &left };
		AddCell( b, kinds, corners, at, cuts );
		left = right;
		x += 1;
	}
	// The last corner of a row is out of every blob's reach, so no run gets to it
	B2_ASSERT( run < 0 );
}

// Which liquid each corner of the strip belongs to
static void LabelCorners( b2fSurfaceBuild* b, uint8_t* labels )
{
	const size_t size = b->planeSize;
	const float threshold = b->threshold;
	const float* plane = b->planes;
	if ( b->planeCount == 1 )
	{
		b->total = plane;
		for ( size_t i = 0; i < size; ++i )
		{
			labels[i] = plane[i] >= threshold ? 1 : 0;
		}
		return;
	}

	float *total = b->planes + (size_t)b->planeCount * size, *most = total + size;
	memcpy( total, plane, size * sizeof( float ) );
	memcpy( most, plane, size * sizeof( float ) );
	memset( labels, 1, size );
	for ( int p = 1; p < b->planeCount; ++p )
	{
		plane += size;
		const uint8_t label = (uint8_t)( p + 1 );
		for ( size_t i = 0; i < size; ++i )
		{
			float v = plane[i], m = most[i];
			total[i] += v;
			labels[i] = v > m ? label : labels[i];
			most[i] = v > m ? v : m;
		}
	}
	for ( size_t i = 0; i < size; ++i )
	{
		labels[i] = total[i] >= threshold ? labels[i] : 0;
	}
	b->total = total;
}

// Works out strip k and adds its triangles and outline points. follows says that the strip under it was worked out just
// before, and has left its last row of cuts in cuts[0].
static void AddStrip( const b2fFluid* f, b2fSurfaceBuild* b, int k, int firstStrip, int firstBlock, int blockCount, bool follows )
{
	b2fSurface* s = b->s;
	const int* list = s->stripList.data + s->stripStart.data[k - firstStrip];
	int count = s->stripStart.data[k - firstStrip + 1] - s->stripStart.data[k - firstStrip];

	// The blocks along x and the liquids in it, with the corners on each side of a blob, which its edge is cut to
	int* columnOf = s->columns[k & 1].data;
	const int* columnBefore = s->columns[( k & 1 ) ^ 1].data;
	b2fLiquidSet liquids = 0;
	for ( int i = 0; i < blockCount; ++i )
	{
		columnOf[i] = -1;
	}
	for ( int i = 0; i < count; ++i )
	{
		const b2fBlob* blob = s->blobs.data + list[i];
		int last = ( ( blob->column + blob->columns ) >> B2F_SURFACE_SHIFT ) - firstBlock;
		for ( int c = ( ( blob->column - 1 ) >> B2F_SURFACE_SHIFT ) - firstBlock; c <= last; ++c )
		{
			columnOf[c] = 0;
		}
		liquids |= b2fLiquidBit( blob->liquid );
	}
	int columns = 0;
	for ( int i = 0; i < blockCount; ++i )
	{
		if ( columnOf[i] >= 0 )
		{
			columnOf[i] = columns;
			columns += B2F_SURFACE_BLOCK;
		}
	}
	int planeOf[B2F_MAX_LIQUIDS];
	b->planeCount = 0;
	for ( int l = 0; l < B2F_MAX_LIQUIDS; ++l )
	{
		if ( ( liquids >> l & 1u ) != 0 )
		{
			planeOf[l] = b->planeCount;
			b->liquidOf[b->planeCount++] = l;
		}
	}

	// Eight more corners a row, always air: the wide loops write zeros past the last block, and AddRow reads eight labels at
	// once
	b->columns = columns;
	b->stride = columns + 8;
	b->planeSize = (size_t)b->stride * ( B2F_SURFACE_BLOCK + 1 );
	// With several liquids, two more planes: the sum of all of them and the most of any
	int planes = b->planeCount > 1 ? b->planeCount + 2 : 1;
	b2fArray_ResizeGrow( s->planes, planes * (int)b->planeSize );
	b2fArray_ResizeGrow( s->labels, (int)( ( b->planeSize + 3 ) / sizeof( int ) ) + 1 );
	b2fArray_ResizeGrow( s->cornerX, columns );
	b2fArray_ResizeGrow( s->cuts[0], columns );
	b2fArray_ResizeGrow( s->cuts[1], columns );
	b->planes = s->planes.data;
	memset( s->planes.data, 0, (size_t)b->planeCount * b->planeSize * sizeof( float ) );

	b2fSurfaceStrip strip = {
		.firstRow = k * B2F_SURFACE_BLOCK,
		.firstBlock = firstBlock,
		.stride = b->stride,
		.planeSize = b->planeSize,
		.columnOf = columnOf,
		.planeOf = planeOf,
		.planes = s->planes.data,
	};
#if defined( B2_SIMD_HAS_WIDTH_8 )
	if ( f->world->simdWidth == 8 )
	{
		b2fAddBlobsW8( s->blobs.data, list, count, &strip );
	}
	else
#endif
	{
		b2fAddBlobsW4( s->blobs.data, list, count, &strip );
	}
	B2_UNUSED( f );

	uint8_t* labels = (uint8_t*)s->labels.data;
	LabelCorners( b, labels );

	for ( int i = 0; i < blockCount; ++i )
	{
		int c = columnOf[i];
		if ( c < 0 )
		{
			continue;
		}
		for ( int j = 0; j < B2F_SURFACE_BLOCK; ++j )
		{
			s->cornerX.data[c + j] = (float)( b->offsetX + (double)( ( firstBlock + i ) * B2F_SURFACE_BLOCK + j ) * b->cell );
		}
		// The cuts along the row it shares with the strip under it. A block that one did not have has none there.
		if ( follows && columnBefore[i] >= 0 )
		{
			memcpy( s->cuts[1].data + c, s->cuts[0].data + columnBefore[i], B2F_SURFACE_BLOCK * sizeof( b2fSurfaceCut ) );
		}
	}
	b2Array( b2fSurfaceCut ) shared = s->cuts[1];
	s->cuts[1] = s->cuts[0];
	s->cuts[0] = shared;
	for ( int r = 0; r < B2F_SURFACE_BLOCK; ++r )
	{
		AddRow( b, labels, strip.firstRow, r, s->cuts[r & 1].data, s->cuts[( r & 1 ) ^ 1].data );
	}
}

// Joins the outline points of a liquid into loops
static void AddLoops( b2fSurface* s, int liquid )
{
	b2fSurfacePoint* from = s->outlines[liquid].data;
	int count = s->outlines[liquid].count;
	b2Array_Grow( s->points, s->points.count + count );
	for ( int i = 0; i < count; ++i )
	{
		if ( from[i].next < 0 )
		{
			// Already in a loop
			continue;
		}
		b2FluidSurfaceLoop loop = { s->points.count, 0 };
		for ( int k = i; from[k].next >= 0; )
		{
			int next = from[k].next;
			s->points.data[s->points.count++] = from[k].point;
			from[k].next = -1;
			k = next;
		}
		loop.pointCount = s->points.count - loop.firstPoint;
		b2Array_Push( s->loops, loop );
	}
}

b2FluidSurface b2Fluid_BuildSurface( b2FluidId fluidId, const b2FluidSurfaceDef* def )
{
	const b2FluidSurface empty = { 0 };
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( b2IsValidAABB( def->view ), empty );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->cellSize ) && def->cellSize >= 0.0f, empty );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->cellsPerParticle ) && def->cellsPerParticle >= 0.0f, empty );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->lastCellSize ) && def->lastCellSize >= 0.0f, empty );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->threshold ) && def->threshold > 0.0f, empty );
	b2fFluid* f = b2fGetFluid( fluidId );
	b2fLiquidSet liquids;
	if ( b2fLiquidMask( f, def->liquids, def->liquidCount, &liquids ) == false )
	{
		return empty;
	}

	if ( f->surface == NULL )
	{
		f->surface = b2AllocZero( sizeof( b2fSurface ) );
	}
	b2fSurface* s = f->surface;
	b2Array_Clear( s->parts );
	b2Array_Clear( s->vertices );
	b2Array_Clear( s->loops );
	b2Array_Clear( s->points );
	for ( int l = 0; l < B2F_MAX_LIQUIDS; ++l )
	{
		b2Array_Clear( s->triangles[l] );
		b2Array_Clear( s->outlines[l] );
	}

	float finest = B2F_SURFACE_FINEST * f->def.particleSpacing;
	float cellSize = def->cellSize;
	if ( cellSize == 0.0f )
	{
		cellSize = def->cellsPerParticle > 0.0f ? FitCell( f, def, liquids ) : 0.5f * f->def.particleSpacing;
	}
	cellSize = cellSize > finest ? cellSize : finest;
	const double cell = (double)cellSize;
	// The corners are the world's, wherever the origin is, so the surface holds still as a camera moves. They are counted
	// from the one next to the origin.
	double baseX = floor( (double)def->origin.x / cell ), baseY = floor( (double)def->origin.y / cell );
	b2fSurfaceBuild build = {
		.s = s,
		.cell = cell,
		.offsetX = baseX * cell - (double)def->origin.x,
		.offsetY = baseY * cell - (double)def->origin.y,
		.threshold = def->threshold,
		.triangles = def->triangles,
		.outlines = def->outlines,
	};

	b2FluidSurface surface = { .cellSize = cellSize };
	b2fSurfaceBounds bounds = MakeBlobs( f, s, def, liquids, cell, baseX, baseY );
	if ( s->blobs.count == 0 )
	{
		return surface;
	}
	int firstStrip = bounds.minY >> B2F_SURFACE_SHIFT, stripCount = ( bounds.maxY >> B2F_SURFACE_SHIFT ) - firstStrip + 1;
	int firstBlock = bounds.minX >> B2F_SURFACE_SHIFT, blockCount = ( bounds.maxX >> B2F_SURFACE_SHIFT ) - firstBlock + 1;
	FileStrips( s, firstStrip, stripCount );
	b2fArray_ResizeGrow( s->columns[0], blockCount );
	b2fArray_ResizeGrow( s->columns[1], blockCount );
	bool follows = false;
	for ( int k = 0; k < stripCount; ++k )
	{
		bool any = s->stripStart.data[k + 1] > s->stripStart.data[k];
		if ( any )
		{
			AddStrip( f, &build, firstStrip + k, firstStrip, firstBlock, blockCount, follows );
		}
		follows = any;
	}

	int drawn = 0, vertexCount = 0, only = 0;
	for ( int l = 0; l < B2F_MAX_LIQUIDS; ++l )
	{
		if ( s->triangles[l].count > 0 || s->outlines[l].count > 0 )
		{
			drawn += 1;
			only = l;
			vertexCount += s->triangles[l].count;
		}
	}
	// One liquid's triangles are given as they are, and several liquids' put after each other
	if ( drawn > 1 )
	{
		b2Array_Grow( s->vertices, vertexCount );
	}
	for ( int l = 0; l < B2F_MAX_LIQUIDS; ++l )
	{
		int count = s->triangles[l].count;
		if ( count == 0 && s->outlines[l].count == 0 )
		{
			continue;
		}
		b2FluidSurfacePart part = { .liquidId = b2fMakeLiquidId( f, l ), .firstVertex = s->vertices.count, .vertexCount = count, .firstLoop = s->loops.count };
		if ( drawn > 1 && count > 0 )
		{
			memcpy( s->vertices.data + s->vertices.count, s->triangles[l].data, (size_t)count * sizeof( b2Vec2 ) );
			s->vertices.count += count;
		}
		AddLoops( s, l );
		part.loopCount = s->loops.count - part.firstLoop;
		b2Array_Push( s->parts, part );
	}

	surface.partCount = s->parts.count;
	surface.parts = s->parts.data;
	surface.vertexCount = vertexCount;
	surface.vertices = drawn > 1 ? s->vertices.data : s->triangles[only].data;
	surface.loopCount = s->loops.count;
	surface.loops = s->loops.data;
	surface.pointCount = s->points.count;
	surface.points = s->points.data;
	return surface;
}
