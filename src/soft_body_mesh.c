// SPDX-License-Identifier: MIT
// Cuts a soft body's outline into triangles: points along it and on a hexagonal grid inside, and the Delaunay triangles
// of them, which are the ones with the fewest sharp angles.
#include "soft_body_mesh.h"

#include "container.h"
#include "core.h"

#include "box2d/collision.h"
#include "box2d/math_functions.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

b2DeclareArray( b2Vec2 );

// The most points a soft body may have. Adding a point looks at every triangle so far, so the time grows with its
// square.
#define B2_SOFT_MAX_POINTS 8192

// How far a corner left out may lie from the line that passes it, in triangle sizes
#define B2_SOFT_RING_TOLERANCE 0.05f

typedef struct b2MeshPoint
{
	double x, y;
} b2MeshPoint;

typedef struct b2MeshEdge
{
	int a, b;
} b2MeshEdge;

static float Area( b2Vec2 a, b2Vec2 b, b2Vec2 c )
{
	return 0.5f * b2Cross( b2Sub( b, a ), b2Sub( c, a ) );
}

static bool IsInside( const b2Vec2* ring, int count, b2Vec2 p )
{
	bool inside = false;
	for ( int i = 0, j = count - 1; i < count; j = i++ )
	{
		b2Vec2 a = ring[i], b = ring[j];
		if ( ( a.y > p.y ) != ( b.y > p.y ) && p.x < ( b.x - a.x ) * ( p.y - a.y ) / ( b.y - a.y ) + a.x )
		{
			inside = !inside;
		}
	}
	return inside;
}

static float SegmentDistance( b2Vec2 a, b2Vec2 b, b2Vec2 p )
{
	return sqrtf( b2ComputeSegmentDistance( a, b, p, p ).distanceSquared );
}

static float RingDistance( const b2Vec2* ring, int count, b2Vec2 p )
{
	float best = FLT_MAX;
	for ( int i = 0, j = count - 1; i < count; j = i++ )
	{
		best = b2MinFloat( best, SegmentDistance( ring[j], ring[i], p ) );
	}
	return best;
}

static bool IsInCircle( b2MeshPoint a, b2MeshPoint b, b2MeshPoint c, b2MeshPoint p )
{
	double ax = a.x - p.x, ay = a.y - p.y, bx = b.x - p.x, by = b.y - p.y, cx = c.x - p.x, cy = c.y - p.y;
	return ( ax * ax + ay * ay ) * ( bx * cy - cx * by ) - ( bx * bx + by * by ) * ( ax * cy - cx * ay ) +
			   ( cx * cx + cy * cy ) * ( ax * by - bx * ay ) >
		   0.0;
}

// The Delaunay triangles, by adding a point at a time and cutting the hole it makes anew (Bowyer 1981, Watson 1981).
// Corners holds six for each point and six more. Returns how many triangles there are, those on the three helper points
// left out.
static int Triangulate( const b2Vec2* points, int count, float size, int* corners )
{
	b2MeshPoint* p = b2Alloc( (size_t)( count + 3 ) * sizeof( b2MeshPoint ) );
	// Each is moved a little, so that no four lie on one circle
	for ( int i = 0; i < count; ++i )
	{
		p[i].x = points[i].x + 1e-3 * size * sin( 12.9898 * i );
		p[i].y = points[i].y + 1e-3 * size * sin( 78.233 * i + 1.0 );
	}
	double far = 1e4 * size;
	for ( int i = 0; i < count; ++i )
	{
		double distance = 1e2 * (double)b2Distance( points[i], points[0] );
		far = distance > far ? distance : far;
	}
	p[count] = (b2MeshPoint){ p[0].x - far, p[0].y - far };
	p[count + 1] = (b2MeshPoint){ p[0].x + far, p[0].y - far };
	p[count + 2] = (b2MeshPoint){ p[0].x, p[0].y + far };

	size_t edgeBytes = (size_t)( 6 * count + 6 ) * sizeof( b2MeshEdge );
	b2MeshEdge* edges = b2Alloc( edgeBytes );
	corners[0] = count;
	corners[1] = count + 1;
	corners[2] = count + 2;
	int triangleCount = 1;
	for ( int i = 0; i < count; ++i )
	{
		// The triangles whose circle the new point is in go. The edges only one of them had go round the hole.
		int edgeCount = 0;
		for ( int t = 0; t < triangleCount; )
		{
			int* k = corners + 3 * t;
			if ( IsInCircle( p[k[0]], p[k[1]], p[k[2]], p[i] ) == false )
			{
				t += 1;
				continue;
			}
			for ( int e = 0; e < 3; ++e )
			{
				int a = k[e], b = k[( e + 1 ) % 3], j = 0;
				while ( j < edgeCount && ( edges[j].a != b || edges[j].b != a ) )
				{
					j += 1;
				}
				if ( j < edgeCount )
				{
					edgeCount -= 1;
					edges[j] = edges[edgeCount];
				}
				else
				{
					edges[edgeCount] = (b2MeshEdge){ a, b };
					edgeCount += 1;
				}
			}
			triangleCount -= 1;
			memmove( k, corners + 3 * triangleCount, 3 * sizeof( int ) );
		}
		for ( int j = 0; j < edgeCount; ++j )
		{
			int* k = corners + 3 * triangleCount;
			k[0] = edges[j].a;
			k[1] = edges[j].b;
			k[2] = i;
			triangleCount += 1;
		}
	}
	b2Free( edges, edgeBytes );
	b2Free( p, (size_t)( count + 3 ) * sizeof( b2MeshPoint ) );

	int kept = 0;
	for ( int t = 0; t < triangleCount; ++t )
	{
		const int* k = corners + 3 * t;
		if ( k[0] < count && k[1] < count && k[2] < count )
		{
			memmove( corners + 3 * kept, k, 3 * sizeof( int ) );
			kept += 1;
		}
	}
	return kept;
}

// The corner after this one to draw a line to: the farthest within a triangle's size that passes the corners between
// closely enough, so that a finely drawn curve does not get triangles finer than asked for
static int NextCorner( const b2Vec2* outline, int count, int from, float size )
{
	int next = from + 1;
	for ( int to = from + 2; to <= count; ++to )
	{
		b2Vec2 a = outline[from], b = outline[to % count];
		if ( b2Distance( a, b ) > size )
		{
			break;
		}
		bool close = true;
		for ( int i = from + 1; i < to; ++i )
		{
			close = close && SegmentDistance( a, b, outline[i] ) <= B2_SOFT_RING_TOLERANCE * size;
		}
		if ( close == false )
		{
			break;
		}
		next = to;
	}
	return next;
}

// Points round the outline no farther apart than about a triangle's size
static bool MakeRing( b2Array( b2Vec2 ) * ring, const b2Vec2* outline, int count, float size )
{
	float area = 0.0f;
	for ( int i = 0; i < count; ++i )
	{
		area += Area( outline[0], outline[i], outline[( i + 1 ) % count] );
	}

	for ( int from = 0; from < count; )
	{
		int next = NextCorner( outline, count, from, size );
		b2Vec2 a = outline[from], b = outline[next % count];
		int pieces = b2MaxInt( 1, (int)( b2Distance( a, b ) / size + 0.5f ) );
		if ( pieces > B2_SOFT_MAX_POINTS - ring->count )
		{
			return false;
		}
		for ( int k = 0; k < pieces && b2DistanceSquared( a, b ) > 0.0f; ++k )
		{
			b2Array_Push( *ring, b2Lerp( a, b, (float)k / (float)pieces ) );
		}
		from = next;
	}

	for ( int i = 0, j = ring->count - 1; area < 0.0f && i < j; ++i, --j )
	{
		b2Vec2 swap = ring->data[i];
		ring->data[i] = ring->data[j];
		ring->data[j] = swap;
	}
	return ring->count >= 3;
}

static bool AddInnerPoints( b2Array( b2Vec2 ) * inner, const b2Array( b2Vec2 ) * ring, float size )
{
	b2Vec2 lower = ring->data[0], upper = ring->data[0];
	for ( int i = 1; i < ring->count; ++i )
	{
		lower = b2Min( lower, ring->data[i] );
		upper = b2Max( upper, ring->data[i] );
	}
	float width = ( upper.x - lower.x ) / size, height = ( upper.y - lower.y ) / size;
	if ( width * height > 2.0f * B2_SOFT_MAX_POINTS )
	{
		return false;
	}
	for ( int row = 0; (float)row * 0.866f + 0.5f < height; ++row )
	{
		for ( int column = 0; (float)column + 0.25f < width; ++column )
		{
			b2Vec2 p = {
				lower.x + ( (float)column + ( ( row & 1 ) != 0 ? 0.25f : 0.75f ) ) * size,
				lower.y + ( 0.5f + 0.866f * (float)row ) * size,
			};
			if ( IsInside( ring->data, ring->count, p ) && RingDistance( ring->data, ring->count, p ) > 0.55f * size )
			{
				b2Array_Push( *inner, p );
			}
		}
	}
	return inner->count + ring->count <= B2_SOFT_MAX_POINTS;
}

typedef struct b2SharedEdge
{
	int a, b, triangle, edge;
} b2SharedEdge;

static int CompareEdges( const void* left, const void* right )
{
	const b2SharedEdge *l = left, *r = right;
	if ( l->a != r->a )
	{
		return l->a < r->a ? -1 : 1;
	}
	if ( l->b != r->b )
	{
		return l->b < r->b ? -1 : 1;
	}
	return ( l->triangle > r->triangle ) - ( l->triangle < r->triangle );
}

static void FindExits( b2SoftBodyMesh* mesh )
{
	int count = mesh->triangleCount, edgeCount = 3 * count;
	mesh->exits = b2AllocZero( (size_t)count );
	size_t edgeBytes = (size_t)edgeCount * sizeof( b2SharedEdge ), neighborBytes = (size_t)edgeCount * sizeof( int );
	b2SharedEdge* edges = b2Alloc( edgeBytes );
	int* neighbors = b2Alloc( neighborBytes );
	int* queue = b2Alloc( (size_t)count * sizeof( int ) );
	int* steps = b2Alloc( (size_t)count * sizeof( int ) );
	for ( int i = 0; i < edgeCount; ++i )
	{
		int a = mesh->corners[i], b = mesh->corners[i % 3 == 2 ? i - 2 : i + 1];
		edges[i] = (b2SharedEdge){ b2MinInt( a, b ), b2MaxInt( a, b ), i / 3, i % 3 };
		neighbors[i] = B2_NULL_INDEX;
	}
	qsort( edges, (size_t)edgeCount, sizeof( b2SharedEdge ), CompareEdges );
	for ( int i = 0; i + 1 < edgeCount; ++i )
	{
		const b2SharedEdge *e = edges + i, *next = edges + i + 1;
		if ( e->a == next->a && e->b == next->b )
		{
			neighbors[3 * e->triangle + e->edge] = next->triangle;
			neighbors[3 * next->triangle + next->edge] = e->triangle;
		}
	}

	int queued = 0;
	for ( int t = 0; t < count; ++t )
	{
		for ( int e = 0; e < 3; ++e )
		{
			mesh->exits[t] |= (uint8_t)( neighbors[3 * t + e] == B2_NULL_INDEX ? 1 << e : 0 );
		}
		steps[t] = mesh->exits[t] != 0 ? 0 : INT_MAX;
		if ( steps[t] == 0 )
		{
			queue[queued++] = t;
		}
	}
	for ( int i = 0; i < queued; ++i )
	{
		int t = queue[i];
		for ( int e = 0; e < 3; ++e )
		{
			int other = neighbors[3 * t + e];
			if ( other != B2_NULL_INDEX && steps[other] == INT_MAX )
			{
				steps[other] = steps[t] + 1;
				queue[queued++] = other;
			}
		}
		for ( int e = 0; e < 3 && steps[t] > 0; ++e )
		{
			mesh->exits[t] |= (uint8_t)( steps[neighbors[3 * t + e]] < steps[t] ? 1 << e : 0 );
		}
	}
	b2Free( steps, (size_t)count * sizeof( int ) );
	b2Free( queue, (size_t)count * sizeof( int ) );
	b2Free( neighbors, neighborBytes );
	b2Free( edges, edgeBytes );
}

bool b2MakeSoftBodyMesh( b2SoftBodyMesh* mesh, const b2Vec2* outline, int count, float triangleSize )
{
	*mesh = (b2SoftBodyMesh){ 0 };
	b2Array( b2Vec2 ) ring = { 0 }, inner = { 0 }, points = { 0 };
	b2Array( int ) corners = { 0 }, missing = { 0 };
	bool made = MakeRing( &ring, outline, count, triangleSize ) && AddInnerPoints( &inner, &ring, triangleSize );

	// Where the outline is narrow or comes to a sharp corner, a line of it need not be an edge of any triangle. Such a
	// line is cut in two and the triangles are made again, until the ring is all there.
	const int maxRounds = 12;
	for ( int round = 0; made; ++round )
	{
		b2Array_Clear( points );
		for ( int i = 0; i < ring.count; ++i )
		{
			b2Array_Push( points, ring.data[i] );
		}
		for ( int i = 0; i < inner.count; ++i )
		{
			b2Array_Push( points, inner.data[i] );
		}

		b2Array_Resize( corners, 6 * points.count + 6 );
		int all = Triangulate( points.data, points.count, triangleSize, corners.data );
		b2Array_ResizeAndSetZero( missing, ring.count );
		for ( int i = 0; i < ring.count; ++i )
		{
			missing.data[i] = 1;
		}

		mesh->triangleCount = 0;
		for ( int t = 0; t < all; ++t )
		{
			const int* k = corners.data + 3 * t;
			b2Vec2 a = points.data[k[0]], b = points.data[k[1]], c = points.data[k[2]];
			b2Vec2 middle = b2MulSV( 1.0f / 3.0f, b2Add( a, b2Add( b, c ) ) );
			// Three points on one straight line of the outline make a triangle with no area beside it
			if ( Area( a, b, c ) < 1e-3f * triangleSize * triangleSize ||
				 IsInside( ring.data, ring.count, middle ) == false )
			{
				continue;
			}
			for ( int e = 0; e < 3; ++e )
			{
				if ( k[e] < ring.count && k[( e + 1 ) % 3] == ( k[e] + 1 ) % ring.count )
				{
					missing.data[k[e]] = 0;
				}
			}
			memmove( corners.data + 3 * mesh->triangleCount, k, 3 * sizeof( int ) );
			mesh->triangleCount += 1;
		}

		int missingCount = 0;
		b2Array_Clear( points );
		for ( int i = 0; i < ring.count; ++i )
		{
			b2Array_Push( points, ring.data[i] );
			if ( missing.data[i] != 0 )
			{
				b2Array_Push( points, b2Lerp( ring.data[i], ring.data[( i + 1 ) % ring.count], 0.5f ) );
				missingCount += 1;
			}
		}
		if ( missingCount == 0 )
		{
			break;
		}
		if ( round == maxRounds || points.count + inner.count > B2_SOFT_MAX_POINTS )
		{
			made = false;
			break;
		}
		b2Array( b2Vec2 ) swap = ring;
		ring = points;
		points = swap;
	}

	if ( made )
	{
		mesh->ringCount = ring.count;
		mesh->pointCount = ring.count + inner.count;
		b2Array_Reserve( ring, mesh->pointCount );
		for ( int i = 0; i < inner.count; ++i )
		{
			b2Array_Push( ring, inner.data[i] );
		}
		mesh->points = ring.data;
		mesh->pointCapacity = ring.capacity;
		mesh->corners = corners.data;
		mesh->cornerCapacity = corners.capacity;
		FindExits( mesh );
	}
	else
	{
		b2Array_Destroy( ring );
		b2Array_Destroy( corners );
	}
	b2Array_Destroy( inner );
	b2Array_Destroy( points );
	b2Array_Destroy( missing );
	return made;
}

void b2FreeSoftBodyMesh( b2SoftBodyMesh* mesh )
{
	b2Free( mesh->points, (size_t)mesh->pointCapacity * sizeof( b2Vec2 ) );
	b2Free( mesh->exits, (size_t)mesh->triangleCount );
	b2Free( mesh->corners, (size_t)mesh->cornerCapacity * sizeof( int ) );
	*mesh = (b2SoftBodyMesh){ 0 };
}
