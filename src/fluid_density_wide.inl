// SPDX-License-Identifier: MIT
// The density pass's neighbour loop (fluid_solver.c's Density and UniformDensity) over B2_SIMD_WIDTH candidates at a
// time. fluid_density_w4.c and fluid_density_w8.c compile it once for each width and the pass picks one by the world's
// SIMD width, as Box2D's contact solver does: AVX2 at width 8 where the CPU has it, otherwise width 4 in SSE2, which
// wasm builds map to SIMD128, or NEON on 64-bit ARM. Builds without SIMD (BOX2D_DISABLE_SIMD, 32-bit ARM) take a
// scalar loop here instead, at width 4.
//
// Every width gives the same densities, bit for bit, and the same pairs. Candidate t of each row's run, counted from
// the run's first, adds into partial sum t mod 8: width 8 keeps the eight sums in one register, width 4 in two, scalar
// code in eight floats, and all of them combine the eight in one fixed order at the end. A lane out of reach adds zero,
// which leaves a sum as it was. The rest is per lane what the scalar loop did, with no FMA contraction (CMakeLists.txt),
// and IEEE division and square root at every width. Pairs are kept in candidate order, from the bits of each chunk's
// mask, the first B2F_PAIRS_PER_PARTICLE of them, as OfferSprings and the move pass expect.
//
// Positions are read straight from each row's run, which is contiguous in the sorted arrays, a whole chunk at a time,
// so a chunk runs past the run's end into particles that are masked off; only in a row near the end of the arrays,
// where a chunk could read past them, is each chunk copied first. Gathers through an index list lost to these loads on
// a Zen+ (findings 123). Against the scalar loop with one running sum, the density pass took 20-32% less time at width 8
// and 2-18% less at width 4 there, one worker, and the scalar loop here 2-8% more (findings 125). In large worlds
// positions are doubles: the offset to the particle is taken in double and then rounded to float, as the scalar code
// does, so the wide loop works in floats relative to the particle.
//
// Willis et al. 2018 (SWIFT's SPH loops, arXiv:1804.06231) vectorize the same way: one particle against a vector of
// candidates, the ones out of reach masked, the sums kept in vectors and reduced once a particle.
#include "fluid_internal.h"

#include "core.h"
#include "platform.h"

#if B2_SIMD_WIDTH == 8
#define B2F_WIDE( name ) name##W8
#elif B2_SIMD_WIDTH == 4
#define B2F_WIDE( name ) name##W4
#else
#error "B2_SIMD_WIDTH must be 4 or 8"
#endif

// The eight partial sums in one fixed order
static inline float CombineSums( const float* p )
{
	return ( ( p[0] + p[1] ) + ( p[2] + p[3] ) ) + ( ( p[4] + p[5] ) + ( p[6] + p[7] ) );
}

// The lanes of a chunk whose liquid particle i's liquid pushes on, of those in mask, for a liquid that does not push
// on every liquid
static inline int SeenLanes( const b2fFluid* f, uint32_t sees, int j0, int mask )
{
	int seen = mask;
	for ( int bits = mask; bits != 0; bits &= bits - 1 )
	{
		int k = (int)b2CTZ32( (uint32_t)bits );
		if ( ( ( sees >> f->liquid[j0 + k] ) & 1u ) == 0 )
		{
			seen &= ~( 1 << k );
		}
	}
	return seen;
}

#if defined( B2_SIMD_NONE )

// Scalar: one candidate at a time, into the same eight sums
int B2F_WIDE( b2fDensity )( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] )
{
	b2fCoord x = f->pos[i].x, y = f->pos[i].y;
	float si = f->size[i], pa[8] = { 0 }, pb[8] = { 0 };
	uint32_t sees = f->liquidSees[f->liquid[i]];
	bool all = sees == UINT32_MAX;
	int n = 0;
	for ( int g = f->activeCount > 0 ? 0 : 1, last = f->settledCount > 0 ? 2 : 1; g < last; ++g )
	{
		const b2fGrid* grid = g == 0 ? &f->grid : &f->sleepGrid;
		const int* start = grid->start.data;
		int cell = g == 0 ? f->cell[i] : f->sleepCell[i];
		for ( int row = spans[g].y0; row <= spans[g].y1; ++row )
		{
			int first = start[cell + row * grid->width + spans[g].x0], end = start[cell + row * grid->width + spans[g].x1 + 1];
			for ( int j = first; j < end; ++j )
			{
				float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y ), d2 = dx * dx + dy * dy, sj = f->size[j];
				float h = b2fLatticeSize( si + sj );
				if ( d2 < h * h && j != i && ( all || ( sees >> f->liquid[j] & 1u ) != 0 ) )
				{
					float mean = 0.5f * ( si + sj ), w = sj * sj / ( mean * mean );
					float l = sqrtf( d2 ), q = 1.0f - l / h;
					float wq2 = w * q * q;
					int t = ( j - first ) & 7;
					pa[t] += wq2;
					pb[t] += wq2 * q;
					if ( n < B2F_PAIRS_PER_PARTICLE )
					{
						pairs[n] = ( b2fPair ){ j, l };
					}
					n += 1;
				}
			}
		}
	}
	sums[0] = CombineSums( pa );
	sums[1] = CombineSums( pb );
	return n;
}

int B2F_WIDE( b2fUniformDensity )( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] )
{
	float h = f->radius, h2 = h * h, inv = 1.0f / h;
	b2fCoord x = f->pos[i].x, y = f->pos[i].y;
	float pa[8] = { 0 }, pb[8] = { 0 };
	int n = 0;
	for ( int g = f->activeCount > 0 ? 0 : 1, last = f->settledCount > 0 ? 2 : 1; g < last; ++g )
	{
		const b2fGrid* grid = g == 0 ? &f->grid : &f->sleepGrid;
		const int* start = grid->start.data;
		int cell = g == 0 ? f->cell[i] : f->sleepCell[i];
		for ( int row = spans[g].y0; row <= spans[g].y1; ++row )
		{
			int first = start[cell + row * grid->width + spans[g].x0], end = start[cell + row * grid->width + spans[g].x1 + 1];
			for ( int j = first; j < end; ++j )
			{
				float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y ), d2 = dx * dx + dy * dy;
				if ( d2 < h2 && j != i )
				{
					float l = sqrtf( d2 ), q = 1.0f - l * inv;
					float q2 = q * q;
					int t = ( j - first ) & 7;
					pa[t] += q2;
					pb[t] += q2 * q;
					if ( n < B2F_PAIRS_PER_PARTICLE )
					{
						pairs[n] = ( b2fPair ){ j, l };
					}
					n += 1;
				}
			}
		}
	}
	sums[0] = CombineSums( pa );
	sums[1] = CombineSums( pb );
	return n;
}

#else

#if B2_SIMD_WIDTH == 8

// Eight lanes, AVX2. This file is compiled for AVX2 (fluid_density_w8.c) and only run where the CPU has it.
#include <immintrin.h>

typedef __m256 b2fFloatW;
#define B2F_LANES 8

static inline b2fFloatW SplatW( float a )
{
	return _mm256_set1_ps( a );
}

static inline b2fFloatW ZeroW( void )
{
	return _mm256_setzero_ps();
}

static inline b2fFloatW LoadW( const float* p )
{
	return _mm256_loadu_ps( p );
}

static inline void StoreW( float* p, b2fFloatW a )
{
	_mm256_storeu_ps( p, a );
}

static inline b2fFloatW AddW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_add_ps( a, b );
}

static inline b2fFloatW SubW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_sub_ps( a, b );
}

static inline b2fFloatW MulW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_mul_ps( a, b );
}

static inline b2fFloatW DivW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_div_ps( a, b );
}

static inline b2fFloatW SqrtW( b2fFloatW a )
{
	return _mm256_sqrt_ps( a );
}

// The lanes where a < b, a bit each
static inline int LessW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_movemask_ps( _mm256_cmp_ps( a, b, _CMP_LT_OQ ) );
}

// a in the lanes whose bit of mask is set, zero in the others
static inline b2fFloatW KeepW( b2fFloatW a, int mask )
{
	const __m256i bits = _mm256_setr_epi32( 1, 2, 4, 8, 16, 32, 64, 128 );
	__m256i keep = _mm256_cmpeq_epi32( _mm256_and_si256( _mm256_set1_epi32( mask ), bits ), bits );
	return _mm256_and_ps( a, _mm256_castsi256_ps( keep ) );
}

// x and y of eight positions from two vectors of four interleaved pairs each: the shuffles work within 128-bit
// halves, giving lanes 0 1 4 5 2 3 6 7, which the permute puts back in order
static inline void DeinterleaveW( __m256 p0, __m256 p1, b2fFloatW* xs, b2fFloatW* ys )
{
	__m256 x = _mm256_shuffle_ps( p0, p1, _MM_SHUFFLE( 2, 0, 2, 0 ) ), y = _mm256_shuffle_ps( p0, p1, _MM_SHUFFLE( 3, 1, 3, 1 ) );
	*xs = _mm256_castpd_ps( _mm256_permute4x64_pd( _mm256_castps_pd( x ), _MM_SHUFFLE( 3, 1, 2, 0 ) ) );
	*ys = _mm256_castpd_ps( _mm256_permute4x64_pd( _mm256_castps_pd( y ), _MM_SHUFFLE( 3, 1, 2, 0 ) ) );
}

// The offsets from (x, y) of the eight positions from p, in floats
static inline void OffsetsW( const b2Pos* p, b2fCoord x, b2fCoord y, b2fFloatW* dx, b2fFloatW* dy )
{
#if defined( BOX2D_DOUBLE_PRECISION )
	// Two particles a load, the offset in double, then rounded: dx0 dy0 dx1 dy1 from each
	__m256d c = _mm256_setr_pd( x, y, x, y );
	__m128 f0 = _mm256_cvtpd_ps( _mm256_sub_pd( _mm256_loadu_pd( &p[0].x ), c ) );
	__m128 f1 = _mm256_cvtpd_ps( _mm256_sub_pd( _mm256_loadu_pd( &p[2].x ), c ) );
	__m128 f2 = _mm256_cvtpd_ps( _mm256_sub_pd( _mm256_loadu_pd( &p[4].x ), c ) );
	__m128 f3 = _mm256_cvtpd_ps( _mm256_sub_pd( _mm256_loadu_pd( &p[6].x ), c ) );
	__m256 p0 = _mm256_insertf128_ps( _mm256_castps128_ps256( f0 ), f1, 1 );
	__m256 p1 = _mm256_insertf128_ps( _mm256_castps128_ps256( f2 ), f3, 1 );
	DeinterleaveW( p0, p1, dx, dy );
#else
	b2fFloatW xs, ys;
	DeinterleaveW( _mm256_loadu_ps( &p[0].x ), _mm256_loadu_ps( &p[4].x ), &xs, &ys );
	*dx = _mm256_sub_ps( xs, _mm256_set1_ps( x ) );
	*dy = _mm256_sub_ps( ys, _mm256_set1_ps( y ) );
#endif
}

#elif defined( B2_SIMD_NEON )

// Four lanes, NEON on 64-bit ARM
#include <arm_neon.h>

typedef float32x4_t b2fFloatW;
#define B2F_LANES 4

static inline b2fFloatW SplatW( float a )
{
	return vdupq_n_f32( a );
}

static inline b2fFloatW ZeroW( void )
{
	return vdupq_n_f32( 0.0f );
}

static inline b2fFloatW LoadW( const float* p )
{
	return vld1q_f32( p );
}

static inline void StoreW( float* p, b2fFloatW a )
{
	vst1q_f32( p, a );
}

static inline b2fFloatW AddW( b2fFloatW a, b2fFloatW b )
{
	return vaddq_f32( a, b );
}

static inline b2fFloatW SubW( b2fFloatW a, b2fFloatW b )
{
	return vsubq_f32( a, b );
}

static inline b2fFloatW MulW( b2fFloatW a, b2fFloatW b )
{
	return vmulq_f32( a, b );
}

static inline b2fFloatW DivW( b2fFloatW a, b2fFloatW b )
{
	return vdivq_f32( a, b );
}

static inline b2fFloatW SqrtW( b2fFloatW a )
{
	return vsqrtq_f32( a );
}

static inline int LessW( b2fFloatW a, b2fFloatW b )
{
	static const uint32_t laneBits[4] = { 1, 2, 4, 8 };
	return (int)vaddvq_u32( vandq_u32( vcltq_f32( a, b ), vld1q_u32( laneBits ) ) );
}

static inline b2fFloatW KeepW( b2fFloatW a, int mask )
{
	static const uint32_t laneBits[4] = { 1, 2, 4, 8 };
	uint32x4_t keep = vtstq_u32( vdupq_n_u32( (uint32_t)mask ), vld1q_u32( laneBits ) );
	return vreinterpretq_f32_u32( vandq_u32( vreinterpretq_u32_f32( a ), keep ) );
}

static inline void OffsetsW( const b2Pos* p, b2fCoord x, b2fCoord y, b2fFloatW* dx, b2fFloatW* dy )
{
#if defined( BOX2D_DOUBLE_PRECISION )
	// Two particles a load, split into x and y, the offset in double, then rounded
	float64x2x2_t a = vld2q_f64( &p[0].x ), b = vld2q_f64( &p[2].x );
	float64x2_t cx = vdupq_n_f64( x ), cy = vdupq_n_f64( y );
	*dx = vcombine_f32( vcvt_f32_f64( vsubq_f64( a.val[0], cx ) ), vcvt_f32_f64( vsubq_f64( b.val[0], cx ) ) );
	*dy = vcombine_f32( vcvt_f32_f64( vsubq_f64( a.val[1], cy ) ), vcvt_f32_f64( vsubq_f64( b.val[1], cy ) ) );
#else
	float32x4x2_t v = vld2q_f32( &p[0].x );
	*dx = vsubq_f32( v.val[0], vdupq_n_f32( x ) );
	*dy = vsubq_f32( v.val[1], vdupq_n_f32( y ) );
#endif
}

#elif defined( B2_SIMD_SSE2 )

// Four lanes, SSE2, which wasm builds compile to SIMD128
#include <emmintrin.h>

typedef __m128 b2fFloatW;
#define B2F_LANES 4

static inline b2fFloatW SplatW( float a )
{
	return _mm_set1_ps( a );
}

static inline b2fFloatW ZeroW( void )
{
	return _mm_setzero_ps();
}

static inline b2fFloatW LoadW( const float* p )
{
	return _mm_loadu_ps( p );
}

static inline void StoreW( float* p, b2fFloatW a )
{
	_mm_storeu_ps( p, a );
}

static inline b2fFloatW AddW( b2fFloatW a, b2fFloatW b )
{
	return _mm_add_ps( a, b );
}

static inline b2fFloatW SubW( b2fFloatW a, b2fFloatW b )
{
	return _mm_sub_ps( a, b );
}

static inline b2fFloatW MulW( b2fFloatW a, b2fFloatW b )
{
	return _mm_mul_ps( a, b );
}

static inline b2fFloatW DivW( b2fFloatW a, b2fFloatW b )
{
	return _mm_div_ps( a, b );
}

static inline b2fFloatW SqrtW( b2fFloatW a )
{
	return _mm_sqrt_ps( a );
}

static inline int LessW( b2fFloatW a, b2fFloatW b )
{
	return _mm_movemask_ps( _mm_cmplt_ps( a, b ) );
}

static inline b2fFloatW KeepW( b2fFloatW a, int mask )
{
	const __m128i bits = _mm_setr_epi32( 1, 2, 4, 8 );
	__m128i keep = _mm_cmpeq_epi32( _mm_and_si128( _mm_set1_epi32( mask ), bits ), bits );
	return _mm_and_ps( a, _mm_castsi128_ps( keep ) );
}

static inline void OffsetsW( const b2Pos* p, b2fCoord x, b2fCoord y, b2fFloatW* dx, b2fFloatW* dy )
{
#if defined( BOX2D_DOUBLE_PRECISION )
	// One particle a load, the offset in double, then rounded: dx dy 0 0 from each, joined in pairs
	__m128d c = _mm_setr_pd( x, y );
	__m128 f0 = _mm_cvtpd_ps( _mm_sub_pd( _mm_loadu_pd( &p[0].x ), c ) );
	__m128 f1 = _mm_cvtpd_ps( _mm_sub_pd( _mm_loadu_pd( &p[1].x ), c ) );
	__m128 f2 = _mm_cvtpd_ps( _mm_sub_pd( _mm_loadu_pd( &p[2].x ), c ) );
	__m128 f3 = _mm_cvtpd_ps( _mm_sub_pd( _mm_loadu_pd( &p[3].x ), c ) );
	__m128 p0 = _mm_movelh_ps( f0, f1 ), p1 = _mm_movelh_ps( f2, f3 );
	*dx = _mm_shuffle_ps( p0, p1, _MM_SHUFFLE( 2, 0, 2, 0 ) );
	*dy = _mm_shuffle_ps( p0, p1, _MM_SHUFFLE( 3, 1, 3, 1 ) );
#else
	__m128 p0 = _mm_loadu_ps( &p[0].x ), p1 = _mm_loadu_ps( &p[2].x );
	*dx = _mm_sub_ps( _mm_shuffle_ps( p0, p1, _MM_SHUFFLE( 2, 0, 2, 0 ) ), _mm_set1_ps( x ) );
	*dy = _mm_sub_ps( _mm_shuffle_ps( p0, p1, _MM_SHUFFLE( 3, 1, 3, 1 ) ), _mm_set1_ps( y ) );
#endif
}

#else
#error "No SIMD path for this target"
#endif

// What a particle's loop carries from chunk to chunk
typedef struct b2fWideLoop
{
	const b2fFluid* f;
	b2fPair* pairs;
	int i, n;
	uint32_t sees;
	b2fCoord x, y;
} b2fWideLoop;

// The lanes of chunk j0 that are candidates of the run ending at end, other than the particle itself
static inline int LiveLanes( int i, int j0, int end )
{
	int lanes = end - j0;
	int live = lanes >= B2F_LANES ? ( 1 << B2F_LANES ) - 1 : ( 1 << lanes ) - 1;
	unsigned self = (unsigned)( i - j0 );
	return self < B2F_LANES ? live & ~( 1 << self ) : live;
}

// The positions and sizes of chunk j0: in place where the whole row's chunks stay inside the particle arrays, which
// hold capacity + 1 particles (InPlace, decided once a row), otherwise copied, the live lanes and particle i in the rest
static inline bool InPlace( const b2fFluid* f, int end )
{
	return end + 7 <= f->capacity;
}

static inline const b2Pos* ChunkPositions( const b2fWideLoop* w, int j0, int end, bool inPlace, b2Pos* copy, const float** size,
										   float* sizeCopy )
{
	const b2fFluid* f = w->f;
	if ( inPlace )
	{
		*size = f->size + j0;
		return f->pos + j0;
	}
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		int j = j0 + k < end ? j0 + k : w->i;
		copy[k] = f->pos[j];
		sizeCopy[k] = f->size[j];
	}
	*size = sizeCopy;
	return copy;
}

// The pairs of the lanes in mask, in lane order, with their distances l
static inline void KeepPairs( b2fWideLoop* w, int j0, int mask, b2fFloatW l )
{
	float ls[B2F_LANES];
	StoreW( ls, l );
	for ( int bits = mask; bits != 0; bits &= bits - 1 )
	{
		int k = (int)b2CTZ32( (uint32_t)bits );
		if ( w->n < B2F_PAIRS_PER_PARTICLE )
		{
			w->pairs[w->n] = ( b2fPair ){ j0 + k, ls[k] };
		}
		w->n += 1;
	}
}

// One chunk of Density: each lane weighs its neighbour by area, within the mean size's reach
static inline void DensityChunk( b2fWideLoop* w, int j0, int end, bool inPlace, b2fFloatW si, b2fFloatW* a, b2fFloatW* b )
{
	const b2fFluid* f = w->f;
	b2Pos copy[B2F_LANES];
	float sizeCopy[B2F_LANES];
	const float* size;
	const b2Pos* p = ChunkPositions( w, j0, end, inPlace, copy, &size, sizeCopy );
	b2fFloatW dx, dy;
	OffsetsW( p, w->x, w->y, &dx, &dy );
	b2fFloatW d2 = AddW( MulW( dx, dx ), MulW( dy, dy ) ), sj = LoadW( size );
	b2fFloatW sum = AddW( si, sj ), h = MulW( SplatW( 1.0f / B2F_REST_PITCH ), sum );
	int mask = LessW( d2, MulW( h, h ) ) & LiveLanes( w->i, j0, end );
	if ( w->sees != UINT32_MAX && mask != 0 )
	{
		mask = SeenLanes( f, w->sees, j0, mask );
	}
	if ( mask == 0 )
	{
		return;
	}
	b2fFloatW mean = MulW( SplatW( 0.5f ), sum ), weight = DivW( MulW( sj, sj ), MulW( mean, mean ) );
	b2fFloatW l = SqrtW( d2 ), q = SubW( SplatW( 1.0f ), DivW( l, h ) );
	b2fFloatW wq2 = MulW( MulW( weight, q ), q );
	*a = AddW( *a, KeepW( wq2, mask ) );
	*b = AddW( *b, KeepW( MulW( wq2, q ), mask ) );
	KeepPairs( w, j0, mask, l );
}

// One chunk of UniformDensity: every pair's reach is the radius h, with inv its inverse
static inline void UniformChunk( b2fWideLoop* w, int j0, int end, bool inPlace, b2fFloatW h2, b2fFloatW inv, b2fFloatW* a,
								 b2fFloatW* b )
{
	b2Pos copy[B2F_LANES];
	float sizeCopy[B2F_LANES];
	const float* size;
	const b2Pos* p = ChunkPositions( w, j0, end, inPlace, copy, &size, sizeCopy );
	b2fFloatW dx, dy;
	OffsetsW( p, w->x, w->y, &dx, &dy );
	b2fFloatW d2 = AddW( MulW( dx, dx ), MulW( dy, dy ) );
	int mask = LessW( d2, h2 ) & LiveLanes( w->i, j0, end );
	if ( mask == 0 )
	{
		return;
	}
	b2fFloatW l = SqrtW( d2 ), q = SubW( SplatW( 1.0f ), MulW( l, inv ) );
	b2fFloatW q2 = MulW( q, q );
	*a = AddW( *a, KeepW( q2, mask ) );
	*b = AddW( *b, KeepW( MulW( q2, q ), mask ) );
	KeepPairs( w, j0, mask, l );
}

// Both kernels walk each span's rows eight candidates a step: one chunk at width 8, two at width 4, the second into the
// second pair of registers, so that candidate t of a run lands in sum t mod 8 either way
#if B2F_LANES == 8
#define B2F_SECOND_CHUNK( call )
#else
#define B2F_SECOND_CHUNK( call )                                                                                       \
	if ( j0 + 4 < end )                                                                                                  \
	{                                                                                                                    \
		call;                                                                                                            \
	}
#endif

static inline void StoreSums( b2fFloatW a0, b2fFloatW a1, b2fFloatW b0, b2fFloatW b1, float sums[2] )
{
	float pa[8], pb[8];
	StoreW( pa, a0 );
	StoreW( pb, b0 );
#if B2F_LANES == 4
	StoreW( pa + 4, a1 );
	StoreW( pb + 4, b1 );
#else
	(void)a1;
	(void)b1;
#endif
	sums[0] = CombineSums( pa );
	sums[1] = CombineSums( pb );
}

int B2F_WIDE( b2fDensity )( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] )
{
	b2fWideLoop w = { f, pairs, i, 0, f->liquidSees[f->liquid[i]], f->pos[i].x, f->pos[i].y };
	b2fFloatW si = SplatW( f->size[i] );
	b2fFloatW a0 = ZeroW(), a1 = ZeroW(), b0 = ZeroW(), b1 = ZeroW();
	for ( int g = f->activeCount > 0 ? 0 : 1, last = f->settledCount > 0 ? 2 : 1; g < last; ++g )
	{
		const b2fGrid* grid = g == 0 ? &f->grid : &f->sleepGrid;
		const int* start = grid->start.data;
		int cell = g == 0 ? f->cell[i] : f->sleepCell[i];
		for ( int row = spans[g].y0; row <= spans[g].y1; ++row )
		{
			int end = start[cell + row * grid->width + spans[g].x1 + 1];
			int first = start[cell + row * grid->width + spans[g].x0];
			if ( InPlace( f, end ) )
			{
				for ( int j0 = first; j0 < end; j0 += 8 )
				{
					DensityChunk( &w, j0, end, true, si, &a0, &b0 );
					B2F_SECOND_CHUNK( DensityChunk( &w, j0 + 4, end, true, si, &a1, &b1 ) )
				}
			}
			else
			{
				for ( int j0 = first; j0 < end; j0 += 8 )
				{
					DensityChunk( &w, j0, end, false, si, &a0, &b0 );
					B2F_SECOND_CHUNK( DensityChunk( &w, j0 + 4, end, false, si, &a1, &b1 ) )
				}
			}
		}
	}
	StoreSums( a0, a1, b0, b1, sums );
	return w.n;
}

int B2F_WIDE( b2fUniformDensity )( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2] )
{
	float h = f->radius;
	b2fWideLoop w = { f, pairs, i, 0, UINT32_MAX, f->pos[i].x, f->pos[i].y };
	b2fFloatW h2 = SplatW( h * h ), inv = SplatW( 1.0f / h );
	b2fFloatW a0 = ZeroW(), a1 = ZeroW(), b0 = ZeroW(), b1 = ZeroW();
	for ( int g = f->activeCount > 0 ? 0 : 1, last = f->settledCount > 0 ? 2 : 1; g < last; ++g )
	{
		const b2fGrid* grid = g == 0 ? &f->grid : &f->sleepGrid;
		const int* start = grid->start.data;
		int cell = g == 0 ? f->cell[i] : f->sleepCell[i];
		for ( int row = spans[g].y0; row <= spans[g].y1; ++row )
		{
			int end = start[cell + row * grid->width + spans[g].x1 + 1];
			int first = start[cell + row * grid->width + spans[g].x0];
			if ( InPlace( f, end ) )
			{
				for ( int j0 = first; j0 < end; j0 += 8 )
				{
					UniformChunk( &w, j0, end, true, h2, inv, &a0, &b0 );
					B2F_SECOND_CHUNK( UniformChunk( &w, j0 + 4, end, true, h2, inv, &a1, &b1 ) )
				}
			}
			else
			{
				for ( int j0 = first; j0 < end; j0 += 8 )
				{
					UniformChunk( &w, j0, end, false, h2, inv, &a0, &b0 );
					B2F_SECOND_CHUNK( UniformChunk( &w, j0 + 4, end, false, h2, inv, &a1, &b1 ) )
				}
			}
		}
	}
	StoreSums( a0, a1, b0, b1, sums );
	return w.n;
}

#endif
