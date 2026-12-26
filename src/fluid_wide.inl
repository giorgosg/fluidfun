// SPDX-License-Identifier: MIT
// What the fluid's wide loops (fluid_density_wide.inl, fluid_pairs_wide.inl) share: their names by width and the vector
// operations of each SIMD path. fluid_wide_w4.c and fluid_wide_w8.c include this and then the loops, once for each
// width, and the passes pick one by the world's SIMD width, as Box2D's contact solver does: AVX2 at width 8 where the
// CPU has it, otherwise width 4 in SSE2, which wasm builds map to SIMD128, or NEON on 64-bit ARM. Builds without SIMD
// (BOX2D_DISABLE_SIMD, 32-bit ARM) take the density loop's scalar version instead, at width 4, and the pair
// passes the same operations on four plain floats.
//
// Every operation is IEEE single precision per lane, as scalar code is, with no FMA contraction (CMakeLists.txt), so a
// loop gives the same result at every width as long as it adds in the same order.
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

#if !defined( B2_SIMD_NONE )

#if B2_SIMD_WIDTH == 8

// Eight lanes, AVX2. This file is compiled for AVX2 (fluid_wide_w8.c) and only run where the CPU has it.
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

// The smaller and the larger of a and b in each lane
static inline b2fFloatW MinW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_min_ps( a, b );
}

static inline b2fFloatW MaxW( b2fFloatW a, b2fFloatW b )
{
	return _mm256_max_ps( a, b );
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

static inline b2fFloatW MinW( b2fFloatW a, b2fFloatW b )
{
	return vminq_f32( a, b );
}

static inline b2fFloatW MaxW( b2fFloatW a, b2fFloatW b )
{
	return vmaxq_f32( a, b );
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
#if defined( B2_CPU_WASM )
#include <wasm_simd128.h>
#endif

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

static inline b2fFloatW MinW( b2fFloatW a, b2fFloatW b )
{
	return _mm_min_ps( a, b );
}

static inline b2fFloatW MaxW( b2fFloatW a, b2fFloatW b )
{
	return _mm_max_ps( a, b );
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

#else

// No SIMD: four lanes of plain floats, with the same operations, for loops written only for vectors (the pair passes,
// fluid_pairs_wide.inl). Each operation is the scalar one per lane, so the results are those of the SIMD paths. The
// density loop keeps a scalar version of its own.
typedef struct b2fFloatW
{
	float v[4];
} b2fFloatW;
#define B2F_LANES 4

static inline b2fFloatW SplatW( float a )
{
	return ( b2fFloatW ){ { a, a, a, a } };
}

static inline b2fFloatW ZeroW( void )
{
	return SplatW( 0.0f );
}

static inline b2fFloatW LoadW( const float* p )
{
	return ( b2fFloatW ){ { p[0], p[1], p[2], p[3] } };
}

static inline void StoreW( float* p, b2fFloatW a )
{
	memcpy( p, a.v, sizeof( a.v ) );
}

#define B2F_LANEWISE( name, op )                                                                                        \
	static inline b2fFloatW name( b2fFloatW a, b2fFloatW b )                                                             \
	{                                                                                                                    \
		return ( b2fFloatW ){ { a.v[0] op b.v[0], a.v[1] op b.v[1], a.v[2] op b.v[2], a.v[3] op b.v[3] } };             \
	}
B2F_LANEWISE( AddW, + )
B2F_LANEWISE( SubW, - )
B2F_LANEWISE( MulW, * )
B2F_LANEWISE( DivW, / )
#undef B2F_LANEWISE

static inline b2fFloatW SqrtW( b2fFloatW a )
{
	return ( b2fFloatW ){ { sqrtf( a.v[0] ), sqrtf( a.v[1] ), sqrtf( a.v[2] ), sqrtf( a.v[3] ) } };
}

static inline b2fFloatW MinW( b2fFloatW a, b2fFloatW b )
{
	return ( b2fFloatW ){ { a.v[0] < b.v[0] ? a.v[0] : b.v[0], a.v[1] < b.v[1] ? a.v[1] : b.v[1],
						   a.v[2] < b.v[2] ? a.v[2] : b.v[2], a.v[3] < b.v[3] ? a.v[3] : b.v[3] } };
}

static inline b2fFloatW MaxW( b2fFloatW a, b2fFloatW b )
{
	return ( b2fFloatW ){ { a.v[0] > b.v[0] ? a.v[0] : b.v[0], a.v[1] > b.v[1] ? a.v[1] : b.v[1],
						   a.v[2] > b.v[2] ? a.v[2] : b.v[2], a.v[3] > b.v[3] ? a.v[3] : b.v[3] } };
}

static inline int LessW( b2fFloatW a, b2fFloatW b )
{
	return ( a.v[0] < b.v[0] ? 1 : 0 ) | ( a.v[1] < b.v[1] ? 2 : 0 ) | ( a.v[2] < b.v[2] ? 4 : 0 ) | ( a.v[3] < b.v[3] ? 8 : 0 );
}

static inline b2fFloatW KeepW( b2fFloatW a, int mask )
{
	for ( int k = 0; k < 4; ++k )
	{
		a.v[k] = ( mask >> k & 1 ) != 0 ? a.v[k] : 0.0f;
	}
	return a;
}

static inline void OffsetsW( const b2Pos* p, b2fCoord x, b2fCoord y, b2fFloatW* dx, b2fFloatW* dy )
{
	for ( int k = 0; k < 4; ++k )
	{
		dx->v[k] = (float)( p[k].x - x );
		dy->v[k] = (float)( p[k].y - y );
	}
}

#endif
