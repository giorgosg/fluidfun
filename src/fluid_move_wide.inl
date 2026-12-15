// SPDX-License-Identifier: MIT
// The move pass's loop (fluid_solver.c's AccumulateTask and UniformAccumulate) over the pairs the density pass kept for
// a particle, B2_SIMD_WIDTH pairs at a time, with the vector operations of fluid_wide.inl. fluid_wide_w4.c and
// fluid_wide_w8.c compile it once for each width; builds without SIMD take a scalar loop here instead, at width 4.
//
// Every width gives the same moves, bit for bit. Pair p of a particle's list adds into partial sum p mod 8 of each of
// the four sums (move and change of velocity, x and y): width 8 keeps them in one register each, width 4 in two, scalar
// code in eight floats, and all of them combine the eight in one fixed order at the end (CombineSums). A lane past the
// list's end, a pair whose particles lie on top of each other, and viscosity for a pair that does not approach add
// zero, which leaves a sum as it was. The rest is per lane what the scalar loop does.
//
// A lane's neighbour is read through the pair list, its fields loaded one lane at a time into the vector; AVX2's gathers
// were slower on a Zen+. Unlike the density pass's candidates, which mostly fall out of reach, every lane here is a kept
// pair with about 40 operations and two divides, so loading lanes one at a time pays: on a Zen+ at one worker the pass
// took 42-45% less time than the scalar loop with one running sum at width 8 with sizes that vary (34% with two
// liquids) and 51-52% less with uniform sizes; 8-25% and 58% less at width 4 (findings 126). Each pair divides twice, 1 / l and 1 / ( si + sj ), and
// multiplies by them; the two divides do not wait on each other.
//
// Willis et al. 2018 (SWIFT's SPH loops, arXiv:1804.06231) vectorize the force loop as they do the density loop; their
// pseudo-Verlet lists keep candidates, not pairs, so reading neighbours through a pair list here is our own.

// Pair p of the list adds into sum p mod 8, so a chunk of pairs starts at a multiple of 8, as each row's run does in
// the density pass
_Static_assert( B2F_PAIRS_PER_PARTICLE % 8 == 0, "the move pass reads the pair list eight pairs at a time" );

// The loops keep vectors in structs, which MSVC pads to the vectors' alignment and warns about (C4324), an error in CI
#if defined( _MSC_VER )
#pragma warning( push )
#pragma warning( disable : 4324 )
#endif

#if defined( B2_SIMD_NONE )

// Scalar: one pair at a time, into the same eight sums
void B2F_WIDE( b2fMove )( const b2fFluid* f, int i, float dt, float step, float out[4] )
{
	b2fCoord x = f->pos[i].x, y = f->pos[i].y;
	float si = f->size[i], pressure = f->pressure[i], nearPressure = f->nearPressure[i], vx = f->vx[i], vy = f->vy[i];
	float mx[8] = { 0 }, my[8] = { 0 }, ux[8] = { 0 }, uy[8] = { 0 };
	const b2fLiquidPair* row = f->liquidPairs[f->liquid[i]];
	const b2fPair* pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * i;
	for ( int p = 0, n = f->pairCount[i]; p < n; ++p )
	{
		int j = pairs[p].j;
		float l = pairs[p].l;
		float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y ), d2 = dx * dx + dy * dy;
		if ( d2 > 1e-12f )
		{
			const b2fLiquidPair* pair = row + f->liquid[j];
			float sj = f->size[j], h = b2fLatticeSize( si + sj ), s = 1.0f / ( si + sj ), rl = 1.0f / l;
			float ih = B2F_REST_PITCH * s, t = 2.0f * sj * s;
			float q = 1.0f - l * ih, w = pair->weight * t * t;
			float pull = pair->cohesion * step * h * h * q * ( 1.0f - 2.0f * q );
			float d = 0.5f * w * ( ( pressure + f->pressure[j] ) * q + ( nearPressure + f->nearPressure[j] ) * q * q - pull ) * ( ih * rl );
			int k = p & 7;
			mx[k] -= d * dx;
			my[k] -= d * dy;
			float u = ( ( vx - f->vx[j] ) * dx + ( vy - f->vy[j] ) * dy ) * rl;
			if ( u > 0.0f )
			{
				float impulse = 0.5f * w * dt * q * ( pair->viscosity * u + pair->quadraticViscosity * u * u ) * rl;
				ux[k] -= impulse * dx;
				uy[k] -= impulse * dy;
			}
		}
	}
	out[0] = CombineSums( mx );
	out[1] = CombineSums( my );
	out[2] = CombineSums( ux );
	out[3] = CombineSums( uy );
}

void B2F_WIDE( b2fUniformMove )( const b2fFluid* f, int i, const b2fUniformMove* m, float out[4] )
{
	b2fCoord x = f->pos[i].x, y = f->pos[i].y;
	float rhoI = f->rho[i], nearI = f->rhoNear[i], vx = f->vx[i], vy = f->vy[i];
	float pressureI = rhoI - m->single > 0.0f ? rhoI - m->single : m->tensile * ( rhoI - m->single );
	float mx[8] = { 0 }, my[8] = { 0 }, ux[8] = { 0 }, uy[8] = { 0 };
	const b2fPair* pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * i;
	for ( int p = 0, n = f->pairCount[i]; p < n; ++p )
	{
		int j = pairs[p].j;
		float l = pairs[p].l;
		float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y ), d2 = dx * dx + dy * dy;
		if ( d2 > 1e-12f )
		{
			float q = 1.0f - l * m->inv, rl = 1.0f / l;
			float e = f->rho[j] - m->single;
			float excess = m->clamped ? pressureI + ( e > 0.0f ? e : m->tensile * e ) : rhoI + f->rho[j] - m->rest;
			float pull = m->pullScale * q * ( 1.0f - 2.0f * q );
			float d = 0.5f * ( m->scale * excess * q + m->nearScale * ( nearI + f->rhoNear[j] ) * q * q - pull ) * rl;
			int k = p & 7;
			mx[k] -= d * dx;
			my[k] -= d * dy;
			float u = ( ( vx - f->vx[j] ) * dx + ( vy - f->vy[j] ) * dy ) * rl;
			if ( m->viscous && u > 0.0f )
			{
				float impulse = 0.5f * m->dt * q * ( m->sigma * u + m->beta * u * u ) * rl;
				ux[k] -= impulse * dx;
				uy[k] -= impulse * dy;
			}
		}
	}
	out[0] = CombineSums( mx );
	out[1] = CombineSums( my );
	out[2] = CombineSums( ux );
	out[3] = CombineSums( uy );
}

#else

// A chunk's lanes: their neighbours (particle i itself past the list's end, where the lane is off) and distances
typedef struct b2fMoveLanes
{
	int j[B2F_LANES];
	int on;
	b2fFloatW l;
} b2fMoveLanes;

static inline b2fMoveLanes PairLanes( const b2fPair* pairs, int p0, int n, int i )
{
	b2fMoveLanes lanes;
	int count = n - p0 < B2F_LANES ? n - p0 : B2F_LANES;
	lanes.on = ( 1 << count ) - 1;
#if B2F_LANES == 8
	// Eight {j, l} pairs in two loads, which stay inside the particle's B2F_PAIRS_PER_PARTICLE slots, split into j and
	// l: the shuffles work within 128-bit halves, giving lanes 0 1 4 5 2 3 6 7, which the permute puts back in order.
	// Filling the lanes one at a time and loading them stalled on store forwarding.
	__m256 a = _mm256_loadu_ps( (const float*)( pairs + p0 ) ), b = _mm256_loadu_ps( (const float*)( pairs + p0 + 4 ) );
	__m256 js = _mm256_shuffle_ps( a, b, _MM_SHUFFLE( 2, 0, 2, 0 ) ), ls = _mm256_shuffle_ps( a, b, _MM_SHUFFLE( 3, 1, 3, 1 ) );
	__m256i index = _mm256_castpd_si256( _mm256_permute4x64_pd( _mm256_castps_pd( js ), _MM_SHUFFLE( 3, 1, 2, 0 ) ) );
	__m256 l = _mm256_castpd_ps( _mm256_permute4x64_pd( _mm256_castps_pd( ls ), _MM_SHUFFLE( 3, 1, 2, 0 ) ) );
	__m256i live = _mm256_cmpgt_epi32( _mm256_set1_epi32( count ), _mm256_setr_epi32( 0, 1, 2, 3, 4, 5, 6, 7 ) );
	_mm256_storeu_si256( (__m256i*)lanes.j, _mm256_blendv_epi8( _mm256_set1_epi32( i ), index, live ) );
	lanes.l = _mm256_blendv_ps( _mm256_set1_ps( 1.0f ), l, _mm256_castsi256_ps( live ) );
#else
	float l[4];
	for ( int k = 0; k < 4; ++k )
	{
		lanes.j[k] = k < count ? pairs[p0 + k].j : i;
		l[k] = k < count ? pairs[p0 + k].l : 1.0f;
	}
#if defined( B2_SIMD_NEON )
	float32x4_t v = vdupq_n_f32( l[0] );
	v = vsetq_lane_f32( l[1], v, 1 );
	v = vsetq_lane_f32( l[2], v, 2 );
	lanes.l = vsetq_lane_f32( l[3], v, 3 );
#else
	lanes.l = _mm_setr_ps( l[0], l[1], l[2], l[3] );
#endif
#endif
	return lanes;
}

// A field of each lane's neighbour, loaded one lane at a time. AVX2's gathers took about a third longer on a Zen+
// (findings 126), and filling an array and loading it stalls on store forwarding.
static inline b2fFloatW GatherW( const float* base, const b2fMoveLanes* lanes )
{
	const int* j = lanes->j;
#if B2F_LANES == 8
	return _mm256_setr_ps( base[j[0]], base[j[1]], base[j[2]], base[j[3]], base[j[4]], base[j[5]], base[j[6]], base[j[7]] );
#elif defined( B2_SIMD_NEON )
	float32x4_t a = vdupq_n_f32( base[j[0]] );
	a = vsetq_lane_f32( base[j[1]], a, 1 );
	a = vsetq_lane_f32( base[j[2]], a, 2 );
	return vsetq_lane_f32( base[j[3]], a, 3 );
#else
	return _mm_setr_ps( base[j[0]], base[j[1]], base[j[2]], base[j[3]] );
#endif
}

// The offsets from (x, y) of each lane's neighbour, taken in double and rounded in large worlds, as the scalar loop does
static inline void NeighbourOffsets( const b2fFluid* f, const b2fMoveLanes* lanes, b2fCoord x, b2fCoord y, b2fFloatW* dx, b2fFloatW* dy )
{
	const int* j = lanes->j;
	const b2Pos* p = f->pos;
#if B2F_LANES == 8
	*dx = _mm256_setr_ps( (float)( p[j[0]].x - x ), (float)( p[j[1]].x - x ), (float)( p[j[2]].x - x ), (float)( p[j[3]].x - x ),
						  (float)( p[j[4]].x - x ), (float)( p[j[5]].x - x ), (float)( p[j[6]].x - x ), (float)( p[j[7]].x - x ) );
	*dy = _mm256_setr_ps( (float)( p[j[0]].y - y ), (float)( p[j[1]].y - y ), (float)( p[j[2]].y - y ), (float)( p[j[3]].y - y ),
						  (float)( p[j[4]].y - y ), (float)( p[j[5]].y - y ), (float)( p[j[6]].y - y ), (float)( p[j[7]].y - y ) );
#elif defined( B2_SIMD_NEON )
	float32x4_t ax = vdupq_n_f32( (float)( p[j[0]].x - x ) ), ay = vdupq_n_f32( (float)( p[j[0]].y - y ) );
	ax = vsetq_lane_f32( (float)( p[j[1]].x - x ), ax, 1 );
	ay = vsetq_lane_f32( (float)( p[j[1]].y - y ), ay, 1 );
	ax = vsetq_lane_f32( (float)( p[j[2]].x - x ), ax, 2 );
	ay = vsetq_lane_f32( (float)( p[j[2]].y - y ), ay, 2 );
	*dx = vsetq_lane_f32( (float)( p[j[3]].x - x ), ax, 3 );
	*dy = vsetq_lane_f32( (float)( p[j[3]].y - y ), ay, 3 );
#else
	*dx = _mm_setr_ps( (float)( p[j[0]].x - x ), (float)( p[j[1]].x - x ), (float)( p[j[2]].x - x ), (float)( p[j[3]].x - x ) );
	*dy = _mm_setr_ps( (float)( p[j[0]].y - y ), (float)( p[j[1]].y - y ), (float)( p[j[2]].y - y ), (float)( p[j[3]].y - y ) );
#endif
}

// e where e > 0, otherwise t e: TensileClamp per lane
static inline b2fFloatW TensileW( b2fFloatW e, b2fFloatW t )
{
#if B2F_LANES == 8
	return _mm256_blendv_ps( _mm256_mul_ps( t, e ), e, _mm256_cmp_ps( e, _mm256_setzero_ps(), _CMP_GT_OQ ) );
#elif defined( B2_SIMD_NEON )
	return vbslq_f32( vcgtq_f32( e, vdupq_n_f32( 0.0f ) ), e, vmulq_f32( t, e ) );
#else
	__m128 positive = _mm_cmpgt_ps( e, _mm_setzero_ps() );
	return _mm_or_ps( _mm_and_ps( positive, e ), _mm_andnot_ps( positive, _mm_mul_ps( t, e ) ) );
#endif
}

// The liquid pair table's entries for each lane's neighbour: the row of particle i's liquid, at each neighbour's
// liquid. With one liquid every particle has the same one.
static inline void PairTable( const b2fFluid* f, const b2fLiquidPair* row, const b2fMoveLanes* lanes, bool oneLiquid, b2fFloatW* cohesion,
							  b2fFloatW* weight, b2fFloatW* viscosity, b2fFloatW* quadratic )
{
	if ( oneLiquid )
	{
		const b2fLiquidPair* pair = row + f->liquid[lanes->j[0]];
		*cohesion = SplatW( pair->cohesion );
		*weight = SplatW( pair->weight );
		*viscosity = SplatW( pair->viscosity );
		*quadratic = SplatW( pair->quadraticViscosity );
		return;
	}
	_Static_assert( sizeof( b2fLiquidPair ) == 4 * sizeof( float ), "a table entry is four floats" );
#if B2F_LANES == 8
	// Each lane's entry loaded whole, then transposed
	__m128 r[8];
	for ( int k = 0; k < 8; ++k )
	{
		r[k] = _mm_loadu_ps( &row[f->liquid[lanes->j[k]]].cohesion );
	}
	__m256 t0 = _mm256_insertf128_ps( _mm256_castps128_ps256( r[0] ), r[4], 1 ), t1 = _mm256_insertf128_ps( _mm256_castps128_ps256( r[1] ), r[5], 1 );
	__m256 t2 = _mm256_insertf128_ps( _mm256_castps128_ps256( r[2] ), r[6], 1 ), t3 = _mm256_insertf128_ps( _mm256_castps128_ps256( r[3] ), r[7], 1 );
	__m256d u0 = _mm256_castps_pd( _mm256_unpacklo_ps( t0, t1 ) ), u1 = _mm256_castps_pd( _mm256_unpackhi_ps( t0, t1 ) );
	__m256d u2 = _mm256_castps_pd( _mm256_unpacklo_ps( t2, t3 ) ), u3 = _mm256_castps_pd( _mm256_unpackhi_ps( t2, t3 ) );
	*cohesion = _mm256_castpd_ps( _mm256_unpacklo_pd( u0, u2 ) );
	*weight = _mm256_castpd_ps( _mm256_unpackhi_pd( u0, u2 ) );
	*viscosity = _mm256_castpd_ps( _mm256_unpacklo_pd( u1, u3 ) );
	*quadratic = _mm256_castpd_ps( _mm256_unpackhi_pd( u1, u3 ) );
#else
	float c[4], w[4], v[4], q[4];
	for ( int k = 0; k < 4; ++k )
	{
		const b2fLiquidPair* pair = row + f->liquid[lanes->j[k]];
		c[k] = pair->cohesion, w[k] = pair->weight, v[k] = pair->viscosity, q[k] = pair->quadraticViscosity;
	}
	*cohesion = LoadW( c );
	*weight = LoadW( w );
	*viscosity = LoadW( v );
	*quadratic = LoadW( q );
#endif
}

// What a particle's move loop carries from chunk to chunk: its own fields, splatted
typedef struct b2fMoveLoop
{
	const b2fFluid* f;
	const b2fPair* pairs;
	const b2fLiquidPair* row;
	int i, n;
	bool oneLiquid;
	b2fCoord x, y;
	b2fFloatW si, pressure, nearPressure, vx, vy, dt, step;
} b2fMoveLoop;

// The four sums of one register set
typedef struct b2fMoveSums
{
	b2fFloatW mx, my, ux, uy;
} b2fMoveSums;

// Adds the pairs of lanes in mask, d along (dx, dy), into a sum: off lanes add zero
static inline b2fFloatW SubtractAlong( b2fFloatW sum, b2fFloatW d, int mask, b2fFloatW along )
{
	return SubW( sum, MulW( KeepW( d, mask ), along ) );
}

static inline void MoveChunk( const b2fMoveLoop* m, int p0, b2fMoveSums* sums )
{
	const b2fFluid* f = m->f;
	b2fMoveLanes lanes = PairLanes( m->pairs, p0, m->n, m->i );
	b2fFloatW dx, dy;
	NeighbourOffsets( f, &lanes, m->x, m->y, &dx, &dy );
	b2fFloatW d2 = AddW( MulW( dx, dx ), MulW( dy, dy ) );
	int on = LessW( SplatW( 1e-12f ), d2 ) & lanes.on;
	if ( on == 0 )
	{
		return;
	}
	b2fFloatW cohesion, weight, viscosity, quadratic;
	PairTable( f, m->row, &lanes, m->oneLiquid, &cohesion, &weight, &viscosity, &quadratic );
	b2fFloatW sj = GatherW( f->size, &lanes ), one = SplatW( 1.0f ), l = lanes.l;
	b2fFloatW sum = AddW( m->si, sj ), h = MulW( SplatW( 1.0f / B2F_REST_PITCH ), sum );
	b2fFloatW s = DivW( one, sum ), rl = DivW( one, l );
	b2fFloatW ih = MulW( SplatW( B2F_REST_PITCH ), s ), t = MulW( MulW( SplatW( 2.0f ), sj ), s );
	b2fFloatW q = SubW( one, MulW( l, ih ) ), w = MulW( MulW( weight, t ), t );
	b2fFloatW pull = MulW( MulW( MulW( MulW( MulW( cohesion, m->step ), h ), h ), q ), SubW( one, MulW( SplatW( 2.0f ), q ) ) );
	b2fFloatW pj = GatherW( f->pressure, &lanes ), nj = GatherW( f->nearPressure, &lanes );
	b2fFloatW e = SubW( AddW( MulW( AddW( m->pressure, pj ), q ), MulW( MulW( AddW( m->nearPressure, nj ), q ), q ) ), pull );
	b2fFloatW d = MulW( MulW( MulW( SplatW( 0.5f ), w ), e ), MulW( ih, rl ) );
	sums->mx = SubtractAlong( sums->mx, d, on, dx );
	sums->my = SubtractAlong( sums->my, d, on, dy );
	b2fFloatW vxj = GatherW( f->vx, &lanes ), vyj = GatherW( f->vy, &lanes );
	b2fFloatW u = MulW( AddW( MulW( SubW( m->vx, vxj ), dx ), MulW( SubW( m->vy, vyj ), dy ) ), rl );
	int approach = LessW( ZeroW(), u ) & on;
	if ( approach != 0 )
	{
		b2fFloatW impulse = MulW( MulW( MulW( MulW( MulW( SplatW( 0.5f ), w ), m->dt ), q ), AddW( MulW( viscosity, u ), MulW( MulW( quadratic, u ), u ) ) ), rl );
		sums->ux = SubtractAlong( sums->ux, impulse, approach, dx );
		sums->uy = SubtractAlong( sums->uy, impulse, approach, dy );
	}
}

// Both loops take a particle's pairs eight a step: one chunk at width 8, two at width 4, the second into the second set
// of registers, so that pair p lands in sum p mod 8 either way
#if B2F_LANES == 8
#define B2F_SECOND_PAIRS( call )
#else
#define B2F_SECOND_PAIRS( call )                                                                                       \
	if ( p0 + 4 < n )                                                                                                    \
	{                                                                                                                    \
		call;                                                                                                            \
	}
#endif

// The four sums' eight partial sums, from one register set at width 8 or two at width 4, combined in the fixed order
static inline void StoreMove( const b2fMoveSums* a, const b2fMoveSums* b, float out[4] )
{
	float p[4][8];
	StoreW( p[0], a->mx );
	StoreW( p[1], a->my );
	StoreW( p[2], a->ux );
	StoreW( p[3], a->uy );
#if B2F_LANES == 4
	StoreW( p[0] + 4, b->mx );
	StoreW( p[1] + 4, b->my );
	StoreW( p[2] + 4, b->ux );
	StoreW( p[3] + 4, b->uy );
#else
	(void)b;
#endif
	for ( int k = 0; k < 4; ++k )
	{
		out[k] = CombineSums( p[k] );
	}
}

void B2F_WIDE( b2fMove )( const b2fFluid* f, int i, float dt, float step, float out[4] )
{
	b2fMoveLoop m = {
		.f = f,
		.pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * i,
		.row = f->liquidPairs[f->liquid[i]],
		.i = i,
		.n = f->pairCount[i],
		.oneLiquid = f->liquidCount <= 1,
		.x = f->pos[i].x,
		.y = f->pos[i].y,
		.si = SplatW( f->size[i] ),
		.pressure = SplatW( f->pressure[i] ),
		.nearPressure = SplatW( f->nearPressure[i] ),
		.vx = SplatW( f->vx[i] ),
		.vy = SplatW( f->vy[i] ),
		.dt = SplatW( dt ),
		.step = SplatW( step ),
	};
	b2fMoveSums a = { ZeroW(), ZeroW(), ZeroW(), ZeroW() }, b = a;
	for ( int p0 = 0, n = m.n; p0 < n; p0 += 8 )
	{
		MoveChunk( &m, p0, &a );
		B2F_SECOND_PAIRS( MoveChunk( &m, p0 + 4, &b ) )
	}
	StoreMove( &a, &b, out );
}

// What a particle's uniform move loop carries from chunk to chunk: its own fields and the liquid's settings, splatted
typedef struct b2fUniformMoveLoop
{
	const b2fFluid* f;
	const b2fPair* pairs;
	int i, n;
	bool clamped, viscous;
	b2fCoord x, y;
	b2fFloatW rhoI, nearI, pressureI, vx, vy;
	b2fFloatW inv, scale, nearScale, rest, single, tensile, pullScale, sigma, beta, dt;
} b2fUniformMoveLoop;

static inline void UniformMoveChunk( const b2fUniformMoveLoop* m, int p0, b2fMoveSums* sums )
{
	const b2fFluid* f = m->f;
	b2fMoveLanes lanes = PairLanes( m->pairs, p0, m->n, m->i );
	b2fFloatW dx, dy;
	NeighbourOffsets( f, &lanes, m->x, m->y, &dx, &dy );
	b2fFloatW d2 = AddW( MulW( dx, dx ), MulW( dy, dy ) );
	int on = LessW( SplatW( 1e-12f ), d2 ) & lanes.on;
	if ( on == 0 )
	{
		return;
	}
	b2fFloatW one = SplatW( 1.0f ), l = lanes.l;
	b2fFloatW q = SubW( one, MulW( l, m->inv ) ), rl = DivW( one, l );
	b2fFloatW rhoJ = GatherW( f->rho, &lanes ), nearJ = GatherW( f->rhoNear, &lanes );
	b2fFloatW excess = m->clamped ? AddW( m->pressureI, TensileW( SubW( rhoJ, m->single ), m->tensile ) ) : SubW( AddW( m->rhoI, rhoJ ), m->rest );
	b2fFloatW pull = MulW( MulW( m->pullScale, q ), SubW( one, MulW( SplatW( 2.0f ), q ) ) );
	b2fFloatW e = SubW( AddW( MulW( MulW( m->scale, excess ), q ), MulW( MulW( MulW( m->nearScale, AddW( m->nearI, nearJ ) ), q ), q ) ), pull );
	b2fFloatW d = MulW( MulW( SplatW( 0.5f ), e ), rl );
	sums->mx = SubtractAlong( sums->mx, d, on, dx );
	sums->my = SubtractAlong( sums->my, d, on, dy );
	if ( m->viscous == false )
	{
		return;
	}
	b2fFloatW vxj = GatherW( f->vx, &lanes ), vyj = GatherW( f->vy, &lanes );
	b2fFloatW u = MulW( AddW( MulW( SubW( m->vx, vxj ), dx ), MulW( SubW( m->vy, vyj ), dy ) ), rl );
	int approach = LessW( ZeroW(), u ) & on;
	if ( approach != 0 )
	{
		b2fFloatW impulse = MulW( MulW( MulW( MulW( SplatW( 0.5f ), m->dt ), q ), AddW( MulW( m->sigma, u ), MulW( MulW( m->beta, u ), u ) ) ), rl );
		sums->ux = SubtractAlong( sums->ux, impulse, approach, dx );
		sums->uy = SubtractAlong( sums->uy, impulse, approach, dy );
	}
}

void B2F_WIDE( b2fUniformMove )( const b2fFluid* f, int i, const b2fUniformMove* m, float out[4] )
{
	float rhoI = f->rho[i], e = rhoI - m->single;
	b2fUniformMoveLoop u = {
		.f = f,
		.pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * i,
		.i = i,
		.n = f->pairCount[i],
		.clamped = m->clamped,
		.viscous = m->viscous,
		.x = f->pos[i].x,
		.y = f->pos[i].y,
		.rhoI = SplatW( rhoI ),
		.nearI = SplatW( f->rhoNear[i] ),
		.pressureI = SplatW( e > 0.0f ? e : m->tensile * e ),
		.vx = SplatW( f->vx[i] ),
		.vy = SplatW( f->vy[i] ),
		.inv = SplatW( m->inv ),
		.scale = SplatW( m->scale ),
		.nearScale = SplatW( m->nearScale ),
		.rest = SplatW( m->rest ),
		.single = SplatW( m->single ),
		.tensile = SplatW( m->tensile ),
		.pullScale = SplatW( m->pullScale ),
		.sigma = SplatW( m->sigma ),
		.beta = SplatW( m->beta ),
		.dt = SplatW( m->dt ),
	};
	b2fMoveSums a = { ZeroW(), ZeroW(), ZeroW(), ZeroW() }, b = a;
	for ( int p0 = 0, n = u.n; p0 < n; p0 += 8 )
	{
		UniformMoveChunk( &u, p0, &a );
		B2F_SECOND_PAIRS( UniformMoveChunk( &u, p0 + 4, &b ) )
	}
	StoreMove( &a, &b, out );
}

#endif

#if defined( _MSC_VER )
#pragma warning( pop )
#endif
