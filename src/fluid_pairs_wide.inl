// SPDX-License-Identifier: MIT
// The pair passes' loops (fluid_solver.c's RelaxPairs) over one chunk of awake particles, B2_SIMD_WIDTH lanes at a time,
// with the vector operations of fluid_wide.inl. fluid_wide_w4.c and fluid_wide_w8.c compile them once for each width,
// and builds without SIMD at width 4 on plain floats.
//
// Each pair of awake particles is found once, by the one earlier in the sorted order, in the later half of its window:
// the rest of its own row of cells after it, then the rows above. Particles are sorted by cell along rows, so the rest of
// a row is the particles after it in the run, and the earlier particle of a pair within reach always has the later one
// there. The search packs the pairs into the chunk's lists in candidate order, which is the same at every width. The
// density loop then works each pair's density out once and adds it to both particles' sums: the earlier particle's in
// eight partial sums, pair p into sum p mod 8, combined in one fixed order (CombineSums); the later particle's in the
// chunk's sums, pair by pair in list order. The move loop does the same with the moves, reading each neighbour's pressure,
// near pressure and velocity as one 16-byte load, and sums the earlier particle's eight pairs at a time in a fixed tree.
//
// With sizes that vary each particle searches its own window, and each pair goes by its own reach, from the two sizes,
// which is the same from either particle; the lists keep the other particle's size too. Each side weighs the pair by
// its own share of it (SizedDensityLanes, MoveLanes). Liquid of one size keeps the loops it had, unchanged. So do, in a
// fluid where sizes vary, the particles whose pairs are all of the finest size, and among several liquids those whose
// pairs are all of their own do not look each pair's terms up (PlainLoops). Most of a large pool of one size beside an
// adaptive one, or of another liquid, takes these.
//
// Every width gives the same bits. A pair's terms are per lane what scalar code does, with no FMA contraction
// (CMakeLists.txt), and both loops work whole groups of eight pairs, the lanes past a particle's last pair masked to
// zero: their reads land on the next particle's pairs or the B2F_PAIR_PAD entries that end every list, and they add
// their zeros to those pairs' particles, lane by lane in order, at every width. Adding zero leaves a sum as it was.
// So width 4 skips the second half of a group with no pair in it.
//
// The lists can serve the substeps after the one that made them (b2FluidDef::searchSubSteps). They then also hold the
// pairs that may come within reach by the last of those, which add zero until they do, and the later substeps work the
// offsets out again from where the particles are (ChunkDensity's again).

// The loops keep vectors in arrays, which MSVC pads to the vectors' alignment and warns about (C4324), an error in CI
#if defined( _MSC_VER )
#pragma warning( push )
#pragma warning( disable : 4324 )
#endif

// The positions of the candidates j0 onwards of a run ending at end: in place where the run's lanes stay inside the
// particle arrays, which hold capacity + 1 particles (inPlace, decided once a run), otherwise copied, with the first
// candidate in the lanes past the run. Their sizes the same way, into sizeCopy.
static inline const b2Pos* PairCandidates( const b2fFluid* f, int j0, int end, bool inPlace, b2Pos* copy, float* sizeCopy )
{
	if ( inPlace )
	{
		return f->pos + j0;
	}
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		int j = j0 + k < end ? j0 + k : j0;
		copy[k] = f->pos[j];
		sizeCopy[k] = f->size[j];
	}
	return copy;
}

// The lanes of mask whose liquids push on each other: since a liquid pushes on another if and only if the other pushes
// on it, one test serves both particles of the pair
static inline int PairSeen( const b2fFluid* f, b2fLiquidSet sees, int j0, int mask )
{
	int seen = mask;
	for ( int bits = mask; bits != 0; bits &= bits - 1 )
	{
		int k = (int)b2CTZ32( (uint32_t)bits );
		seen &= ( ( sees >> f->liquid[j0 + k] ) & 1u ) != 0 ? ~0 : ~( 1 << k );
	}
	return seen;
}

// Inlined with inPlace fixed, so the rare copy is a loop of its own
#define B2F_FORCE_INLINE_RUN B2_FORCE_INLINE

#if B2F_LANES == 8

// The set lanes of each 4-bit mask in order, a byte each, for packing eight lanes by a permute
static const uint32_t b2fNibbleLanes[16] = {
	0x00000000u, 0x00000000u, 0x00000001u, 0x00000100u, 0x00000002u, 0x00000200u, 0x00000201u, 0x00020100u,
	0x00000003u, 0x00000300u, 0x00000301u, 0x00030100u, 0x00000302u, 0x00030200u, 0x00030201u, 0x03020100u,
};

#elif ( defined( B2_CPU_WASM ) && defined( B2_SIMD_SSE2 ) ) || defined( B2_SIMD_NEON )

// The set lanes of each 4-bit mask in order, as the bytes that move them to the front, for packing four lanes by a byte
// shuffle. x86 below AVX2 has none in SSE2, and packs lane by lane.
#define L0 0, 1, 2, 3
#define L1 4, 5, 6, 7
#define L2 8, 9, 10, 11
#define L3 12, 13, 14, 15
static const uint8_t b2fPackBytes[16][16] = {
	{ L0, L0, L0, L0 }, { L0, L0, L0, L0 }, { L1, L0, L0, L0 }, { L0, L1, L0, L0 }, { L2, L0, L0, L0 }, { L0, L2, L0, L0 },
	{ L1, L2, L0, L0 }, { L0, L1, L2, L0 }, { L3, L0, L0, L0 }, { L0, L3, L0, L0 }, { L1, L3, L0, L0 }, { L0, L1, L3, L0 },
	{ L2, L3, L0, L0 }, { L0, L2, L3, L0 }, { L1, L2, L3, L0 }, { L0, L1, L2, L3 },
};
#undef L0
#undef L1
#undef L2
#undef L3

#endif

// A chunk's lists and what the search reads, copied out of the chunk and the fluid: the vector stores may alias anything,
// so fields read through pointers would be read again after every store
typedef struct b2fPairLists
{
	int* j;
	float *x, *y, *l, *s;
	int first, capacity;
} b2fPairLists;

typedef struct b2fPairSearchArea
{
	const b2fGrid* grid;
	const b2Pos* pos;
	const int* start;
	const unsigned char* liquid;
	const float* size;
	const int* windows;	 // each particle's window with sizes that vary, otherwise NULL
	const int* closing;	 // cells each particle searches past its window (b2fFindClosing), or NULL
	int width, window, particleRoom;
	float radius;	 // with uniform sizes, the reach the search keeps pairs within
	float ahead;	 // seconds until the last substep the lists serve
	bool trim;
} b2fPairSearchArea;

// Appends the pairs of the lanes in mask to the lists, at n, in lane order, with their sizes sj if sized, and returns the
// new count. Room for B2F_LANES more is kept.
B2_FORCE_INLINE int PackPairs( b2fPairLists c, int n, int j0, int mask, b2fFloatW dx, b2fFloatW dy, bool sized, b2fFloatW sj )
{
	int first = j0 - c.first;
#if B2F_LANES == 8
	int low = mask & 15, lowCount = b2PopCount64( (uint64_t)low );
	uint64_t lanes = b2fNibbleLanes[low] | (uint64_t)( b2fNibbleLanes[mask >> 4] + 0x04040404u ) << ( 8 * lowCount );
	__m256i perm = _mm256_cvtepu8_epi32( _mm_loadl_epi64( (const __m128i*)&lanes ) );
	_mm256_storeu_si256( (__m256i*)( c.j + n ), _mm256_add_epi32( perm, _mm256_set1_epi32( first ) ) );
	_mm256_storeu_ps( c.x + n, _mm256_permutevar8x32_ps( dx, perm ) );
	_mm256_storeu_ps( c.y + n, _mm256_permutevar8x32_ps( dy, perm ) );
	if ( sized )
	{
		_mm256_storeu_ps( c.s + n, _mm256_permutevar8x32_ps( sj, perm ) );
	}
	return n + b2PopCount64( (uint64_t)mask );
#elif defined( B2_CPU_WASM ) && defined( B2_SIMD_SSE2 )
	v128_t perm = wasm_v128_load( b2fPackBytes[mask] );
	v128_t lanes = wasm_i32x4_add( wasm_i32x4_make( 0, 1, 2, 3 ), wasm_i32x4_splat( first ) );
	wasm_v128_store( c.j + n, wasm_i8x16_swizzle( lanes, perm ) );
	wasm_v128_store( c.x + n, wasm_i8x16_swizzle( (v128_t)dx, perm ) );
	wasm_v128_store( c.y + n, wasm_i8x16_swizzle( (v128_t)dy, perm ) );
	if ( sized )
	{
		wasm_v128_store( c.s + n, wasm_i8x16_swizzle( (v128_t)sj, perm ) );
	}
	return n + b2PopCount64( (uint64_t)mask );
#elif defined( B2_SIMD_NEON )
	uint8x16_t perm = vld1q_u8( b2fPackBytes[mask] );
	static const int32_t order[4] = { 0, 1, 2, 3 };
	int32x4_t lanes = vaddq_s32( vld1q_s32( order ), vdupq_n_s32( first ) );
	vst1q_s32( c.j + n, vreinterpretq_s32_u8( vqtbl1q_u8( vreinterpretq_u8_s32( lanes ), perm ) ) );
	vst1q_f32( c.x + n, vreinterpretq_f32_u8( vqtbl1q_u8( vreinterpretq_u8_f32( dx ), perm ) ) );
	vst1q_f32( c.y + n, vreinterpretq_f32_u8( vqtbl1q_u8( vreinterpretq_u8_f32( dy ), perm ) ) );
	if ( sized )
	{
		vst1q_f32( c.s + n, vreinterpretq_f32_u8( vqtbl1q_u8( vreinterpretq_u8_f32( sj ), perm ) ) );
	}
	return n + b2PopCount64( (uint64_t)mask );
#else
	float xs[B2F_LANES], ys[B2F_LANES], ss[B2F_LANES];
	StoreW( xs, dx );
	StoreW( ys, dy );
	if ( sized )
	{
		StoreW( ss, sj );
	}
	// Every lane is written, and only one that is kept moves the end on: which lanes are is too random to branch on
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		c.j[n] = first + k;
		c.x[n] = xs[k];
		c.y[n] = ys[k];
		if ( sized )
		{
			c.s[n] = ss[k];
		}
		n += mask >> k & 1;
	}
	return n;
#endif
}

// How close particle i and the lanes from j0 on, of left in the run, at offsets dx and dy, come in the next ahead seconds
// at the velocities they have now, squared: the nearer of now and then, or with fast, for those that may pass each other
// in between, the nearest on the way
static inline b2fFloatW MeetingDistance( const b2fFluid* f, int i, int j0, int left, bool inPlace, float ahead, bool fast, b2fFloatW dx,
										 b2fFloatW dy )
{
	float copyX[B2F_LANES], copyY[B2F_LANES];
	const float *vx = f->vx + j0, *vy = f->vy + j0;
	if ( inPlace == false )
	{
		for ( int k = 0; k < B2F_LANES; ++k )
		{
			int j = k < left ? j0 + k : j0;
			copyX[k] = f->vx[j], copyY[k] = f->vy[j];
		}
		vx = copyX, vy = copyY;
	}
	b2fFloatW t = SplatW( ahead );
	b2fFloatW mx = MulW( t, SubW( LoadW( vx ), SplatW( f->vx[i] ) ) ), my = MulW( t, SubW( LoadW( vy ), SplatW( f->vy[i] ) ) );
	if ( fast == false )
	{
		b2fFloatW ex = AddW( dx, mx ), ey = AddW( dy, my );
		return MinW( AddW( MulW( dx, dx ), MulW( dy, dy ) ), AddW( MulW( ex, ex ), MulW( ey, ey ) ) );
	}
	// The share of the way they are nearest at. The tiny number keeps two that move alike from dividing by zero.
	b2fFloatW m2 = AddW( AddW( MulW( mx, mx ), MulW( my, my ) ), SplatW( FLT_MIN ) );
	b2fFloatW s = DivW( SubW( ZeroW(), AddW( MulW( dx, mx ), MulW( dy, my ) ) ), m2 );
	s = MinW( MaxW( s, ZeroW() ), SplatW( 1.0f ) );
	b2fFloatW x = AddW( dx, MulW( s, mx ) ), y = AddW( dy, MulW( s, my ) );
	return AddW( MulW( x, x ), MulW( y, y ) );
}

// The candidates j0 to end - 1 of a run within reach of particle i, at at, appended to the lists from n on, with the
// positions read in place or copied. Returns the new count, or -1 when the lists ran out of room. With sizes that vary
// (sized), each lane's reach is the pair's own, the two sizes' sum on the lattice, worked out as the density pass with both
// sides did (fluid_density_wide.inl's DensityChunk), and the same from either particle, as is the distance; h2 is then
// that reach over the two sizes' sum, otherwise the reach squared. Lists that serve later substeps (looks) take the
// pairs that will meet by the last of them, in ahead seconds, too.
B2F_FORCE_INLINE_RUN int SearchRun( const b2fFluid* f, b2fPairLists c, const b2Pos* pos, int i, b2Pos at, int j0, int end, int n,
									b2fFloatW h2, bool looks, float ahead, bool fast, b2fLiquidSet sees, bool inPlace, bool sized, b2fFloatW si )
{
	for ( ; j0 < end; j0 += B2F_LANES )
	{
		b2Pos copy[B2F_LANES];
		float sizeCopy[B2F_LANES];
		const b2Pos* p = inPlace ? pos + j0 : PairCandidates( f, j0, end, false, copy, sizeCopy );
		b2fFloatW dx, dy;
		OffsetsW( p, at.x, at.y, &dx, &dy );
		int left = end - j0;
		b2fFloatW reach2 = h2, sj = si;
		if ( sized )
		{
			sj = LoadW( inPlace ? f->size + j0 : sizeCopy );
			b2fFloatW h = MulW( h2, AddW( si, sj ) );
			reach2 = MulW( h, h );
		}
		b2fFloatW d2 = looks ? MeetingDistance( f, i, j0, left, inPlace, ahead, fast, dx, dy ) : AddW( MulW( dx, dx ), MulW( dy, dy ) );
		int mask = LessW( d2, reach2 ) & ( left >= B2F_LANES ? ( 1 << B2F_LANES ) - 1 : ( 1 << left ) - 1 );
		if ( sees != B2F_ALL_LIQUIDS && mask != 0 )
		{
			mask = PairSeen( f, sees, j0, mask );
		}
		if ( mask == 0 )
		{
			continue;
		}
		if ( n + B2F_LANES + B2F_PAIR_PAD > c.capacity )
		{
			return -1;
		}
		n = PackPairs( c, n, j0, mask, dx, dy, sized, sj );
	}
	return n;
}

// The later half of particle i's window in the grid of awake particles: candidates from start to end of each row of the
// span, the first row's from just after i. Returns the new count, or -1 when the lists ran out of room.
//
// With sizes that vary the window is the particle's own (fluid_grid.c's GridWindow): its size plus the larger of its
// own and the largest whose reach touches its block. That window holds every particle within a pair's reach of it,
// which is why the passes with both sides found every pair from both of its particles (SpreadTask). So the later half
// of the earlier particle's window holds the later one, and each pair within its own reach is found exactly once,
// from the earlier particle, whatever the later one's window.
B2_FORCE_INLINE int SearchParticle( const b2fFluid* f, b2fPairSearchArea a, b2fPairLists c, int i, int cell, int n, b2fFloatW h2,
									b2fLiquidSet sees, bool sized, bool looks )
{
	b2Pos at = a.pos[i];
	b2fFloatW si = sized ? SplatW( a.size[i] ) : h2;
	int window = sized ? a.windows[i] : a.window;
	b2fSpan span = b2fWindowSpan( a.grid, at, a.radius, window, a.trim );
	bool fast = looks && a.closing != NULL && a.closing[i] > 0;
	if ( fast )
	{
		// Further than the border is sure to hold, so cut to the grid
		int r = window + a.closing[i], cx = cell % a.width, cy = cell / a.width;
		span = ( b2fSpan ){ b2MaxInt( -r, -cx ), b2MinInt( r, a.width - 1 - cx ), 0, b2MinInt( r, a.grid->height - 1 - cy ) };
	}
	for ( int row = 0; row <= span.y1 && n >= 0; ++row )
	{
		int base = cell + row * a.width;
		int first = row == 0 ? i + 1 : a.start[base + span.x0], end = a.start[base + span.x1 + 1];
		if ( end + B2F_LANES - 1 <= a.particleRoom )
		{
			n = SearchRun( f, c, a.pos, i, at, first, end, n, h2, looks, a.ahead, fast, sees, true, sized, si );
		}
		else
		{
			n = SearchRun( f, c, a.pos, i, at, first, end, n, h2, looks, a.ahead, fast, sees, false, sized, si );
		}
	}
	return n;
}

// The lanes that hold one of the particle's pairs, of left still to come from the first lane on
static inline int ListLanes( int left )
{
	return left >= B2F_LANES ? ( 1 << B2F_LANES ) - 1 : left > 0 ? ( 1 << left ) - 1 : 0;
}

// Adds lanes' densities to the sums of their particles, all lanes in lane order
static inline void SpreadDensity( b2fPairDensity* sums, const int* j, b2fFloatW q2, b2fFloatW q3 )
{
#if B2F_LANES == 8
	// Interleaved, rho and near of lanes 0 1 4 5 and 2 3 6 7, added two floats at a time
	__m256 lo = _mm256_unpacklo_ps( q2, q3 ), hi = _mm256_unpackhi_ps( q2, q3 );
	__m128 v[4] = { _mm256_castps256_ps128( lo ), _mm256_castps256_ps128( hi ), _mm256_extractf128_ps( lo, 1 ),
					_mm256_extractf128_ps( hi, 1 ) };
	for ( int k = 0; k < 8; ++k )
	{
		__m128 a = ( k & 1 ) != 0 ? _mm_movehl_ps( v[k >> 1], v[k >> 1] ) : v[k >> 1];
		__m128i* d = (__m128i*)( sums + j[k] );
		__m128 s = _mm_castsi128_ps( _mm_loadl_epi64( d ) );
		_mm_storel_epi64( d, _mm_castps_si128( _mm_add_ps( s, a ) ) );
	}
#else
	float a[B2F_LANES], b[B2F_LANES];
	StoreW( a, q2 );
	StoreW( b, q3 );
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		sums[j[k]].rho += a[k];
		sums[j[k]].nearRho += b[k];
	}
#endif
}

// B2F_LANES vectors, each read as one load
static inline void GatherVectors( const b2Vec2* from, const int* j, b2fFloatW* x, b2fFloatW* y )
{
#if B2F_LANES == 8
	// Lanes 0 1 4 5 and 2 3 6 7, x and y in turn, whose shuffles give the lanes in order
	__m128 v[4];
	for ( int k = 0; k < 4; ++k )
	{
		int first = 2 * k;
		__m128i low = _mm_loadl_epi64( (const __m128i*)( from + j[first] ) ), high = _mm_loadl_epi64( (const __m128i*)( from + j[first + 1] ) );
		v[k] = _mm_castsi128_ps( _mm_unpacklo_epi64( low, high ) );
	}
	__m256 p0 = _mm256_insertf128_ps( _mm256_castps128_ps256( v[0] ), v[2], 1 );
	__m256 p1 = _mm256_insertf128_ps( _mm256_castps128_ps256( v[1] ), v[3], 1 );
	*x = _mm256_shuffle_ps( p0, p1, 0x88 );
	*y = _mm256_shuffle_ps( p0, p1, 0xdd );
#elif defined( B2_SIMD_SSE2 )
	__m128i v[4];
	for ( int k = 0; k < 4; ++k )
	{
		v[k] = _mm_loadl_epi64( (const __m128i*)( from + j[k] ) );
	}
	__m128 p0 = _mm_castsi128_ps( _mm_unpacklo_epi64( v[0], v[1] ) ), p1 = _mm_castsi128_ps( _mm_unpacklo_epi64( v[2], v[3] ) );
	*x = _mm_shuffle_ps( p0, p1, _MM_SHUFFLE( 2, 0, 2, 0 ) );
	*y = _mm_shuffle_ps( p0, p1, _MM_SHUFFLE( 3, 1, 3, 1 ) );
#else
	float a[B2F_LANES], b[B2F_LANES];
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		a[k] = from[j[k]].x, b[k] = from[j[k]].y;
	}
	*x = LoadW( a ), *y = LoadW( b );
#endif
}

// The offsets of the pairs from p0 on: the search's, or again, from where the particles are now, kept for the move loop.
// pos holds the positions from the chunk's first particle on.
B2_FORCE_INLINE void PairOffsets( b2fPairLists c, const b2Pos* pos, b2Pos at, int p0, bool again, b2fFloatW* dx, b2fFloatW* dy )
{
	if ( again == false )
	{
		*dx = LoadW( c.x + p0 ), *dy = LoadW( c.y + p0 );
		return;
	}
	const int* j = c.j + p0;
#if defined( BOX2D_DOUBLE_PRECISION )
	b2Pos copy[B2F_LANES];
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		copy[k] = pos[j[k]];
	}
	OffsetsW( copy, at.x, at.y, dx, dy );
#else
	GatherVectors( pos, j, dx, dy );
	*dx = SubW( *dx, SplatW( at.x ) ), *dy = SubW( *dy, SplatW( at.y ) );
#endif
	StoreW( c.x + p0, *dx );
	StoreW( c.y + p0, *dy );
}

// The density of the pairs from p0 on, at offsets dx and dy, zero for lanes past left and pairs out of reach, into the
// particle's partial sums a and b and the other particles' sums; it keeps each pair's length for the move loop
static inline void DensityLanes( b2fPairLists c, b2fPairDensity* sums, int p0, int left, b2fFloatW dx, b2fFloatW dy, b2fFloatW inv,
								 b2fFloatW* a, b2fFloatW* b )
{
	b2fFloatW l = SqrtW( AddW( MulW( dx, dx ), MulW( dy, dy ) ) );
	StoreW( c.l + p0, l );
	b2fFloatW q = KeepW( MaxW( SubW( SplatW( 1.0f ), MulW( l, inv ) ), ZeroW() ), ListLanes( left ) );
	b2fFloatW q2 = MulW( q, q ), q3 = MulW( q2, q );
	*a = AddW( *a, q2 );
	*b = AddW( *b, q3 );
	SpreadDensity( sums, c.j + p0, q2, q3 );
}

// The same with sizes that vary, for a particle of size si. A pair's reach is h = ( si + sj ) / B2F_REST_PITCH, and each
// side weighs the other by its area over the pair's mean area, ( sj / mean )^2 for this particle and ( si / mean )^2 for
// the other, as the density pass with both sides did (fluid_density_wide.inl's DensityChunk). Both come from one divide:
// sj / mean is 2 sj / ( si + sj ), and 1 / h is B2F_REST_PITCH / ( si + sj ), as in the move loop.
static inline void SizedDensityLanes( b2fPairLists c, b2fPairDensity* sums, int p0, int left, b2fFloatW dx, b2fFloatW dy, b2fFloatW si,
									  b2fFloatW* a, b2fFloatW* b )
{
	b2fFloatW sj = LoadW( c.s + p0 );
	b2fFloatW l = SqrtW( AddW( MulW( dx, dx ), MulW( dy, dy ) ) );
	StoreW( c.l + p0, l );
	b2fFloatW s = DivW( SplatW( 2.0f ), AddW( si, sj ) );
	b2fFloatW q = MaxW( SubW( SplatW( 1.0f ), MulW( l, MulW( SplatW( 0.5f * B2F_REST_PITCH ), s ) ) ), ZeroW() );
	q = KeepW( q, ListLanes( left ) );
	b2fFloatW ti = MulW( sj, s ), tj = MulW( si, s );
	b2fFloatW mine2 = MulW( MulW( MulW( ti, ti ), q ), q ), theirs2 = MulW( MulW( MulW( tj, tj ), q ), q );
	*a = AddW( *a, mine2 );
	*b = AddW( *b, MulW( mine2, q ) );
	SpreadDensity( sums, c.j + p0, theirs2, MulW( theirs2, q ) );
}

// The eight partial sums held in one vector at width 8, in two at width 4, in one fixed order
static inline float CombineLanes( b2fFloatW a0, b2fFloatW a1 )
{
	float p[8];
	StoreW( p, a0 );
#if B2F_LANES == 4
	StoreW( p + 4, a1 );
#else
	(void)a1;
#endif
	return CombineSums( p );
}

// Which plain loops serve particle i, whose pairs are in the lists from n to next (b2fPairLoops)
B2_FORCE_INLINE unsigned char PlainLoops( const b2fFluid* f, b2fPairLists c, int i, int n, int next, bool sized, bool liquids )
{
	int loops = 0;
	if ( sized )
	{
		float fine = f->def.particleSpacing;
		b2fFloatW w = SplatW( fine );
		int other = f->size[i] != fine;
		for ( int p = n; p < next && other == 0; p += B2F_LANES )
		{
			b2fFloatW s = LoadW( c.s + p );
			other = ( LessW( s, w ) | LessW( w, s ) ) & ListLanes( next - p );
		}
		loops |= other == 0 ? b2f_finestPairs : 0;
	}
	if ( liquids )
	{
		const unsigned char* liquid = f->liquid + c.first;
		int li = f->liquid[i], other = 0;
		for ( int p = n; p < next; ++p )
		{
			other |= liquid[c.j[p]] ^ li;
		}
		loops |= other == 0 ? b2f_ownPairs : 0;
	}
	return (unsigned char)loops;
}

// The search loop for one chunk, with sized, and whether its lists serve later substeps too, fixed so each is compiled
// without the others' work. Returns false when the
// lists ran out of room.
B2_FORCE_INLINE bool ChunkSearch( const b2fFluid* f, b2fPairChunk* chunk, b2fPairLists c, bool sized, bool looks )
{
	const b2fPairSettings* set = &f->pairSettings;
	b2fPairSearchArea area = {
		.grid = &f->grid,
		.pos = f->pos,
		.start = f->grid.start.data,
		.liquid = f->liquid,
		.size = f->size,
		.windows = sized ? f->window : NULL,
		.closing = f->closing ? f->closingCells.data : NULL,
		.width = f->grid.width,
		.window = f->grid.uniformWindow,
		.particleRoom = f->capacity,
		.radius = f->radius * set->skin,
		.ahead = set->ahead,
		.trim = set->trim,
	};
	int first = c.first, last = chunk->last, n = 0;
	int* counts = f->pairCounts;
	unsigned char* loops = f->pairLoops;
	// Sand that takes liquid in has a weight and a cohesion for each grain, so its pairs always look them up
	bool liquids = set->liquids && f->porousLiquids == 0;
	const int* cells = f->cell;
	const b2fLiquidSet* liquidSees = f->liquidsFiltered ? f->liquidSees : NULL;
	b2fFloatW h2 = SplatW( sized ? set->skin * ( 1.0f / B2F_REST_PITCH ) : area.radius * area.radius );
	for ( int i = first; i < last; ++i )
	{
		b2fLiquidSet sees = liquidSees != NULL ? liquidSees[area.liquid[i]] : B2F_ALL_LIQUIDS;
		int next = SearchParticle( f, area, c, i, cells[i], n, h2, sees, sized, looks );
		if ( next < 0 )
		{
			return false;
		}
		counts[i] = next - n;
		loops[i] = PlainLoops( f, c, i, n, next, sized, liquids );
		n = next;
	}
	chunk->count = n;
	// The lanes past the last pair read particle first, and add zero to it
	for ( int k = n; k < n + B2F_PAIR_PAD; ++k )
	{
		c.j[k] = 0;
		c.x[k] = 0.0f;
		c.y[k] = 0.0f;
		c.s[k] = 1.0f;
	}
	return true;
}

// The density loop over one chunk's lists: the ones this substep's search made, or again, an earlier one's, whose pairs
// have moved since
B2_FORCE_INLINE void ChunkDensity( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairLists c, b2fPairDensity* sums, bool sized, bool again )
{
	int first = c.first, last = chunk->last;
	const int* counts = f->pairCounts;
	const b2Pos* pos = f->pos + first;
	b2fFloatW inv = SplatW( f->pairSettings.inv ), dx, dy;
	memset( sums, 0, (size_t)( chunk->reach - first ) * sizeof( b2fPairDensity ) );
	const unsigned char* loops = f->pairLoops;
	int at = 0;
	for ( int i = first; i < last; ++i )
	{
		int m = counts[i];
		b2Pos here = pos[i - first];
		b2fFloatW a0 = ZeroW(), a1 = ZeroW(), b0 = ZeroW(), b1 = ZeroW();
		if ( sized && ( loops[i] & b2f_finestPairs ) == 0 )
		{
			b2fFloatW si = SplatW( f->size[i] );
			for ( int p = 0; p < m; p += 8 )
			{
				PairOffsets( c, pos, here, at + p, again, &dx, &dy );
				SizedDensityLanes( c, sums, at + p, m - p, dx, dy, si, &a0, &b0 );
#if B2F_LANES == 4
				if ( m - p > 4 )
				{
					PairOffsets( c, pos, here, at + p + 4, again, &dx, &dy );
					SizedDensityLanes( c, sums, at + p + 4, m - p - 4, dx, dy, si, &a1, &b1 );
				}
#endif
			}
		}
		else
		{
			for ( int p = 0; p < m; p += 8 )
			{
				PairOffsets( c, pos, here, at + p, again, &dx, &dy );
				DensityLanes( c, sums, at + p, m - p, dx, dy, inv, &a0, &b0 );
#if B2F_LANES == 4
				if ( m - p > 4 )
				{
					PairOffsets( c, pos, here, at + p + 4, again, &dx, &dy );
					DensityLanes( c, sums, at + p + 4, m - p - 4, dx, dy, inv, &a1, &b1 );
				}
#endif
			}
		}
		sums[i - first].rho += CombineLanes( a0, a1 );
		sums[i - first].nearRho += CombineLanes( b0, b1 );
		at += m;
	}
}

static inline b2fPairLists ChunkLists( const b2fPairChunk* chunk )
{
	return ( b2fPairLists ){ chunk->j, chunk->x, chunk->y, chunk->l, chunk->s, chunk->first, chunk->capacity };
}

bool B2F_WIDE( b2fPairSearch )( const b2fFluid* f, b2fPairChunk* chunk, b2fPairDensity* sums )
{
	b2fPairLists c = ChunkLists( chunk );
	bool sized = f->pairSettings.sized, looks = f->pairSettings.ahead > 0.0f, room;
	if ( sized )
	{
		room = looks ? ChunkSearch( f, chunk, c, true, true ) : ChunkSearch( f, chunk, c, true, false );
	}
	else
	{
		room = looks ? ChunkSearch( f, chunk, c, false, true ) : ChunkSearch( f, chunk, c, false, false );
	}
	if ( room == false )
	{
		return false;
	}
	if ( sized )
	{
		ChunkDensity( f, chunk, c, sums, true, false );
	}
	else
	{
		ChunkDensity( f, chunk, c, sums, false, false );
	}
	return true;
}

void B2F_WIDE( b2fPairsAgain )( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairDensity* sums )
{
	if ( f->pairSettings.sized )
	{
		ChunkDensity( f, chunk, ChunkLists( chunk ), sums, true, true );
	}
	else
	{
		ChunkDensity( f, chunk, ChunkLists( chunk ), sums, false, true );
	}
}

// The neighbours' pressures, near pressures and velocities of B2F_LANES pairs, each read as one load
static inline void GatherStates( const b2fPairState* state, const int* j, b2fFloatW* pressure, b2fFloatW* nearPressure, b2fFloatW* vx,
								 b2fFloatW* vy )
{
#if B2F_LANES == 8
	__m256 r[4];
	for ( int k = 0; k < 4; ++k )
	{
		r[k] = _mm256_insertf128_ps( _mm256_castps128_ps256( _mm_loadu_ps( &state[j[k]].pressure ) ), _mm_loadu_ps( &state[j[k + 4]].pressure ), 1 );
	}
	__m256 t0 = _mm256_unpacklo_ps( r[0], r[1] ), t1 = _mm256_unpackhi_ps( r[0], r[1] );
	__m256 t2 = _mm256_unpacklo_ps( r[2], r[3] ), t3 = _mm256_unpackhi_ps( r[2], r[3] );
	*pressure = _mm256_shuffle_ps( t0, t2, 0x44 );
	*nearPressure = _mm256_shuffle_ps( t0, t2, 0xee );
	*vx = _mm256_shuffle_ps( t1, t3, 0x44 );
	*vy = _mm256_shuffle_ps( t1, t3, 0xee );
#elif defined( B2_SIMD_SSE2 )
	__m128 r0 = _mm_loadu_ps( &state[j[0]].pressure ), r1 = _mm_loadu_ps( &state[j[1]].pressure );
	__m128 r2 = _mm_loadu_ps( &state[j[2]].pressure ), r3 = _mm_loadu_ps( &state[j[3]].pressure );
	_MM_TRANSPOSE4_PS( r0, r1, r2, r3 );
	*pressure = r0, *nearPressure = r1, *vx = r2, *vy = r3;
#else
	float p[4], n[4], u[4], v[4];
	for ( int k = 0; k < 4; ++k )
	{
		b2fPairState s = state[j[k]];
		p[k] = s.pressure, n[k] = s.nearPressure, u[k] = s.vx, v[k] = s.vy;
	}
	*pressure = LoadW( p ), *nearPressure = LoadW( n ), *vx = LoadW( u ), *vy = LoadW( v );
#endif
}

// Adds lanes' moves (x, y, then the change of velocity, x and y) to the sums of their particles, all lanes in lane
// order, and returns, in total, the sum of the moves of mine, which are the same pairs' moves for the particle that
// found them: ( ( m0 + m1 ) + ( m2 + m3 ) ), at width 8 plus ( ( m4 + m5 ) + ( m6 + m7 ) )
static inline void SpreadMoves( b2fPairMove* sums, const int* j, const b2fFloatW theirs[4], const b2fFloatW mine[4], bool same, float total[4] )
{
#if B2F_LANES == 8
	__m256 o[4], m[4];
	for ( int pass = 0; pass < 2; ++pass )
	{
		const b2fFloatW* in = pass == 0 ? theirs : mine;
		__m256* out = pass == 0 ? o : m;
		__m256 t0 = _mm256_unpacklo_ps( in[0], in[1] ), t1 = _mm256_unpackhi_ps( in[0], in[1] );
		__m256 t2 = _mm256_unpacklo_ps( in[2], in[3] ), t3 = _mm256_unpackhi_ps( in[2], in[3] );
		// Lanes k and k + 4 of out[k]
		out[0] = _mm256_shuffle_ps( t0, t2, 0x44 ), out[1] = _mm256_shuffle_ps( t0, t2, 0xee );
		out[2] = _mm256_shuffle_ps( t1, t3, 0x44 ), out[3] = _mm256_shuffle_ps( t1, t3, 0xee );
		if ( same )
		{
			m[0] = o[0], m[1] = o[1], m[2] = o[2], m[3] = o[3];
			break;
		}
	}
	for ( int k = 0; k < 8; ++k )
	{
		float* s = &sums[j[k]].x;
		__m128 a = k < 4 ? _mm256_castps256_ps128( o[k & 3] ) : _mm256_extractf128_ps( o[k & 3], 1 );
		_mm_storeu_ps( s, _mm_add_ps( _mm_loadu_ps( s ), a ) );
	}
	__m256 t = _mm256_add_ps( _mm256_add_ps( m[0], m[1] ), _mm256_add_ps( m[2], m[3] ) );
	_mm_storeu_ps( total, _mm_add_ps( _mm256_castps256_ps128( t ), _mm256_extractf128_ps( t, 1 ) ) );
#elif defined( B2_SIMD_SSE2 )
	__m128 o0 = theirs[0], o1 = theirs[1], o2 = theirs[2], o3 = theirs[3];
	_MM_TRANSPOSE4_PS( o0, o1, o2, o3 );
	__m128 o[4] = { o0, o1, o2, o3 };
	for ( int k = 0; k < 4; ++k )
	{
		float* s = &sums[j[k]].x;
		_mm_storeu_ps( s, _mm_add_ps( _mm_loadu_ps( s ), o[k] ) );
	}
	if ( same == false )
	{
		o0 = mine[0], o1 = mine[1], o2 = mine[2], o3 = mine[3];
		_MM_TRANSPOSE4_PS( o0, o1, o2, o3 );
	}
	_mm_storeu_ps( total, _mm_add_ps( _mm_add_ps( o0, o1 ), _mm_add_ps( o2, o3 ) ) );
#else
	float t[4][4], m[4][4];
	for ( int c = 0; c < 4; ++c )
	{
		StoreW( t[c], theirs[c] );
		StoreW( m[c], same ? theirs[c] : mine[c] );
	}
	for ( int k = 0; k < 4; ++k )
	{
		b2fPairMove* s = sums + j[k];
		s->x += t[0][k], s->y += t[1][k], s->viscX += t[2][k], s->viscY += t[3][k];
	}
	for ( int c = 0; c < 4; ++c )
	{
		total[c] = ( m[c][0] + m[c][1] ) + ( m[c][2] + m[c][3] );
	}
#endif
}

// What the move loop reads, copied out of the chunk and the fluid, as b2fPairLists is
typedef struct b2fPairMoveArea
{
	b2fPairLists c;
	const b2fPairState* state;	// from the chunk's first particle on
	const unsigned char* liquid;
	b2fPairTerms one;	 // the terms of a particle whose pairs are all of one liquid
	float radius, inv;
	float bond, density;	 // of the particle whose pairs these are, in a fluid with sand that takes liquid in (b2fBond)
} b2fPairMoveArea;

// The lanes whose particles are sand, when some liquids are not
static inline int GrainLanes( const b2fFluid* f, const unsigned char* liquid, const int* j )
{
	int mask = 0;
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		mask |= (int)( f->grainLiquids >> liquid[j[k]] & 1u ) << k;
	}
	return mask;
}

// Each end's share of its pair's move, over the even share, in a fluid with sand that takes liquid in: twice the other's
// density over the sum of both (b2fLiquidPair's weight), each particle's own with what it took in
static inline void PairWeights( const b2fFluid* f, int first, const int* j, float density, b2fFloatW* mine, b2fFloatW* theirs )
{
	float other[B2F_LANES];
	for ( int k = 0; k < B2F_LANES; ++k )
	{
		other[k] = b2fDensity( f, first + j[k] );
	}
	b2fFloatW a = SplatW( density ), b = LoadW( other ), s = DivW( SplatW( 2.0f ), AddW( a, b ) );
	*mine = MulW( b, s ), *theirs = MulW( a, s );
}

// The moves of the pairs from p0 on, lanes past left masked: added to the other particles' sums, and their sum for the
// particle that found them, of liquid li, in part, as SpreadMoves gives it.
//
// With sizes that vary (sized), for a particle of size size, each pair goes by its own reach h = ( si + sj ) /
// B2F_REST_PITCH, as the move loop with both sides did (fluid_move_wide.inl): q = 1 - l / h, the pressures times 1 / h,
// cohesion times h (its h^2 times 1 / h), and each side's move times its share of the pair's mean area, t^2 with t = 2 sj / ( si + sj ) for
// this particle and 2 si / ( si + sj ) for the other. Everything else is the same from either side, so the pair's terms
// are worked out once and each side takes its weight.
//
// In a fluid where sizes vary (scaled), pressures and cohesion are scaled for that (b2fPairPressure, b2fPairTerms), so pairs
// of the finest size multiply by the interaction radius too, and by one over it, where a fluid of one size has them in the
// terms. That is all that sets their loop apart from that fluid's.
B2_FORCE_INLINE void MoveLanes( const b2fFluid* f, const b2fPairMoveArea* a, b2fPairMove* sums, int p0, int left, b2fPairState si, int li,
								bool liquids, bool viscous, bool sized, bool scaled, b2fFloatW size, float part[4] )
{
	const int* j = a->c.j + p0;
	b2fFloatW pj, nj, vxj, vyj;
	GatherStates( a->state, j, &pj, &nj, &vxj, &vyj );
	b2fFloatW dx = LoadW( a->c.x + p0 ), dy = LoadW( a->c.y + p0 ), l = LoadW( a->c.l + p0 );
	b2fFloatW one = SplatW( 1.0f ), zero = ZeroW();

	// Each lane's terms: the one liquid's, or looked up for the pair's liquids
	b2fFloatW pull, sigma, beta, mineW = one, theirsW = one;
	if ( liquids )
	{
		const b2fPairTerms* row = f->pairTerms[li];
		float wi[B2F_LANES], wj[B2F_LANES], pl[B2F_LANES], sg[B2F_LANES], bt[B2F_LANES];
		for ( int k = 0; k < B2F_LANES; ++k )
		{
			int lj = a->liquid[a->c.first + j[k]];
			wi[k] = row[lj].weight, pl[k] = row[lj].pull, sg[k] = row[lj].sigma, bt[k] = row[lj].beta;
			wj[k] = f->pairTerms[lj][li].weight;
		}
		pull = LoadW( pl ), sigma = LoadW( sg ), beta = LoadW( bt ), mineW = LoadW( wi ), theirsW = LoadW( wj );
	}
	else
	{
		pull = SplatW( a->one.pull ), sigma = SplatW( a->one.sigma ), beta = SplatW( a->one.beta );
	}
	if ( f->porousLiquids != 0 )
	{
		// Each end's cohesion goes by how wet it is, and the pair has the mean
		float bonds[B2F_LANES];
		for ( int k = 0; k < B2F_LANES; ++k )
		{
			bonds[k] = 0.5f * ( a->bond + b2fBond( f, a->c.first + j[k] ) );
		}
		pull = MulW( pull, LoadW( bonds ) );
		PairWeights( f, a->c.first, j, a->density, &mineW, &theirsW );
	}

	int on = ListLanes( left ) & LessW( SplatW( 1e-6f ), l );
	b2fFloatW h = SplatW( a->radius ), ih = SplatW( a->inv ), rl = DivW( one, l );
	if ( sized )
	{
		b2fFloatW sj = LoadW( a->c.s + p0 ), sum = AddW( size, sj ), s = DivW( SplatW( 2.0f ), sum );
		b2fFloatW ti = MulW( sj, s ), tj = MulW( size, s );
		h = MulW( SplatW( 1.0f / B2F_REST_PITCH ), sum ), ih = MulW( SplatW( 0.5f * B2F_REST_PITCH ), s );
		mineW = MulW( MulW( mineW, ti ), ti );
		theirsW = MulW( MulW( theirsW, tj ), tj );
	}
	b2fFloatW q = MaxW( SubW( one, MulW( l, ih ) ), zero );	// zero out of reach, and with it every term
	b2fFloatW e = AddW( MulW( AddW( SplatW( si.pressure ), pj ), q ), MulW( MulW( AddW( SplatW( si.nearPressure ), nj ), q ), q ) );
	if ( f->grainLiquids != 0 )
	{
		// Grains push each other and what is beside them but never pull. Pressure below rest density (tensilePressure) still
		// takes from the near push, so grains rest where the two cancel; the near push alone, which has no such place,
		// spread sand the further the less weighed on it for its size, and coarse sand stood a fifth higher than fine.
		int liquid = ( f->grainLiquids >> li & 1u ) != 0 ? 0 : ~GrainLanes( f, a->liquid + a->c.first, j );
		e = KeepW( e, LessW( zero, e ) | liquid );
	}
	if ( scaled )
	{
		e = MulW( e, ih );
		pull = MulW( pull, h );
	}
	e = SubW( e, MulW( MulW( pull, q ), SubW( one, MulW( SplatW( 2.0f ), q ) ) ) );
	b2fFloatW d = KeepW( MulW( e, rl ), on ), v = zero;
	if ( viscous )
	{
		b2fFloatW u = MulW( AddW( MulW( SubW( SplatW( si.vx ), vxj ), dx ), MulW( SubW( SplatW( si.vy ), vyj ), dy ) ), rl );
		int approach = on & LessW( zero, u );
		v = KeepW( MulW( MulW( q, MulW( u, AddW( sigma, MulW( beta, u ) ) ) ), rl ), approach );
	}
	b2fFloatW theirs[4], mine[4];
	if ( liquids || sized )
	{
		b2fFloatW dj = MulW( d, theirsW ), vj = MulW( v, theirsW ), di = MulW( d, mineW ), vi = MulW( v, mineW );
		theirs[0] = MulW( dj, dx ), theirs[1] = MulW( dj, dy ), theirs[2] = MulW( vj, dx ), theirs[3] = MulW( vj, dy );
		mine[0] = MulW( di, dx ), mine[1] = MulW( di, dy ), mine[2] = MulW( vi, dx ), mine[3] = MulW( vi, dy );
	}
	else
	{
		theirs[0] = MulW( d, dx ), theirs[1] = MulW( d, dy ), theirs[2] = MulW( v, dx ), theirs[3] = MulW( v, dy );
	}
	SpreadMoves( sums, j, theirs, mine, liquids == false && sized == false, part );
}

// The moves of one particle's m pairs from at on, eight at a time, and their sum for it, in total
B2_FORCE_INLINE void ParticleMoves( const b2fFluid* f, const b2fPairMoveArea* a, b2fPairMove* sums, int at, int m, b2fPairState si, int li,
									bool liquids, bool viscous, bool sized, bool scaled, b2fFloatW size, float total[4] )
{
	for ( int p = 0; p < m; p += 8 )
	{
		float group[4];
#if B2F_LANES == 8
		MoveLanes( f, a, sums, at + p, m - p, si, li, liquids, viscous, sized, scaled, size, group );
#else
		// The group's two halves, added as width 8 adds its two halves
		float low[4], high[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
		MoveLanes( f, a, sums, at + p, m - p, si, li, liquids, viscous, sized, scaled, size, low );
		if ( m - p > 4 )
		{
			MoveLanes( f, a, sums, at + p + 4, m - p - 4, si, li, liquids, viscous, sized, scaled, size, high );
		}
		for ( int k = 0; k < 4; ++k )
		{
			group[k] = low[k] + high[k];
		}
#endif
		for ( int k = 0; k < 4; ++k )
		{
			total[k] += group[k];
		}
	}
}

// The move loop for one chunk, with whether there are several liquids, whether any is viscous and whether sizes vary
// fixed, so each case is compiled without the others' work. Each particle takes the plainest loop its pairs
// allow (PlainLoops).
B2_FORCE_INLINE void ChunkMoves( const b2fFluid* f, const b2fPairChunk* chunk, b2fPairMove* sums, bool liquids, bool viscous, bool sized )
{
	b2fPairMoveArea a = {
		.c = ChunkLists( chunk ),
		.state = f->pairState + chunk->first,
		.liquid = f->liquid,
		.one = f->pairSettings.one,
		.radius = f->radius,
		.inv = f->pairSettings.inv,
	};
	const unsigned char* loops = f->pairLoops;
	int first = chunk->first, last = chunk->last;
	const int* counts = f->pairCounts;
	memset( sums, 0, (size_t)( chunk->reach - first ) * sizeof( b2fPairMove ) );
	int at = 0;
	for ( int i = first; i < last; ++i )
	{
		int m = counts[i];
		if ( m == 0 )
		{
			continue;
		}
		b2fPairState si = a.state[i - first];
		int li = a.liquid[i];
		a.bond = f->porousLiquids != 0 ? b2fBond( f, i ) : 1.0f;
		a.density = b2fDensity( f, i );
		b2fFloatW size = sized ? SplatW( f->size[i] ) : ZeroW();
		float total[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
		bool look = liquids && ( loops[i] & b2f_ownPairs ) == 0, vary = sized && ( loops[i] & b2f_finestPairs ) == 0;
		if ( liquids && look == false )
		{
			a.one = f->pairTerms[li][li];
		}
		if ( look )
		{
			vary ? ParticleMoves( f, &a, sums, at, m, si, li, true, viscous, true, sized, size, total )
				 : ParticleMoves( f, &a, sums, at, m, si, li, true, viscous, false, sized, size, total );
		}
		else
		{
			vary ? ParticleMoves( f, &a, sums, at, m, si, li, false, viscous, true, sized, size, total )
				 : ParticleMoves( f, &a, sums, at, m, si, li, false, viscous, false, sized, size, total );
		}
		b2fPairMove* s = sums + ( i - first );
		s->x -= total[0], s->y -= total[1], s->viscX -= total[2], s->viscY -= total[3];
		at += m;
	}
}

void B2F_WIDE( b2fPairMoves )( const b2fFluid* f, const b2fPairChunk* c, b2fPairMove* sums )
{
	bool liquids = f->pairSettings.liquids, viscous = f->pairSettings.viscous;
	if ( f->pairSettings.sized )
	{
		if ( liquids )
		{
			viscous ? ChunkMoves( f, c, sums, true, true, true ) : ChunkMoves( f, c, sums, true, false, true );
		}
		else
		{
			viscous ? ChunkMoves( f, c, sums, false, true, true ) : ChunkMoves( f, c, sums, false, false, true );
		}
	}
	else if ( liquids )
	{
		viscous ? ChunkMoves( f, c, sums, true, true, false ) : ChunkMoves( f, c, sums, true, false, false );
	}
	else
	{
		viscous ? ChunkMoves( f, c, sums, false, true, false ) : ChunkMoves( f, c, sums, false, false, false );
	}
}

// Sand's loops (fluid_shear.c). Adds the eight sums of each lane's pair, in[k] holding sum k of every lane, to the
// particles of the lanes, in lane order, and returns their sum over the lanes in total, as SpreadMoves orders it. mine is
// what the particle that found the pairs gets, or in again when both ends of a pair get the same.
static inline void SpreadShear( b2fShearSum* sums, const int* j, const b2fFloatW in[8], const b2fFloatW mine[8], bool same, float total[8] )
{
#if B2F_LANES == 8
	__m256 rows[8];
	for ( int pass = 0; pass < 2; ++pass )
	{
		const b2fFloatW* v = pass == 0 ? in : mine;
		__m256 a0 = _mm256_unpacklo_ps( v[0], v[1] ), a1 = _mm256_unpackhi_ps( v[0], v[1] );
		__m256 a2 = _mm256_unpacklo_ps( v[2], v[3] ), a3 = _mm256_unpackhi_ps( v[2], v[3] );
		__m256 a4 = _mm256_unpacklo_ps( v[4], v[5] ), a5 = _mm256_unpackhi_ps( v[4], v[5] );
		__m256 a6 = _mm256_unpacklo_ps( v[6], v[7] ), a7 = _mm256_unpackhi_ps( v[6], v[7] );
		__m256 b0 = _mm256_shuffle_ps( a0, a2, 0x44 ), b1 = _mm256_shuffle_ps( a0, a2, 0xee );
		__m256 b2 = _mm256_shuffle_ps( a1, a3, 0x44 ), b3 = _mm256_shuffle_ps( a1, a3, 0xee );
		__m256 b4 = _mm256_shuffle_ps( a4, a6, 0x44 ), b5 = _mm256_shuffle_ps( a4, a6, 0xee );
		__m256 b6 = _mm256_shuffle_ps( a5, a7, 0x44 ), b7 = _mm256_shuffle_ps( a5, a7, 0xee );
		rows[0] = _mm256_permute2f128_ps( b0, b4, 0x20 ), rows[1] = _mm256_permute2f128_ps( b1, b5, 0x20 );
		rows[2] = _mm256_permute2f128_ps( b2, b6, 0x20 ), rows[3] = _mm256_permute2f128_ps( b3, b7, 0x20 );
		rows[4] = _mm256_permute2f128_ps( b0, b4, 0x31 ), rows[5] = _mm256_permute2f128_ps( b1, b5, 0x31 );
		rows[6] = _mm256_permute2f128_ps( b2, b6, 0x31 ), rows[7] = _mm256_permute2f128_ps( b3, b7, 0x31 );
		if ( pass == 0 )
		{
			for ( int k = 0; k < 8; ++k )
			{
				float* s = &sums[j[k]].xx;
				_mm256_storeu_ps( s, _mm256_add_ps( _mm256_loadu_ps( s ), rows[k] ) );
			}
			if ( same )
			{
				break;
			}
		}
	}
	__m256 low = _mm256_add_ps( _mm256_add_ps( rows[0], rows[1] ), _mm256_add_ps( rows[2], rows[3] ) );
	__m256 high = _mm256_add_ps( _mm256_add_ps( rows[4], rows[5] ), _mm256_add_ps( rows[6], rows[7] ) );
	_mm256_storeu_ps( total, _mm256_add_ps( low, high ) );
#else
	float t[8][4], m[8][4];
	for ( int c = 0; c < 8; ++c )
	{
		StoreW( t[c], in[c] );
		StoreW( m[c], same ? in[c] : mine[c] );
		total[c] = ( m[c][0] + m[c][1] ) + ( m[c][2] + m[c][3] );
	}
	for ( int k = 0; k < 4; ++k )
	{
		float* s = &sums[j[k]].xx;
		for ( int c = 0; c < 8; ++c )
		{
			s[c] += t[c][k];
		}
	}
#endif
}

// What the pairs from p0 on give the gradients of their ends: AddGradient of fluid_shear.c, both ends at once
B2_FORCE_INLINE void GradientLanes( const b2fFluid* f, const b2fPairLists* c, b2fShearSum* sums, int p0, int left, b2Vec2 mine, bool mixed,
									bool sized, b2fFloatW size, float part[8] )
{
	const int* j = c->j + p0;
	int on = ListLanes( left );
	if ( mixed )
	{
		on &= GrainLanes( f, f->liquid + c->first, j );
	}
	b2fFloatW one = SplatW( 1.0f ), x = LoadW( c->x + p0 ), y = LoadW( c->y + p0 ), u, v, ih = SplatW( f->pairSettings.inv );
	GatherVectors( f->shearNow + c->first, j, &u, &v );
	u = SubW( u, SplatW( mine.x ) ), v = SubW( v, SplatW( mine.y ) );
	b2fFloatW ti = one, tj = one;
	if ( sized )
	{
		b2fFloatW sj = LoadW( c->s + p0 ), s = DivW( SplatW( 2.0f ), AddW( size, sj ) );
		ih = MulW( SplatW( 0.5f * B2F_REST_PITCH ), s );
		ti = MulW( sj, s ), tj = MulW( size, s );
	}
	b2fFloatW q = KeepW( SubW( one, MulW( LoadW( c->l + p0 ), ih ) ), on ), wx = MulW( q, x ), wy = MulW( q, y );
	b2fFloatW theirs[8] = { MulW( wx, x ), MulW( wx, y ), MulW( wy, y ), MulW( wx, u ), MulW( wy, u ), MulW( wx, v ), MulW( wy, v ), ZeroW() };
	b2fFloatW own[8];
	if ( sized )
	{
		b2fFloatW wi = MulW( ti, ti ), wj = MulW( tj, tj );
		for ( int k = 0; k < 7; ++k )
		{
			own[k] = MulW( theirs[k], wi );
			theirs[k] = MulW( theirs[k], wj );
		}
		own[7] = ZeroW();
	}
	SpreadShear( sums, j, theirs, own, sized == false, part );
}

// The stress's moves of the pairs from p0 on, lanes past left masked, in part as MoveLanes gives them. Only pairs of
// sand: a liquid beside it holds no shear, so the sand's edge there is free of it, as at the air.
B2_FORCE_INLINE void ShearLanes( const b2fFluid* f, const b2fPairLists* c, b2fPairMove* sums, int p0, int left, b2Vec2 mine, int i, int li,
								 bool mixed, bool sized, b2fFloatW size, float part[4] )
{
	const int* j = c->j + p0;
	b2fFloatW one = SplatW( 1.0f ), zero = ZeroW(), x = LoadW( c->x + p0 ), y = LoadW( c->y + p0 ), l = LoadW( c->l + p0 );
	int on = ListLanes( left ) & LessW( SplatW( 1e-6f ), l );
	b2fFloatW wi = one, wj = one, ih = SplatW( f->pairSettings.inv ), xx, xy;
	if ( mixed )
	{
		const unsigned char* liquid = f->liquid + c->first;
		on &= GrainLanes( f, liquid, j );
		float a[B2F_LANES], b[B2F_LANES];
		for ( int k = 0; k < B2F_LANES; ++k )
		{
			int lj = liquid[j[k]];
			a[k] = f->pairTerms[li][lj].weight, b[k] = f->pairTerms[lj][li].weight;
		}
		wi = LoadW( a ), wj = LoadW( b );
		if ( f->porousLiquids != 0 )
		{
			PairWeights( f, c->first, j, b2fDensity( f, i ), &wi, &wj );
		}
	}
	GatherVectors( f->shearNow + c->first, j, &xx, &xy );
	xx = AddW( xx, SplatW( mine.x ) ), xy = AddW( xy, SplatW( mine.y ) );
	b2fFloatW e;
	if ( sized )
	{
		b2fFloatW sj = LoadW( c->s + p0 ), s = DivW( SplatW( 2.0f ), AddW( size, sj ) ), ti = MulW( sj, s ), tj = MulW( size, s );
		ih = MulW( SplatW( 0.5f * B2F_REST_PITCH ), s );
		wi = MulW( MulW( wi, ti ), ti ), wj = MulW( MulW( wj, tj ), tj );
		e = DivW( MulW( ih, SubW( one, MulW( l, ih ) ) ), l );
	}
	else
	{
		e = DivW( SubW( one, MulW( l, ih ) ), l );
	}
	e = KeepW( e, on );
	b2fFloatW mx = MulW( e, AddW( MulW( xx, x ), MulW( xy, y ) ) ), my = MulW( e, SubW( MulW( xy, x ), MulW( xx, y ) ) );
	bool same = mixed == false && sized == false;
	b2fFloatW theirs[4] = { same ? mx : MulW( mx, wj ), same ? my : MulW( my, wj ), zero, zero };
	b2fFloatW own[4] = { same ? mx : MulW( mx, wi ), same ? my : MulW( my, wi ), zero, zero };
	SpreadMoves( sums, j, theirs, own, same, part );
}

// Both loops over a chunk, by whether all its liquids are sand and whether sizes vary: with moves NULL the gradients go into
// gradients, and otherwise the moves are added to moves
B2_FORCE_INLINE void ChunkShear( const b2fFluid* f, const b2fPairChunk* chunk, b2fShearSum* gradients, b2fPairMove* moves, bool mixed, bool sized )
{
	b2fPairLists c = ChunkLists( chunk );
	int width = moves == NULL ? 8 : 4;
	for ( int i = chunk->first, at = 0; i < chunk->last; at += f->pairCounts[i], ++i )
	{
		int m = f->pairCounts[i], li = f->liquid[i];
		if ( m == 0 || ( mixed && ( f->grainLiquids >> li & 1u ) == 0 ) )
		{
			continue;
		}
		b2Vec2 mine = f->shearNow[i];
		b2fFloatW size = sized ? SplatW( f->size[i] ) : ZeroW();
		float total[8] = { 0.0f };
		for ( int p = 0; p < m; p += B2F_LANES )
		{
			// Whole groups of eight pairs at every width, a group's halves added first
			float group[8];
			if ( moves == NULL )
			{
				GradientLanes( f, &c, gradients, at + p, m - p, mine, mixed, sized, size, group );
			}
			else
			{
				ShearLanes( f, &c, moves, at + p, m - p, mine, i, li, mixed, sized, size, group );
			}
#if B2F_LANES == 4
			float high[8];
			p += 4;
			if ( moves == NULL )
			{
				GradientLanes( f, &c, gradients, at + p, m - p, mine, mixed, sized, size, high );
			}
			else
			{
				ShearLanes( f, &c, moves, at + p, m - p, mine, i, li, mixed, sized, size, high );
			}
			for ( int k = 0; k < width; ++k )
			{
				group[k] += high[k];
			}
#endif
			for ( int k = 0; k < width; ++k )
			{
				total[k] += group[k];
			}
		}
		if ( moves == NULL )
		{
			float* s = &gradients[i - chunk->first].xx;
			for ( int k = 0; k < 7; ++k )
			{
				s[k] += total[k];
			}
		}
		else
		{
			moves[i - chunk->first].x -= total[0];
			moves[i - chunk->first].y -= total[1];
		}
	}
}

void B2F_WIDE( b2fShearGradients )( const b2fFluid* f, const b2fPairChunk* c, b2fShearSum* sums )
{
	bool mixed = f->liquidCount > 1;
	memset( sums, 0, (size_t)( c->reach - c->first ) * sizeof( b2fShearSum ) );
	if ( f->pairSettings.sized )
	{
		mixed ? ChunkShear( f, c, sums, NULL, true, true ) : ChunkShear( f, c, sums, NULL, false, true );
	}
	else
	{
		mixed ? ChunkShear( f, c, sums, NULL, true, false ) : ChunkShear( f, c, sums, NULL, false, false );
	}
}

void B2F_WIDE( b2fShearMoves )( const b2fFluid* f, const b2fPairChunk* c, b2fPairMove* sums )
{
	// Sand that takes liquid in has a weight for each grain
	bool mixed = f->liquidCount > 1 || f->porousLiquids != 0;
	if ( f->pairSettings.sized )
	{
		mixed ? ChunkShear( f, c, NULL, sums, true, true ) : ChunkShear( f, c, NULL, sums, false, true );
	}
	else
	{
		mixed ? ChunkShear( f, c, NULL, sums, true, false ) : ChunkShear( f, c, NULL, sums, false, false );
	}
}

#if defined( _MSC_VER )
#pragma warning( pop )
#endif
