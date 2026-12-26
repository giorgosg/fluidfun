// SPDX-License-Identifier: MIT
// Thick liquid's loops (fluid_viscous.c) over one chunk of awake particles, B2F_LANES lanes at a time, after
// fluid_pairs_wide.inl, whose pair lists, padding, masks and order of sums they keep: every width gives the same bits.

// The pairs of the chunk that drag on each other: the other particle, as the chunk's lists have it, and the pair's
// line, the vector between its ends times the root of what the pair weighs, so that its pull is the line times the
// line's product with the ends' difference in speed. Each particle's are filled up to a multiple of four with pairs
// that weigh nothing, and their count goes to counts. Turns gets the sums each particle's rate of turning comes from:
// its neighbours' speed around it, and the same for turning at 1 rad/s.
void B2F_WIDE( b2fViscousLines )( const b2fFluid* f, const b2fPairChunk* c, const b2Vec2* speeds, int* js,
								  b2Vec2* lines, int* counts, b2fPairDensity* turns )
{
	const b2Vec2* near = speeds + c->first;
	memset( turns, 0, (size_t)( c->reach - c->first ) * sizeof( b2fPairDensity ) );
	bool sized = f->pairSettings.sized, mixed = f->liquidCount > 1;
	b2fFloatW zero = ZeroW(), one = SplatW( 1.0f ), least = SplatW( 1e-6f ), pitch = SplatW( B2F_REST_PITCH );
	int n = 0;
	for ( int i = c->first, at = 0; i < c->last; at += f->pairCounts[i], ++i )
	{
		int count = f->pairCounts[i], start = n;
		float strength = b2fViscousWeight( f, f->liquid[i], f->liquid[i] );
		b2fFloatW si = SplatW( f->size[i] ), weight = SplatW( strength );
		b2fFloatW vx = SplatW( speeds[i].x ), vy = SplatW( speeds[i].y ), around[2] = { ZeroW(), ZeroW() },
				  unit[2] = { ZeroW(), ZeroW() };
		for ( int p = 0; p < count && strength > 0.0f; p += B2F_LANES )
		{
			int a = at + p, on = ListLanes( count - p );
			if ( mixed )
			{
				float weights[B2F_LANES];
				for ( int k = 0; k < B2F_LANES; ++k )
				{
					int other = f->liquid[c->first + c->j[a + k]];
					weights[k] = other == f->liquid[i] ? strength : b2fViscousWeight( f, f->liquid[i], other );
				}
				weight = LoadW( weights );
				on &= LessW( zero, weight );
			}
			b2fFloatW l = LoadW( c->l + a ), sj = sized ? LoadW( c->s + a ) : si;
			b2fFloatW ih = DivW( pitch, AddW( si, sj ) ), r = MulW( l, ih ), q = SubW( one, r );
			on &= LessW( zero, q ) & LessW( least, l );
			// sqrt( weight q / ( h^3 l ) ) / l is ih^3 sqrt( weight q / r^3 )
			b2fFloatW root = SqrtW( DivW( MulW( weight, q ), MulW( MulW( r, r ), r ) ) );
			b2fFloatW k = MulW( MulW( MulW( MulW( si, sj ), root ), MulW( ih, ih ) ), ih );
			float x[B2F_LANES], y[B2F_LANES];
			b2fFloatW kx = MulW( k, LoadW( c->x + a ) ), ky = MulW( k, LoadW( c->y + a ) ), ux, uy;
			StoreW( x, kx );
			StoreW( y, ky );
			// The same from both ends
			GatherVectors( near, c->j + a, &ux, &uy );
			b2fFloatW turn = KeepW( SubW( MulW( kx, SubW( uy, vy ) ), MulW( ky, SubW( ux, vx ) ) ), on );
			b2fFloatW one1 = KeepW( MulW( k, MulW( l, l ) ), on );
			int half = B2F_LANES == 4 ? ( p >> 2 ) & 1 : 0;
			around[half] = AddW( around[half], turn ), unit[half] = AddW( unit[half], one1 );
			SpreadDensity( turns, c->j + a, turn, one1 );
			for ( int m = 0; m < B2F_LANES; ++m )
			{
				js[n] = c->j[a + m], lines[n] = (b2Vec2){ x[m], y[m] };
				n += ( on >> m ) & 1;
			}
		}
		for ( ; ( n - start ) % 4 != 0; ++n )
		{
			js[n] = i - c->first, lines[n] = b2Vec2_zero;
		}
		counts[i] = n - start;
		turns[i - c->first].rho += CombineLanes( around[0], around[1] );
		turns[i - c->first].nearRho += CombineLanes( unit[0], unit[1] );
	}
}

// The pairs' drag keeps vectors whole, x and y in turn, half as many as there are lanes: taking x and y apart and
// putting them back took more than the arithmetic.

// The vectors of the particles j
static inline b2fFloatW GatherWhole( const b2Vec2* from, const int* j )
{
#if B2F_LANES == 8
	__m128 a = _mm_castsi128_ps( _mm_loadl_epi64( (const __m128i*)( from + j[0] ) ) );
	__m128 b = _mm_castsi128_ps( _mm_loadl_epi64( (const __m128i*)( from + j[2] ) ) );
	a = _mm_loadh_pi( a, (const __m64*)( from + j[1] ) ), b = _mm_loadh_pi( b, (const __m64*)( from + j[3] ) );
	return _mm256_insertf128_ps( _mm256_castps128_ps256( a ), b, 1 );
#elif defined( B2_SIMD_NEON )
	return vcombine_f32( vld1_f32( &from[j[0]].x ), vld1_f32( &from[j[1]].x ) );
#elif defined( B2_SIMD_SSE2 )
	__m128 a = _mm_castsi128_ps( _mm_loadl_epi64( (const __m128i*)( from + j[0] ) ) );
	return _mm_loadh_pi( a, (const __m64*)( from + j[1] ) );
#else
	float a[4] = { from[j[0]].x, from[j[0]].y, from[j[1]].x, from[j[1]].y };
	return LoadW( a );
#endif
}

// Adds a vector each to the sums of the particles j, which are all different but for those that fill up a list, whose
// vectors are zero
static inline void SpreadWhole( b2Vec2* sums, const int* j, b2fFloatW v )
{
	v = AddW( GatherWhole( sums, j ), v );
#if B2F_LANES == 8
	__m128 a = _mm256_castps256_ps128( v ), b = _mm256_extractf128_ps( v, 1 );
	_mm_storel_pi( (__m64*)( sums + j[0] ), a ), _mm_storeh_pi( (__m64*)( sums + j[1] ), a );
	_mm_storel_pi( (__m64*)( sums + j[2] ), b ), _mm_storeh_pi( (__m64*)( sums + j[3] ), b );
#elif defined( B2_SIMD_NEON )
	vst1_f32( &sums[j[0]].x, vget_low_f32( v ) ), vst1_f32( &sums[j[1]].x, vget_high_f32( v ) );
#elif defined( B2_SIMD_SSE2 )
	_mm_storel_pi( (__m64*)( sums + j[0] ), v ), _mm_storeh_pi( (__m64*)( sums + j[1] ), v );
#else
	float a[4];
	StoreW( a, v );
	sums[j[0]] = (b2Vec2){ a[0], a[1] }, sums[j[1]] = (b2Vec2){ a[2], a[3] };
#endif
}

// Each vector's x and y changed over
static inline b2fFloatW SwapWhole( b2fFloatW v )
{
#if B2F_LANES == 8
	return _mm256_permute_ps( v, 0xb1 );
#elif defined( B2_SIMD_NEON )
	return vrev64q_f32( v );
#elif defined( B2_SIMD_SSE2 )
	return _mm_shuffle_ps( v, v, 0xb1 );
#else
	float a[4];
	StoreW( a, v );
	float b[4] = { a[1], a[0], a[3], a[2] };
	return LoadW( b );
#endif
}

// One vector in every place
static inline b2fFloatW SplatWhole( const b2Vec2* v )
{
#if B2F_LANES == 8
	return _mm256_castpd_ps( _mm256_broadcast_sd( (const double*)v ) );
#elif defined( B2_SIMD_NEON )
	float32x2_t a = vld1_f32( &v->x );
	return vcombine_f32( a, a );
#elif defined( B2_SIMD_SSE2 )
	__m128 a = _mm_castsi128_ps( _mm_loadl_epi64( (const __m128i*)v ) );
	return _mm_movelh_ps( a, a );
#else
	float a[4] = { v->x, v->y, v->x, v->y };
	return LoadW( a );
#endif
}

// Takes from sum the four partial sums, all in a at width 8 and in a and b at width 4: ( 0 + 2 ) + ( 1 + 3 )
static inline void TakeWhole( b2Vec2* sum, b2fFloatW a, b2fFloatW b )
{
#if B2F_LANES == 8 || defined( B2_SIMD_SSE2 )
#if B2F_LANES == 8
	__m128 c = _mm_add_ps( _mm256_castps256_ps128( a ), _mm256_extractf128_ps( a, 1 ) );
	(void)b;
#else
	__m128 c = _mm_add_ps( a, b );
#endif
	c = _mm_add_ps( c, _mm_movehl_ps( c, c ) );
	_mm_storel_pi( (__m64*)sum, _mm_sub_ps( _mm_castsi128_ps( _mm_loadl_epi64( (const __m128i*)sum ) ), c ) );
#else
	float p[4];
	StoreW( p, AddW( a, b ) );
	sum->x -= p[0] + p[2], sum->y -= p[1] + p[3];
#endif
}

// What the pairs' drag gives each particle at these speeds, into the chunk's sums
void B2F_WIDE( b2fViscousPairs )( const b2fPairChunk* c, const int* js, const b2Vec2* lines, const int* counts,
								  const b2Vec2* speeds, b2Vec2* sums )
{
	const b2Vec2* near = speeds + c->first;
	int n = c->last - c->first;
	memset( sums, 0, (size_t)( c->reach - c->first ) * sizeof( b2Vec2 ) );
	counts += c->first;
	for ( int i = 0; i < n; ++i )
	{
		int count = counts[i];
		b2fFloatW v = SplatWhole( near + i ), a = ZeroW(), b = ZeroW();
		for ( const int* end = js + count; js < end; js += 4, lines += 4 )
		{
			b2fFloatW line = LoadW( &lines[0].x ), u = MulW( line, SubW( GatherWhole( near, js ), v ) );
			b2fFloatW pull = MulW( line, AddW( u, SwapWhole( u ) ) );
			a = AddW( a, pull );
			SpreadWhole( sums, js, pull );
#if B2F_LANES == 4
			line = LoadW( &lines[2].x ), u = MulW( line, SubW( GatherWhole( near, js + 2 ), v ) );
			pull = MulW( line, AddW( u, SwapWhole( u ) ) );
			b = AddW( b, pull );
			SpreadWhole( sums, js + 2, pull );
#endif
		}
		TakeWhole( sums + i, a, b );
	}
}

// The pairs' offsets, lengths and densities after the particles have moved by moves, over the same lists. A pair that
// has left its reach stays listed, at its edge, where it weighs nothing.
void B2F_WIDE( b2fViscousDensity )( const b2fFluid* f, const b2fPairChunk* c, const b2Vec2* moves,
									b2fPairDensity* sums )
{
	bool sized = f->pairSettings.sized;
	const b2Vec2* near = moves + c->first;
	b2fFloatW zero = ZeroW(), one = SplatW( 1.0f ), two = SplatW( 2.0f );
	memset( sums, 0, (size_t)( c->reach - c->first ) * sizeof( b2fPairDensity ) );
	for ( int i = 0, at = 0; i < c->last - c->first; ++i )
	{
		int count = f->pairCounts[c->first + i];
		b2fFloatW mx = SplatW( near[i].x ), my = SplatW( near[i].y ), si = SplatW( f->size[c->first + i] );
		b2fFloatW a[2] = { ZeroW(), ZeroW() }, b[2] = { ZeroW(), ZeroW() };
		for ( int p = 0; p < count; p += B2F_LANES )
		{
			int s = at + p, on = ListLanes( count - p ), half = B2F_LANES == 4 ? ( p >> 2 ) & 1 : 0;
			b2fFloatW x, y;
			GatherVectors( near, c->j + s, &x, &y );
			// The lanes past the last pair keep the offsets they have
			x = AddW( LoadW( c->x + s ), KeepW( SubW( x, mx ), on ) );
			y = AddW( LoadW( c->y + s ), KeepW( SubW( y, my ), on ) );
			b2fFloatW l = SqrtW( AddW( MulW( x, x ), MulW( y, y ) ) ), sj = sized ? LoadW( c->s + s ) : si;
			b2fFloatW inverse = DivW( two, AddW( si, sj ) ), ih = MulW( SplatW( 0.5f * B2F_REST_PITCH ), inverse );
			b2fFloatW q = SubW( one, MulW( l, ih ) );
			int out = LessW( q, zero );
			if ( out != 0 )
			{
				l = AddW( KeepW( l, ~out ), KeepW( DivW( one, ih ), out ) );
			}
			q = KeepW( q, on & ~out );
			StoreW( c->x + s, x );
			StoreW( c->y + s, y );
			StoreW( c->l + s, l );
			b2fFloatW ti = MulW( sj, inverse ), tj = MulW( si, inverse ), q2 = MulW( q, q );
			b2fFloatW mine = MulW( MulW( ti, ti ), q2 ), theirs = MulW( MulW( tj, tj ), q2 );
			a[half] = AddW( a[half], mine );
			b[half] = AddW( b[half], MulW( mine, q ) );
			SpreadDensity( sums, c->j + s, theirs, MulW( theirs, q ) );
		}
		sums[i].rho += CombineLanes( a[0], a[1] ), sums[i].nearRho += CombineLanes( b[0], b[1] );
		at += count;
	}
}

// The matrix times the speeds u over each particle's mass, from what the drag gives it, for the floats from first to
// end. Returns the product of the two, weighed by mass.
double B2F_WIDE( b2fViscousOwn )( const b2fViscousFloats* v, int first, int end, const float* drag )
{
	b2fFloatW dot[2] = { ZeroW(), ZeroW() };
	int k = first;
	for ( ; k + 8 <= end; k += 8 )
	{
		for ( int h = 0; h < 8 / B2F_LANES; ++h )
		{
			int at = k + h * B2F_LANES;
			b2fFloatW u = LoadW( v->u + at ), d = LoadW( drag + at - first );
			StoreW( v->out + at, AddW( u, MulW( LoadW( v->inverse + at ), d ) ) );
			dot[h] = AddW( dot[h], MulW( u, AddW( MulW( LoadW( v->mass + at ), u ), d ) ) );
		}
	}
	double sum = (double)CombineLanes( dot[0], dot[1] );
	for ( ; k < end; ++k )
	{
		v->out[k] = v->u[k] + v->inverse[k] * drag[k - first];
		sum += (double)( v->u[k] * ( v->mass[k] * v->u[k] + drag[k - first] ) );
	}
	return sum;
}

// A round's step: the directions, then the speeds and what is left. Returns the error left.
double B2F_WIDE( b2fViscousStep )( const b2fViscousFloats* v, int first, int end, float alpha, float beta )
{
	b2fFloatW a = SplatW( alpha ), b = SplatW( beta ), dot[2] = { ZeroW(), ZeroW() };
	int k = first;
	for ( ; k + 8 <= end; k += 8 )
	{
		for ( int h = 0; h < 8 / B2F_LANES; ++h )
		{
			int at = k + h * B2F_LANES;
			b2fFloatW u = LoadW( v->u + at );
			b2fFloatW p = AddW( u, MulW( b, LoadW( v->p + at ) ) ),
					  s = AddW( LoadW( v->out + at ), MulW( b, LoadW( v->s + at ) ) );
			StoreW( v->p + at, p );
			StoreW( v->s + at, s );
			StoreW( v->x + at, AddW( LoadW( v->x + at ), MulW( a, p ) ) );
			u = SubW( u, MulW( a, s ) );
			StoreW( v->u + at, u );
			dot[h] = AddW( dot[h], MulW( LoadW( v->mass + at ), MulW( u, u ) ) );
		}
	}
	double sum = (double)CombineLanes( dot[0], dot[1] );
	for ( ; k < end; ++k )
	{
		v->p[k] = v->u[k] + beta * v->p[k], v->s[k] = v->out[k] + beta * v->s[k];
		v->x[k] += alpha * v->p[k], v->u[k] -= alpha * v->s[k];
		sum += (double)( v->mass[k] * ( v->u[k] * v->u[k] ) );
	}
	return sum;
}
