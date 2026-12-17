// SPDX-License-Identifier: MIT
// Double density relaxation (Clavet et al. 2005) with viscosity, run as parallel passes over sorted particles. Viscosity
// shares the move pass and the pairs the density pass found. Pressure can be kept from pulling, with cohesion as a
// separate pull. Liquids with springs get Clavet's springs and plasticity in a pass of their own before it.
#include "fluid_internal.h"

#include "physics_world.h"
#include "platform.h"

// The density excess that pressure acts on. Below rest density only the tensile share of it pulls.
static inline float TensileClamp( float excess, float tensile )
{
	return excess > 0.0f ? excess : tensile * excess;
}

// Whether a grid's windows can be cut to the span the radius reaches (b2fWindowSpan): not where a liquid with springs,
// whose pass moves particles after the sort, has particles away from where the grid was built from, nor in a cut grid,
// whose cells are not a fixed size apart, nor in one over the bulk alone, whose edge cells hold particles beyond them
static inline bool Trims( const b2fFluid* f, const b2fGrid* grid )
{
	return grid->uniformWindow > 0 && grid->cut == false && grid->bulkOnly == false && f->springy == false;
}

// The wide loops (fluid_density_wide.inl) at the world's SIMD width, as Box2D picks its contact solver's
static inline int DensitySums( const b2fFluid* f, int i, const b2fSpan spans[2], b2fPair* pairs, float sums[2], bool uniform, int width )
{
#if defined( B2_SIMD_HAS_WIDTH_8 )
	if ( width == 8 )
	{
		return uniform ? b2fUniformDensityW8( f, i, spans, pairs, sums ) : b2fDensityW8( f, i, spans, pairs, sums );
	}
#else
	(void)width;
#endif
	return uniform ? b2fUniformDensityW4( f, i, spans, pairs, sums ) : b2fDensityW4( f, i, spans, pairs, sums );
}

// Densities for one particle, from current positions, keeping each neighbour within reach for the move pass. A pair
// uses the mean of the two sizes and weights the other particle by its area, which keeps moves equal and opposite in
// momentum when sizes differ. A neighbour of a liquid this particle's liquid does not push on is not counted and not
// kept, so no pair move, viscosity or cohesion acts between them either. The loop over the neighbours is
// b2fDensityW4 or W8, which sum in eight partial sums in a fixed order, so every width gives the same result.
static inline void Density( b2fFluid* f, int i, b2fPair* pairs, float* density, float* nearDensity, int width )
{
	int r = f->grid.uniformWindow > 0 ? f->grid.uniformWindow : f->window[i], sr = f->sleepWindow[i];
	b2fSpan spans[2] = { { -r, r, -r, r }, { -sr, sr, -sr, sr } };
	float sums[2];
	int n = DensitySums( f, i, spans, pairs, sums, false, width );
	f->pairCount[i] = n <= B2F_PAIRS_PER_PARTICLE ? n : -1;
	*density = sums[0] + f->wallDensity[i];
	*nearDensity = sums[1] + f->wallNearDensity[i];
}

// Shapes cannot move out of the way, so the particle takes the whole of the move. Below rest
// density the pressure part is negative, but a wall does not pull on a particle. Adhesion does: Akinci et al. 2013's
// spline (Eq. 7), which pulls a particle between h/2 and h from the shape and peaks at 3h/4, scaled so that its peak
// is 1. Each shape scales it by its own factor, as each solid has its own coefficient in Akinci's Eq. 6; by default
// only shapes that forces do not move, static and kinematic, pull (b2Shape_SetLiquidAdhesion).
static inline void ApplyWallMoves( b2fFluid* f, int i, float pressure, float nearPressure, float adhesion, float h )
{
	b2fContact* contacts = f->contacts + B2F_CONTACTS_PER_PARTICLE * i;
	for ( int c = 0; c < f->contactCount[i]; ++c )
	{
		float move = pressure * contacts[c].pressureWeight + nearPressure * contacts[c].nearWeight;
		move = move < 0.0f ? 0.0f : move;
		float pull = adhesion * contacts[c].adhesion;
		if ( pull > 0.0f )
		{
			float d = ( 1.0f - contacts[c].share ) * h;
			float spline = -4.0f * d * d / h + 6.0f * d - 2.0f * h;
			if ( d > 0.5f * h && spline > 0.0f )
			{
				move -= B2F_ADHESION_SCALE * pull * h * sqrtf( sqrtf( spline / ( 0.25f * h ) ) );
			}
		}
		contacts[c].move = move;
		f->pos[i].x += move * contacts[c].normalX;
		f->pos[i].y += move * contacts[c].normalY;
	}
}

// After the density pass found a particle's neighbours, offers a spring to each neighbour of its liquid it has none
// with, which FormSprings makes once the pass is done: a spring forms in one place, with one rest length, for the pair.
// Of the two ends only the one with the lower id offers, so a pair is offered once. Clavet's Algorithm 4 starts a
// spring at the interaction radius, where it has no force until plasticity shortens it; FormSprings starts it at the
// current distance instead, which lets an elastic liquid, with no plasticity, hold the shape it had. The pass writes
// only this particle's offers, and reads springCount and the springs of the spring pass, which nothing changes in it.
static void OfferSprings( b2fFluid* f, int i, const b2fPair* pairs )
{
	// The shell is asleep and forms nothing, and FormSprings reads only the awake particles' offers
	if ( i >= f->activeCount )
	{
		return;
	}
	uint32_t offers = 0;
	const b2LiquidDef* def = &f->liquids[f->liquid[i]].def;
	// Asleep, its springs stay as they fell asleep; none forms between an asleep and an awake particle, which would
	// join an awake group to an asleep one
	if ( def->springStiffness > 0.0f && f->asleep[i] == 0 && f->springCount[i] < B2F_SPRINGS_PER_PARTICLE )
	{
		// A particle with more neighbours than the list holds (pairCount -1) offers to the ones the list has
		int n = f->pairCount[i] >= 0 ? f->pairCount[i] : B2F_PAIRS_PER_PARTICLE;
		// A liquid without formSpringsAfterSpawn forms springs only where one end is new
		bool forming = def->formSpringsAfterSpawn || f->springFormed[i] == false;
		int id = f->id[i], first = f->springStart.data[i], last = f->springStart.data[i + 1];
		const int* list = f->springList.data;
		const b2fSpringWork* work = f->springWork.data;
		for ( int p = 0; p < n; ++p )
		{
			int j = pairs[p].j;
			if ( f->id[j] < id || f->liquid[j] != f->liquid[i] || f->asleep[j] != 0 ||
				 f->springCount[j] >= B2F_SPRINGS_PER_PARTICLE || ( forming == false && f->springFormed[j] ) )
			{
				continue;
			}
			// Its springs between awake ends are all listed, since the spring pass worked them out
			bool found = false;
			for ( int e = first; e < last && found == false; ++e )
			{
				found = work[list[e]].a == j || work[list[e]].b == j;
			}
			offers |= found ? 0u : 1u << p;
		}
	}
	f->springOffers[i] = offers;
}

_Static_assert( B2F_PAIRS_PER_PARTICLE <= 32, "a spring offer is a bit of a 32-bit word for each pair" );

// The springs the density pass offered, made on one thread in particle order and each particle's pairs in order, so the
// table and its order do not depend on worker count. A spring forms only while both ends take part in fewer than
// B2F_SPRINGS_PER_PARTICLE springs, at the distance the pass found, the same for both ends.
static void FormSprings( b2fFluid* f )
{
	for ( int i = 0; i < f->activeCount; ++i )
	{
		uint32_t offers = f->springOffers[i];
		const b2fPair* pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * i;
		while ( offers != 0 && f->springCount[i] < B2F_SPRINGS_PER_PARTICLE )
		{
			int p = (int)b2CTZ32( offers );
			offers &= offers - 1u;
			int j = pairs[p].j;
			if ( f->springCount[j] < B2F_SPRINGS_PER_PARTICLE )
			{
				b2fSpring spring = { f->id[i], f->id[j], pairs[p].l };
				b2Array_Push( f->springs, spring );
				f->springCount[i] += 1;
				f->springCount[j] += 1;
			}
		}
	}
}

// The same for one liquid with uniform sizes, where every pair's reach is the interaction radius and weighs 1. It
// gives the same densities up to rounding, faster: without it and the uniform move pass the pair passes replaced, the
// two passes took 12% longer in the Tank and 17% longer in the Pool with uniform sizes. Only the shell takes it now
// (RelaxPairs). trim[g] says whether to search only the span of the window in grid g (b2fWindowSpan).
static inline void UniformDensity( b2fFluid* f, int i, b2fPair* pairs, float* density, float* nearDensity, const bool trim[2], int width )
{
	float h = f->radius;
	b2fSpan spans[2] = { b2fWindowSpan( &f->grid, f->pos[i], h, f->grid.uniformWindow, trim[0] ),
						 b2fWindowSpan( &f->sleepGrid, f->pos[i], h, f->sleepWindow[i], trim[1] ) };
	float sums[2];
	int n = DensitySums( f, i, spans, pairs, sums, true, width );
	f->pairCount[i] = n <= B2F_PAIRS_PER_PARTICLE ? n : -1;
	*density = sums[0] + f->wallDensity[i];
	*nearDensity = sums[1] + f->wallNearDensity[i];
}

// One liquid with uniform sizes runs its own density loop
static inline bool UsesUniformPasses( const b2fFluid* f )
{
	return f->liquidCount <= 1 && f->adaptive == false;
}

// The wide move loops (fluid_move_wide.inl) at the world's SIMD width
static inline void MoveSums( const b2fFluid* f, int i, float dt, float step, float out[4], int width )
{
#if defined( B2_SIMD_HAS_WIDTH_8 )
	if ( width == 8 )
	{
		b2fMoveW8( f, i, dt, step, out );
		return;
	}
#else
	(void)width;
#endif
	b2fMoveW4( f, i, dt, step, out );
}

// Whether an awake neighbour is faster than B2F_WAKE_SPEED, by the velocity it ended its last substep with. PredictTask
// has added this substep's gravity to its velocity already: h g, 0.041 m/s at 60 Hz and 4 substeps, 0.082 at 2, which
// read as speed let still liquid ringing in place at a few cm/s wake its asleep neighbours, which fell asleep again, as
// long as a pool stood (findings 78, 83). One woken in this substep, after the prediction, still holds the zero
// velocity it slept with and has had no gravity added: those a body touches (ContactTask) and their spring groups
// (b2fSpringGroups in b2fRelaxSprings).
static inline bool FastNeighbour( const b2fFluid* f, int j, float fast2 )
{
	if ( f->asleep[j] != 0 || ( f->vx[j] == 0.0f && f->vy[j] == 0.0f ) )
	{
		return false;
	}
	float g = f->h * f->liquids[f->liquid[j]].def.gravityScale;
	float vx = f->vx[j] - g * f->worldGravity.x, vy = f->vy[j] - g * f->worldGravity.y;
	return vx * vx + vy * vy > fast2;
}

// Whether a shell particle, asleep beside awake liquid or against a shape, should wake: its density has moved from what
// it was in its first substep asleep, or an awake neighbour within reach is fast (fluid_sleep.c). With no pairs, as for
// an asleep particle among the awake ones in the pair passes, which list each pair for one particle only, it finds its
// neighbours within reach in the grids.
static bool ShellWakes( b2fFluid* f, int i, const b2fPair* pairs )
{
	// Just asleep, this density is the one it wakes by. The bit goes at the end of the substep, since neighbours read
	// asleep in this pass.
	if ( f->asleep[i] & B2F_ASLEEP_NEW )
	{
		f->calm[i].x = f->rho[i];
	}
	else if ( b2AbsFloat( f->rho[i] - f->calm[i].x ) > B2F_WAKE_DENSITY * f->restDensity )
	{
		return true;
	}

	float fast2 = B2F_WAKE_SPEED * B2F_WAKE_SPEED;
	if ( pairs == NULL )
	{
		b2fCoord x = f->pos[i].x, y = f->pos[i].y;
		float h2 = f->radius * f->radius;
		uint32_t sees = f->liquidSees[f->liquid[i]];
		FOR_NEIGHBOURS( f, i, j )
		{
			float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y );
			if ( dx * dx + dy * dy < h2 && j != i && ( sees >> f->liquid[j] & 1u ) != 0 && FastNeighbour( f, j, fast2 ) )
			{
				return true;
			}
		}
		return false;
	}

	int n = f->pairCount[i];
	if ( n >= 0 )
	{
		for ( int p = 0; p < n; ++p )
		{
			int j = pairs[p].j;
			if ( FastNeighbour( f, j, fast2 ) )
			{
				return true;
			}
		}
		return false;
	}

	// Too many to keep: any in the window counts
	FOR_NEIGHBOURS( f, i, j )
	{
		if ( FastNeighbour( f, j, fast2 ) )
		{
			return true;
		}
	}
	return false;
}

// The density pass runs over the awake particles and then the shell; the other asleep particles skip it, and keep the
// density they last had
static inline int DensityParticle( const b2fFluid* f, int k )
{
	return k < f->activeCount ? k : f->shell[k - f->activeCount];
}

// Each particle's pressure and near pressure, from its own liquid's settings, scale with its size squared. Particles k
// from start to end, as DensityParticle numbers them, with the pairs of k from k - pairFirst on.
static void DensityRange( b2fFluid* f, int start, int end, int pairFirst )
{
	bool springy = f->springy;
	// A grid with no particles is not searched
	bool trim[2] = { f->activeCount > 0 && Trims( f, &f->grid ), f->settledCount > 0 && Trims( f, &f->sleepGrid ) };
	int width = f->world->simdWidth;
	if ( UsesUniformPasses( f ) )
	{
		for ( int k = start; k < end; ++k )
		{
			int i = DensityParticle( f, k );
			b2fPair* pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * ( k - pairFirst );
			UniformDensity( f, i, pairs, f->rho + i, f->rhoNear + i, trim, width );
			if ( springy )
			{
				OfferSprings( f, i, pairs );
			}
			if ( f->asleep[i] != 0 && ShellWakes( f, i, pairs ) )
			{
				f->wake[i] |= B2F_WAKE_NOW;
			}
		}
		return;
	}

	float rest = f->restDensity, step = b2fStepScale( f->h );
	for ( int k = start; k < end; ++k )
	{
		int i = DensityParticle( f, k );
		b2fPair* pairs = f->pairs.data + B2F_PAIRS_PER_PARTICLE * ( k - pairFirst );
		Density( f, i, pairs, f->rho + i, f->rhoNear + i, width );
		const b2LiquidDef* def = &f->liquids[f->liquid[i]].def;
		float hi = 2.0f * b2fLatticeSize( f->size[i] ), hi2 = hi * hi;
		f->pressure[i] = def->tuning.stiffness * step * hi2 * TensileClamp( f->rho[i] - rest, def->tuning.tensilePressure );
		f->nearPressure[i] = def->tuning.nearStiffness * step * hi2 * f->rhoNear[i];
		if ( springy )
		{
			OfferSprings( f, i, pairs );
		}
		if ( f->asleep[i] != 0 && ShellWakes( f, i, pairs ) )
		{
			f->wake[i] |= B2F_WAKE_NOW;
		}
	}
}

static void DensityTask( int start, int end, int worker, void* context )
{
	(void)worker;
	DensityRange( context, start, end, 0 );
}

// The move from pressure, near pressure and cohesion, and the change of velocity from viscosity. A pair takes its
// cohesion, viscosity and mass weight from the table for the two liquids, which keeps the pair's moves equal and
// opposite in momentum when the liquids differ in density.
//
// Both move passes were held by the divider and by latency, not memory (findings 123). They run over the pair list at
// the world's SIMD width (fluid_move_wide.inl), adding pair p into partial sum p mod 8, so every width gives the same
// result. A pair divides twice, 1 / l and 1 / ( si + sj ), and multiplies by them: 1 / h is B2F_REST_PITCH / ( si + sj )
// and sj / mean is 2 sj / ( si + sj ). That replaced five divides a pair here and three in the uniform pass. The two
// divides do not wait on each other, which made them faster than one divide, 1 / ( h l ), that the rest waits on, and
// working the viscosity impulse out for every pair and selecting it cost 5-8% more in scalar code than the branch's
// mispredicts (findings 126). A particle with more neighbours than its list holds runs the scalar loop below.
static void AccumulateTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float dt = f->h, step = b2fStepScale( dt );
	int width = f->world->simdWidth;
	for ( int i = start; i < end; ++i )
	{
		if ( f->asleep[i] != 0 )
		{
			continue;
		}
		float out[4];
		if ( f->pairCount[i] >= 0 )
		{
			MoveSums( f, i, dt, step, out, width );
		}
		else
		{
			// Too many neighbours to keep: the window, one at a time in candidate order, the same at every width,
			// skipping the liquids this particle's liquid does not push on, which the density pass leaves out
			b2fCoord x = f->pos[i].x, y = f->pos[i].y;
			float si = f->size[i], pressure = f->pressure[i], nearPressure = f->nearPressure[i];
			float vx = f->vx[i], vy = f->vy[i];
			const b2fLiquidPair* row = f->liquidPairs[f->liquid[i]];
			uint32_t sees = f->liquidSees[f->liquid[i]];
			bool all = sees == UINT32_MAX;
			out[0] = out[1] = out[2] = out[3] = 0.0f;
			FOR_NEIGHBOURS( f, i, j )
			{
				float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y ), d2 = dx * dx + dy * dy, sj = f->size[j];
				float h = b2fLatticeSize( si + sj );
				if ( d2 < h * h && d2 > 1e-12f && j != i && ( all || ( sees >> f->liquid[j] & 1u ) != 0 ) )
				{
					const b2fLiquidPair* pair = row + f->liquid[j];
					float l = sqrtf( d2 ), s = 1.0f / ( si + sj ), rl = 1.0f / l;
					float ih = B2F_REST_PITCH * s, t = 2.0f * sj * s;
					float q = 1.0f - l * ih, w = pair->weight * t * t;
					float pull = pair->cohesion * step * h * h * q * ( 1.0f - 2.0f * q );
					float d = 0.5f * w * ( ( pressure + f->pressure[j] ) * q + ( nearPressure + f->nearPressure[j] ) * q * q - pull ) * ( ih * rl );
					out[0] -= d * dx;
					out[1] -= d * dy;
					float u = ( ( vx - f->vx[j] ) * dx + ( vy - f->vy[j] ) * dy ) * rl;
					if ( u > 0.0f )
					{
						float impulse = 0.5f * w * dt * q * ( pair->viscosity * u + pair->quadraticViscosity * u * u ) * rl;
						out[2] -= impulse * dx;
						out[3] -= impulse * dy;
					}
				}
			}
		}
		f->dx[i] = out[0];
		f->dy[i] = out[1];
		f->viscX[i] = out[2];
		f->viscY[i] = out[3];
	}
}

static void ApplyTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float dt = f->h, step = b2fStepScale( dt );
	float invRest = 1.0f / f->restDensity, speedLimit = 0.5f * f->radius;
	for ( int i = start; i < end; ++i )
	{
		if ( f->asleep[i] != 0 )
		{
			continue;
		}
		float radius = 2.0f * b2fLatticeSize( f->size[i] ), limit = B2F_MOVE_LIMIT * radius;
		float d2 = f->dx[i] * f->dx[i] + f->dy[i] * f->dy[i];
		if ( d2 > limit * limit )
		{
			float scale = limit / sqrtf( d2 );
			f->dx[i] *= scale;
			f->dy[i] *= scale;
		}
		// Viscosity changes velocity, and the position follows it for the rest of the substep. Velocity itself is
		// derived from the change in position at the end of the substep, so only the position needs the change.
		f->pos[i].x += f->dx[i] + dt * f->viscX[i];
		f->pos[i].y += f->dy[i] + dt * f->viscY[i];

		// A particle weighs what the area it fills would weigh at rest. Fine particles deep down pack up to a third
		// tighter than coarse ones or ones near the surface, so by count the liquid would be heavier there, and a
		// body would float or sink by where it is. Prediction moved the particle by its full weight; this takes back
		// the share its packing adds. Looser than rest, as in spray, it keeps its full weight.
		float squeeze = f->rho[i] * invRest - B2F_REST_RATIO;
		if ( squeeze > 0.0f )
		{
			float extra = B2F_FILL_SLOPE * squeeze;
			float lighter = extra / ( B2F_REST_FILL + extra ) * dt * dt * f->liquids[f->liquid[i]].def.gravityScale;
			f->pos[i].x -= lighter * f->worldGravity.x;
			f->pos[i].y -= lighter * f->worldGravity.y;
		}
		if ( f->contactCount[i] > 0 )
		{
			const b2LiquidDef* def = &f->liquids[f->liquid[i]].def;
			float excess = TensileClamp( f->rho[i] - f->restDensity, def->tuning.tensilePressure );
			ApplyWallMoves( f, i, def->tuning.stiffness * step * radius * excess, def->tuning.nearStiffness * step * radius * f->rhoNear[i],
							def->adhesion * step, radius );
		}

		// The speed cap: the solver's own move this substep, prediction and relaxation, goes no further than half the
		// fine radius, one lattice spacing. It is the CFL limit, as Macklin et al. 2019 section 6.4 caps a particle's
		// move a substep. Collision comes after it and is not capped: a body moving faster than this pushes the
		// particle out of its shape as far as the shape moved, so a fast thin shape sweeps liquid ahead of it rather
		// than letting it through.
		float ox = (float)( f->pos[i].x - f->prev[i].x ), oy = (float)( f->pos[i].y - f->prev[i].y ), o2 = ox * ox + oy * oy;
		if ( o2 > speedLimit * speedLimit )
		{
			float scale = speedLimit / sqrtf( o2 );
			f->pos[i].x = f->prev[i].x + scale * ox;
			f->pos[i].y = f->prev[i].y + scale * oy;
		}
	}
}

static void PredictTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float h = f->h;
	for ( int i = start; i < end; ++i )
	{
		// Asleep, it holds still, at zero velocity
		if ( f->asleep[i] != 0 )
		{
			f->prev[i] = f->pos[i];
			continue;
		}
		float scale = h * f->liquids[f->liquid[i]].def.gravityScale;
		f->vx[i] += scale * f->worldGravity.x;
		f->vy[i] += scale * f->worldGravity.y;
		f->prev[i].x = f->pos[i].x;
		f->prev[i].y = f->pos[i].y;
		f->pos[i].x += h * f->vx[i];
		f->pos[i].y += h * f->vy[i];
	}
}

// At the end of the substep the shell's particles that fell asleep in the last one are no longer new, and those to wake
// wake. One woken by touching an awake body (ContactTask) is awake already, and takes part from the next substep.
static void ShellEndTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	for ( int k = start; k < end; ++k )
	{
		int i = f->shell[k];
		if ( f->asleep[i] != 0 )
		{
			f->asleep[i] = (unsigned char)( f->asleep[i] & ~B2F_ASLEEP_NEW );
			if ( f->wake[i] & B2F_WAKE_NOW )
			{
				b2fWakeParticle( f, i );
			}
		}
	}
}

static void VelocityTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float h = f->h, inv = 1.0f / h;
	float sleep2 = B2F_SLEEP_SPEED * B2F_SLEEP_SPEED, smooth = h < B2F_CALM_TIME ? h / B2F_CALM_TIME : 1.0f;
	uint32_t springLiquids = f->springLiquids;
	bool sleepOn = f->sleepOn;
	for ( int i = start; i < end; ++i )
	{
		if ( f->asleep[i] != 0 )
		{
			f->asleep[i] = (unsigned char)( f->asleep[i] & ~B2F_ASLEEP_NEW );
			if ( f->wake[i] & B2F_WAKE_NOW )
			{
				b2fWakeParticle( f, i );
			}
			continue;
		}

		float dx = (float)( f->pos[i].x - f->prev[i].x ), dy = (float)( f->pos[i].y - f->prev[i].y );
		f->vx[i] = dx * inv;
		f->vy[i] = dy * inv;
		if ( f->springFormed != NULL )
		{
			f->springFormed[i] = true;
		}

		// Slow for B2_TIME_TO_SLEEP, by its velocity smoothed over B2F_CALM_TIME, and touching no awake body, it falls
		// asleep where it is, or with springs, once all its group is ready too (b2fSpringGroups)
		if ( sleepOn == false )
		{
			f->sleepTime[i] = 0.0f;
			continue;
		}
		b2Vec2 calm = f->calm[i];
		calm.x += smooth * ( f->vx[i] - calm.x );
		calm.y += smooth * ( f->vy[i] - calm.y );
		f->calm[i] = calm;
		f->sleepTime[i] = b2LengthSquared( calm ) < sleep2 ? f->sleepTime[i] + h : 0.0f;
		bool ready = f->sleepTime[i] >= B2_TIME_TO_SLEEP && ( f->wake[i] & B2F_WAKE_HELD ) == 0;
		if ( ready && ( springLiquids >> f->liquid[i] & 1u ) != 0 )
		{
			f->wake[i] |= B2F_WAKE_CALM;
		}
		else if ( ready )
		{
			f->asleep[i] = (unsigned char)( B2F_ASLEEP | B2F_ASLEEP_NEW | ( f->contactCount[i] > 0 ? B2F_ASLEEP_SHAPE : 0u ) );
			f->vx[i] = 0.0f;
			f->vy[i] = 0.0f;
			f->calm[i] = b2Vec2_zero;
		}
	}
}

// Springs, Clavet et al. 2005 sections 5.1 and 5.2, a spring at a time. Each end moves by its share of the spring's
// stretch, w_i / (w_a + w_b + 1 / (k dt^2)) as in one iteration of XPBD (Macklin et al. 2016), so a spring is as stiff
// at any substep count. w is the inverse of a particle's mass in finest particles, and k the liquid's spring stiffness
// times Clavet's 1 - L / h, which weakens springs as their rest length L nears the interaction radius h. Then the rest
// length follows the length by Clavet's equation 8, past the yield ratio, and a spring whose rest length reaches h
// goes, after pulling this once. One whose end has gone, or is of another liquid, or of one without springs, goes at
// once. Each task writes only its own springs, and the moves are summed per particle afterwards (SpringApplyTask).
//
// A spring with both ends asleep is skipped: neither moves, so neither its pull nor its rest length would change.
// Particles joined by springs fall asleep and wake together (b2fSpringGroups), so the ends of a spring are never one
// asleep and one awake; if they were, it would be skipped too.
static void SpringTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float dt = f->h, fine = f->def.particleSpacing;
	b2fSpring* springs = f->springs.data;
	b2fSpringWork* work = f->springWork.data;
	for ( int s = start; s < end; ++s )
	{
		b2fSpring* spring = springs + s;
		int a = b2fFindParticle( f, spring->a ), b = b2fFindParticle( f, spring->b );
		const b2LiquidDef* def = a >= 0 ? &f->liquids[f->liquid[a]].def : NULL;
		if ( b < 0 || def == NULL || f->liquid[b] != f->liquid[a] || def->springStiffness <= 0.0f )
		{
			spring->rest = -1.0f;
			work[s] = ( b2fSpringWork ){ -1, -1, 0.0f, 0.0f };
			continue;
		}
		work[s] = ( b2fSpringWork ){ a, b, 0.0f, 0.0f };
		if ( f->asleep[a] != 0 || f->asleep[b] != 0 )
		{
			continue;
		}

		float sa = f->size[a], sb = f->size[b], h = b2fLatticeSize( sa + sb );
		float dx = (float)( f->pos[b].x - f->pos[a].x ), dy = (float)( f->pos[b].y - f->pos[a].y );
		float r = sqrtf( dx * dx + dy * dy );
		float L = spring->rest;
		float k = def->springStiffness * ( 1.0f - L / h );
		if ( k > 0.0f && r > 1e-6f )
		{
			float wa = fine * fine / ( sa * sa ), wb = fine * fine / ( sb * sb );
			float move = ( r - L ) / ( r * ( wa + wb + 1.0f / ( k * dt * dt ) ) );
			work[s].moveX = move * dx;
			work[s].moveY = move * dy;
		}

		float yield = def->yieldRatio * L;
		if ( r > L + yield )
		{
			L += dt * def->plasticity * ( r - L - yield );
		}
		else if ( r < L - yield )
		{
			L -= dt * def->plasticity * ( L - yield - r );
		}
		spring->rest = L < h ? L : -1.0f;
	}
}

// On one thread, after SpringTask: removes the springs that went from the table, keeping the order of the rest; counts
// the springs each particle takes part in, for the offers of the density pass; and lists, for each awake particle, the
// springs that pulled it in this substep, in table order, so that its moves are summed in an order that does not depend
// on worker count. The list counts into springStart shifted by two and is filled shifted by one, which leaves particle
// i's springs from springStart[i] to springStart[i + 1].
static void ListSprings( b2fFluid* f )
{
	int active = f->activeCount, count = f->springs.count;
	memset( f->springCount, 0, (size_t)f->count );
	b2fArray_ResizeGrow( f->springStart, active + 2 );
	int* start = f->springStart.data;
	memset( start, 0, (size_t)( active + 2 ) * sizeof( int ) );
	b2fSpring* springs = f->springs.data;
	const b2fSpringWork* work = f->springWork.data;
	int kept = 0;
	for ( int s = 0; s < count; ++s )
	{
		int a = work[s].a, b = work[s].b;
		if ( a < 0 )
		{
			continue;
		}
		// An end at or past activeCount, awake there since its group woke in place, has no entry in springStart: the
		// list covers only the awake particles first, which are all the spring pass moves
		if ( f->asleep[a] == 0 && f->asleep[b] == 0 )
		{
			if ( a < active )
			{
				start[a + 2] += 1;
			}
			if ( b < active )
			{
				start[b + 2] += 1;
			}
		}
		if ( springs[s].rest >= 0.0f )
		{
			springs[kept] = springs[s];
			kept += 1;
			f->springCount[a] += 1;
			f->springCount[b] += 1;
		}
	}
	f->springs.count = kept;

	for ( int i = 2; i < active + 2; ++i )
	{
		start[i] += start[i - 1];
	}
	b2fArray_ResizeGrow( f->springList, start[active + 1] );
	int* list = f->springList.data;
	for ( int s = 0; s < count; ++s )
	{
		int a = work[s].a, b = work[s].b;
		if ( a >= 0 && f->asleep[a] == 0 && f->asleep[b] == 0 )
		{
			if ( a < active )
			{
				list[start[a + 1]++] = s;
			}
			if ( b < active )
			{
				list[start[b + 1]++] = s;
			}
		}
	}
}

// Sums each particle's moves from its springs, its first end's move times its inverse mass and its second end's the
// opposite, and moves it by them, capped as density's moves are. Nothing here reads another particle's position.
static void SpringApplyTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	float fine = f->def.particleSpacing;
	const int* first = f->springStart.data;
	const int* list = f->springList.data;
	const b2fSpringWork* work = f->springWork.data;
	for ( int i = start; i < end; ++i )
	{
		if ( first[i] == first[i + 1] )
		{
			continue;
		}
		float si = f->size[i], wi = fine * fine / ( si * si ), moveX = 0.0f, moveY = 0.0f;
		for ( int e = first[i]; e < first[i + 1]; ++e )
		{
			const b2fSpringWork* w = work + list[e];
			float share = w->a == i ? wi : -wi;
			moveX += share * w->moveX;
			moveY += share * w->moveY;
		}
		float cap = B2F_MOVE_LIMIT * 2.0f * b2fLatticeSize( si );
		float d2 = moveX * moveX + moveY * moveY, scale = d2 > cap * cap ? cap / sqrtf( d2 ) : 1.0f;
		f->pos[i].x += scale * moveX;
		f->pos[i].y += scale * moveY;
	}
}

// Where each id is now, in a table at least twice the particle count, filled in index order
void b2fBuildIdMap( b2fFluid* f )
{
	int slots = 2, bits = 1;
	while ( slots < 2 * f->count )
	{
		slots *= 2;
		bits += 1;
	}
	f->idMapMask = slots - 1;
	f->idMapShift = 32 - bits;
	memset( f->idMap, 0xFF, (size_t)slots * sizeof( b2fIdSlot ) );
	for ( int i = 0; i < f->count; ++i )
	{
		unsigned int slot = b2fIdHash( f, f->id[i] );
		while ( f->idMap[slot].id != -1 )
		{
			slot = ( slot + 1 ) & (unsigned int)f->idMapMask;
		}
		f->idMap[slot] = ( b2fIdSlot ){ f->id[i], i };
	}
}

void b2fRelaxSprings( b2fFluid* f, b2SubStepContext* context )
{
	b2fBuildIdMap( f );
	// Particles that woke since the last substep, touching an awake body in the contact pass among them, wake their
	// groups before any spring is worked out
	if ( f->sleepOn || f->springAsleep != 0 )
	{
		uint64_t ticks = b2GetTicks();
		b2fSpringGroups( f, false );
		f->profile.sleep += b2GetMilliseconds( ticks );
	}
	// With no awake particle there is nothing to pull, and the density pass and FormSprings after it read no spring
	// scratch, since only awake particles offer. A spring whose end has gone stays in the table, which every reader
	// allows for, until a substep with awake particles removes it.
	if ( f->activeCount == 0 )
	{
		return;
	}
	b2fArray_ResizeGrow( f->springWork, f->springs.count );
	b2SubStep_ParallelFor( context, SpringTask, f->springs.count, 512, f );
	ListSprings( f );
	b2SubStep_ParallelFor( context, SpringApplyTask, f->activeCount, 256, f );
}

void b2fPredict( b2fFluid* f, b2SubStepContext* context )
{
	// Just filed, the awake particles are not yet first
	b2SubStep_ParallelFor( context, PredictTask, f->filePending ? f->count : f->activeCount, 256, f );
}

// Makes room for the pairs of the particles this call covers. Short of room, it frees the array, since nothing in it
// is kept, and makes one a quarter larger than needed so that a slowly growing liquid does not make a new one every few
// substeps, but never larger than the particles' room, B2F_PAIRS_PER_PARTICLE for each particle of capacity, which
// follows the room as b2fGrow grows it. The array never shrinks, as the particles' room does not.
static void GrowPairs( b2fFluid* f, int particles )
{
	int needed = B2F_PAIRS_PER_PARTICLE * particles;
	if ( needed > f->pairs.capacity )
	{
		int room = B2F_PAIRS_PER_PARTICLE * f->capacity;
		int capacity = b2MaxInt( b2MinInt( needed + needed / 4, room ), needed );
		b2Free( f->pairs.data, (size_t)f->pairs.capacity * sizeof( b2fPair ) );
		f->pairs.data = b2Alloc( (size_t)capacity * sizeof( b2fPair ) );
		f->pairs.capacity = capacity;
	}
	f->pairs.count = needed;
}

// The pair passes, for liquid of one size, one liquid or several: each pair of awake particles is worked out once and
// added to both, rather than once from each side as the passes above do. Sizes that vary keep the passes above: there a
// particle's window is set by the largest size near it, so the later half of one particle's window need not hold the
// other, and each side of a pair weighs the other by its own size. Making them work out each pair once too is left for
// later.
//
// The awake particles are cut into chunks by count alone (b2fPairChunk), and each chunk's task lists its pairs and adds
// their densities into sums of its own (b2fPairSearch), over its particles and those after them that its pairs reach,
// which with sorted particles is at most a few rows of cells past its end. A second task for each chunk adds into its
// particles' sums those of the chunks before it, nearest first, so every sum is added in an order that depends on the
// particles alone, and any number of workers gives the same bits. The moves go the same way (b2fPairMoves). This is the
// per-task buffers reduced in a fixed order that the passes above gave up for gathering each pair from both sides
// (findings 5, 133).
//
// Asleep particles take part as in the passes above, each from its own side: an awake particle adds its asleep
// neighbours' densities and moves to its own sums alone, from the sleep grid, since they do not move; the shell works out
// its density as the passes above do, with its own pairs, which ShellWakes reads; and an asleep particle not yet filed
// apart from the awake ones, found in the pair lists only from one side, looks for fast neighbours in the grids.
static inline bool UsesPairPasses( const b2fFluid* f )
{
	return f->adaptive == false;
}

// A particle's state as the move loops read it: its pressure and near pressure from its own liquid's settings
// (b2fPairPressure), and its velocity
static inline b2fPairState PairState( const b2fFluid* f, int i, const b2fPairPressure* p )
{
	float excess = TensileClamp( f->rho[i] - f->restDensity, p->tensile );
	return ( b2fPairState ){ p->stiffness * excess, p->nearStiffness * f->rhoNear[i], f->vx[i], f->vy[i] };
}

// The span of particle i's window in the sleep grid, as the density pass above searches it
static inline b2fSpan SleepSpan( const b2fFluid* f, int i )
{
	bool trim = f->pairSettings.liquids == false && Trims( f, &f->sleepGrid );
	return b2fWindowSpan( &f->sleepGrid, f->pos[i], f->radius, f->sleepWindow[i], trim );
}

// The density awake particle i finds round it in the sleep grid
static inline void SleepDensity( const b2fFluid* f, int i, float sums[2], int width )
{
	b2fSpan spans[2] = { { 0, -1, 0, -1 }, SleepSpan( f, i ) };
	b2fPair pairs[B2F_PAIRS_PER_PARTICLE];
	DensitySums( f, i, spans, pairs, sums, f->pairSettings.liquids == false, width );
}

// The moves of awake particle i from its asleep neighbours, which do not move, taken from out: the pair terms of the
// move loops, one pair at a time in candidate order
static void SleepMoves( const b2fFluid* f, int i, b2fPairState si, b2fPairMove* out )
{
	const b2fPairSettings* set = &f->pairSettings;
	const b2fGrid* grid = &f->sleepGrid;
	const int* start = grid->start.data;
	b2fSpan span = SleepSpan( f, i );
	b2fCoord x = f->pos[i].x, y = f->pos[i].y;
	float h2 = f->radius * f->radius;
	int li = f->liquid[i], cell = f->sleepCell[i];
	uint32_t sees = f->liquidSees[li];
	for ( int row = span.y0; row <= span.y1; ++row )
	{
		for ( int j = start[cell + row * grid->width + span.x0], end = start[cell + row * grid->width + span.x1 + 1]; j < end; ++j )
		{
			float dx = (float)( f->pos[j].x - x ), dy = (float)( f->pos[j].y - y ), d2 = dx * dx + dy * dy;
			if ( d2 >= h2 || d2 <= 1e-12f || ( sees >> f->liquid[j] & 1u ) == 0 )
			{
				continue;
			}
			const b2fPairTerms* t = set->liquids ? &f->pairTerms[li][f->liquid[j]] : &set->one;
			b2fPairState sj = PairState( f, j, f->pairPressure + f->liquid[j] );
			float l = sqrtf( d2 ), q = 1.0f - l * set->inv, rl = 1.0f / l;
			float e = ( si.pressure + sj.pressure ) * q + ( ( si.nearPressure + sj.nearPressure ) * q ) * q;
			e -= ( t->pull * q ) * ( 1.0f - 2.0f * q );
			float d = e * rl * t->weight;
			out->x -= d * dx;
			out->y -= d * dy;
			float u = ( ( si.vx - sj.vx ) * dx + ( si.vy - sj.vy ) * dy ) * rl;
			if ( set->viscous && u > 0.0f )
			{
				float v = q * ( u * ( t->sigma + t->beta * u ) ) * rl * t->weight;
				out->viscX -= v * dx;
				out->viscY -= v * dy;
			}
		}
	}
}

// OfferSprings over a chunk's list: particle i's pairs are each pair once, so it offers all of them, the first
// B2F_PAIRS_PER_PARTICLE, whatever the ids. The test is the same from either end.
static void OfferPairSprings( b2fFluid* f, const b2fPairChunk* chunk, int i, int at )
{
	uint32_t offers = 0;
	const b2LiquidDef* def = &f->liquids[f->liquid[i]].def;
	if ( def->springStiffness > 0.0f && f->asleep[i] == 0 && f->springCount[i] < B2F_SPRINGS_PER_PARTICLE )
	{
		int n = b2MinInt( f->pairCounts[i], B2F_PAIRS_PER_PARTICLE );
		bool forming = def->formSpringsAfterSpawn || f->springFormed[i] == false;
		int first = f->springStart.data[i], last = f->springStart.data[i + 1];
		const int* list = f->springList.data;
		const b2fSpringWork* work = f->springWork.data;
		for ( int p = 0; p < n; ++p )
		{
			int j = chunk->first + chunk->j[at + p];
			if ( f->liquid[j] != f->liquid[i] || f->asleep[j] != 0 || f->springCount[j] >= B2F_SPRINGS_PER_PARTICLE ||
				 ( forming == false && f->springFormed[j] ) )
			{
				continue;
			}
			bool found = false;
			for ( int e = first; e < last && found == false; ++e )
			{
				found = work[list[e]].a == j || work[list[e]].b == j;
			}
			offers |= found ? 0u : 1u << p;
		}
	}
	f->springOffers[i] = offers;
}

// FormSprings over the chunks' lists, on one thread, in particle order and each particle's pairs in order
static void FormPairSprings( b2fFluid* f )
{
	for ( int c = 0; c < f->pairChunkCount; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		int at = 0;
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			uint32_t offers = f->springOffers[i];
			while ( offers != 0 && f->springCount[i] < B2F_SPRINGS_PER_PARTICLE )
			{
				int p = (int)b2CTZ32( offers );
				offers &= offers - 1u;
				int j = chunk->first + chunk->j[at + p];
				if ( f->springCount[j] < B2F_SPRINGS_PER_PARTICLE )
				{
					b2fSpring spring = { f->id[i], f->id[j], chunk->l[at + p] };
					b2Array_Push( f->springs, spring );
					f->springCount[i] += 1;
					f->springCount[j] += 1;
				}
			}
			at += f->pairCounts[i];
		}
	}
}

static void PairSearchTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	for ( int c = start; c < end; ++c )
	{
		b2fPairChunk* chunk = f->pairChunks + c;
		if ( chunk->searched )
		{
			continue;
		}
		b2fPairDensity* sums = f->pairDensity + chunk->at;
#if defined( B2_SIMD_HAS_WIDTH_8 )
		if ( f->world->simdWidth == 8 )
		{
			chunk->searched = b2fPairSearchW8( f, chunk, sums );
			continue;
		}
#endif
		chunk->searched = b2fPairSearchW4( f, chunk, sums );
	}
}

// Adds into chunk c's sums for its own particles those of the chunks before it whose pairs reach them, nearest first.
// Each chunk's task writes only its own particles' sums, which the chunks after it never read.
static void AddEarlierSums( const b2fFluid* f, int c, float* own, const float* all, int floats )
{
	const b2fPairChunk* chunk = f->pairChunks + c;
	for ( int m = c - 1; m >= 0 && f->pairChunks[m].reach > chunk->first; --m )
	{
		const b2fPairChunk* earlier = f->pairChunks + m;
		const float* in = all + floats * ( earlier->at + chunk->first - earlier->first );
		int n = floats * ( b2MinInt( earlier->reach, chunk->last ) - chunk->first );
		for ( int k = 0; k < n; ++k )
		{
			own[k] += in[k];
		}
	}
}

// Each awake particle's density from the chunks' sums, its asleep neighbours and the walls, and the state the move loops
// read; its spring offers; and for an asleep one, whether it wakes
static void PairDensityTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	int width = f->world->simdWidth;
	bool sleepGrid = f->settledCount > 0, liquids = f->pairSettings.liquids;
	b2fPairPressure one = f->pairPressure[0];
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		b2fPairDensity* own = f->pairDensity + chunk->at;
		AddEarlierSums( f, c, &own->rho, &f->pairDensity->rho, 2 );
		int at = 0;
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			float rho = own[i - chunk->first].rho, nearRho = own[i - chunk->first].nearRho;
			if ( sleepGrid && f->sleepWindow[i] >= 0 )
			{
				float sums[2];
				SleepDensity( f, i, sums, width );
				rho += sums[0];
				nearRho += sums[1];
			}
			f->rho[i] = rho + f->wallDensity[i];
			f->rhoNear[i] = nearRho + f->wallNearDensity[i];
			f->pairState[i] = PairState( f, i, liquids ? f->pairPressure + f->liquid[i] : &one );
			if ( f->springy )
			{
				OfferPairSprings( f, chunk, i, at );
			}
			if ( f->asleep[i] != 0 && ShellWakes( f, i, NULL ) )
			{
				f->wake[i] |= B2F_WAKE_NOW;
			}
			at += f->pairCounts[i];
		}
	}
}

static void PairMoveTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		b2fPairMove* sums = f->pairMove + chunk->at;
#if defined( B2_SIMD_HAS_WIDTH_8 )
		if ( f->world->simdWidth == 8 )
		{
			b2fPairMovesW8( f, chunk, sums );
			continue;
		}
#endif
		b2fPairMovesW4( f, chunk, sums );
	}
}

// Each awake particle's move from the chunks' sums and its asleep neighbours, and then the moves applied, which read
// nothing of other particles
static void PairApplyTask( int start, int end, int worker, void* context )
{
	b2fFluid* f = context;
	bool sleepGrid = f->settledCount > 0;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		b2fPairMove* own = f->pairMove + chunk->at;
		AddEarlierSums( f, c, &own->x, &f->pairMove->x, 4 );
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			b2fPairMove move = own[i - chunk->first];
			if ( sleepGrid && f->sleepWindow[i] >= 0 && f->asleep[i] == 0 )
			{
				SleepMoves( f, i, f->pairState[i], &move );
			}
			f->dx[i] = move.x;
			f->dy[i] = move.y;
			f->viscX[i] = move.viscX;
			f->viscY[i] = move.viscY;
		}
		ApplyTask( chunk->first, chunk->last, worker, f );
	}
}

static void ShellDensityTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	DensityRange( f, f->activeCount + start, f->activeCount + end, f->activeCount );
}

// What the passes read of the liquids' settings this substep
static void PairSettings( b2fFluid* f )
{
	b2fPairSettings* set = &f->pairSettings;
	float h = f->radius, dt = f->h, step = b2fStepScale( dt ), scale = 0.5f * step * h;
	set->inv = 1.0f / h;
	set->liquids = f->liquidCount > 1;
	set->trim = Trims( f, &f->grid );
	set->viscous = false;
	for ( int a = 0; a < f->liquidCount; ++a )
	{
		const b2LiquidDef* def = &f->liquids[a].def;
		f->pairPressure[a] = ( b2fPairPressure ){ scale * def->tuning.stiffness, scale * def->tuning.nearStiffness, def->tuning.tensilePressure };
		set->viscous = set->viscous || ( f->liquids[a].alive && ( def->viscosity > 0.0f || def->tuning.quadraticViscosity > 0.0f ) );
		for ( int b = 0; b < f->liquidCount; ++b )
		{
			const b2fLiquidPair* pair = &f->liquidPairs[a][b];
			f->pairTerms[a][b] = ( b2fPairTerms ){ pair->weight, 0.5f * pair->cohesion * step * h, 0.5f * dt * pair->viscosity,
												  0.5f * dt * pair->quadraticViscosity };
		}
	}
	set->one = f->pairTerms[0][0];
	set->one.weight = 1.0f;
}

// Room for a chunk's lists: what it had, or more if it ran out of room or was given more particles
static void GrowPairChunk( b2fPairChunk* chunk, int capacity )
{
	size_t entry = sizeof( int ) + 3 * sizeof( float );
	b2Free( chunk->j, (size_t)chunk->capacity * entry );
	chunk->j = b2Alloc( (size_t)capacity * entry );
	chunk->x = (float*)( chunk->j + capacity );
	chunk->y = chunk->x + capacity;
	chunk->l = chunk->y + capacity;
	chunk->capacity = capacity;
}

// Cuts the awake particles into chunks by count alone and makes room for their lists and sums
static void PlanPairChunks( b2fFluid* f )
{
	int n = f->activeCount;
	int size = b2MaxInt( ( n + B2F_PAIR_CHUNKS - 1 ) / B2F_PAIR_CHUNKS, B2F_PAIR_CHUNK_LEAST );
	int count = ( n + size - 1 ) / size;
	const b2fGrid* grid = &f->grid;
	int r = grid->uniformWindow, cells = grid->width * grid->height, at = 0;
	for ( int c = 0; c < count; ++c )
	{
		b2fPairChunk* chunk = f->pairChunks + c;
		chunk->first = c * size;
		chunk->last = b2MinInt( chunk->first + size, n );
		// Particles are sorted by cell, so the furthest any of its particles' windows reach is the last one's
		int furthest = b2MinInt( f->cell[chunk->last - 1] + r * grid->width + r + 1, cells );
		chunk->reach = b2MaxInt( grid->start.data[furthest], chunk->last );
		chunk->at = at;
		chunk->searched = false;
		at += chunk->reach - chunk->first;
		// A particle of a pool at rest finds about 6 pairs in its half window
		int least = 8 * ( chunk->last - chunk->first ) + 2 * B2F_PAIR_PAD;
		if ( chunk->capacity < least )
		{
			GrowPairChunk( chunk, least );
		}
	}
	f->pairChunkCount = count;

	if ( at > f->pairSumRoom )
	{
		int room = at + at / 4;
		b2Free( f->pairDensity, (size_t)f->pairSumRoom * sizeof( b2fPairDensity ) );
		b2Free( f->pairMove, (size_t)f->pairSumRoom * sizeof( b2fPairMove ) );
		f->pairDensity = b2Alloc( (size_t)room * sizeof( b2fPairDensity ) );
		f->pairMove = b2Alloc( (size_t)room * sizeof( b2fPairMove ) );
		f->pairSumRoom = room;
	}
	if ( n > f->pairRoom )
	{
		int room = n + n / 4;
		b2Free( f->pairCounts, (size_t)f->pairRoom * sizeof( int ) );
		b2Free( f->pairState, (size_t)f->pairRoom * sizeof( b2fPairState ) );
		f->pairCounts = b2Alloc( (size_t)room * sizeof( int ) );
		f->pairState = b2Alloc( (size_t)room * sizeof( b2fPairState ) );
		f->pairRoom = room;
	}
}

static void RelaxPairs( b2fFluid* f, b2SubStepContext* context )
{
	PairSettings( f );
	if ( f->shellCount > 0 )
	{
		GrowPairs( f, f->shellCount );
		b2SubStep_ParallelFor( context, ShellDensityTask, f->shellCount, 256, f );
	}
	if ( f->activeCount == 0 )
	{
		return;
	}

	PlanPairChunks( f );
	// A chunk whose lists ran out of room is given twice the room and searched again, alone, which gives what it would
	// have given with the room from the start
	for ( ;; )
	{
		b2SubStep_ParallelFor( context, PairSearchTask, f->pairChunkCount, 1, f );
		bool again = false;
		for ( int c = 0; c < f->pairChunkCount; ++c )
		{
			b2fPairChunk* chunk = f->pairChunks + c;
			if ( chunk->searched == false )
			{
				GrowPairChunk( chunk, 2 * chunk->capacity );
				again = true;
			}
		}
		if ( again == false )
		{
			break;
		}
	}
	b2SubStep_ParallelFor( context, PairDensityTask, f->pairChunkCount, 1, f );
	if ( f->springy )
	{
		FormPairSprings( f );
	}
	b2SubStep_ParallelFor( context, PairMoveTask, f->pairChunkCount, 1, f );
	b2SubStep_ParallelFor( context, PairApplyTask, f->pairChunkCount, 1, f );
}

void b2fFreePairs( b2fFluid* f )
{
	for ( int c = 0; c < B2F_PAIR_CHUNKS; ++c )
	{
		b2Free( f->pairChunks[c].j, (size_t)f->pairChunks[c].capacity * ( sizeof( int ) + 3 * sizeof( float ) ) );
	}
	b2Free( f->pairDensity, (size_t)f->pairSumRoom * sizeof( b2fPairDensity ) );
	b2Free( f->pairMove, (size_t)f->pairSumRoom * sizeof( b2fPairMove ) );
	b2Free( f->pairCounts, (size_t)f->pairRoom * sizeof( int ) );
	b2Free( f->pairState, (size_t)f->pairRoom * sizeof( b2fPairState ) );
}

// The pairs are scratch for this call, grown here on the thread that runs the substep, outside the parallel loops. Not
// on the world's arena: the substep runs inside the solver's tasks, while b2SplitIslandTask may be allocating from it on
// another thread.
void b2fRelaxDensity( b2fFluid* f, b2SubStepContext* context )
{
	if ( UsesPairPasses( f ) )
	{
		RelaxPairs( f, context );
		return;
	}
	GrowPairs( f, f->activeCount + f->shellCount );
	b2SubStep_ParallelFor( context, DensityTask, f->activeCount + f->shellCount, 256, f );
	if ( f->springy )
	{
		FormSprings( f );
	}
	b2SubStep_ParallelFor( context, AccumulateTask, f->activeCount, 256, f );
	b2SubStep_ParallelFor( context, ApplyTask, f->activeCount, 256, f );
}

void b2fUpdateVelocities( b2fFluid* f, b2SubStepContext* context )
{
	b2SubStep_ParallelFor( context, VelocityTask, f->activeCount, 256, f );
	uint64_t ticks = b2GetTicks();
	b2SubStep_ParallelFor( context, ShellEndTask, f->shellCount, 256, f );
	// Groups whose particles are all ready fall asleep together, and those of which some woke in this substep wake
	// together, before the next substep works out their springs
	if ( f->springy && ( f->sleepOn || f->springAsleep != 0 ) )
	{
		b2fSpringGroups( f, true );
	}
	if ( f->sleepOn || f->asleepCount > 0 )
	{
		b2fCountAsleep( f );
	}
	f->profile.sleep += b2GetMilliseconds( ticks );
}
