// SPDX-License-Identifier: MIT
// Sand: liquids with a friction angle (b2LiquidDef::frictionAngle) hold a shear stress besides their pressure.
//
// Each particle keeps the traceless part of its stress from substep to substep (b2fFluid::shear), as the elastoplastic
// SPH of Bui et al. 2008 does, restated by Yang et al. 2017 section 3.1: it grows with the traceless part of the strain,
// turns with the material (the Jaumann rate, Bui's Eq. 25), and is scaled back to the yield limit (their Eq. 31-33). The
// limit here is the sine of the friction angle times the pressure, which is Mohr-Coulomb's in two dimensions. Below it the
// stress is a stiff spring that holds a slope at rest; at it, it is friction that lets the sand flow. Friction worked out
// afresh in each substep instead, a pass at a time, slows a slope but never stops it (Ihmsen et al. 2013 section 3.2;
// box2d-fluids findings 148).
//
// The stress moves pairs as the pressure does: a pair's push along the line between its ends is ( Pi + Pj ) q, and the
// stress adds the vector ( Si + Sj ) n q. A wall counts as sand moving with the shape and in the state of the particle
// beside it, as Bui et al. 2008 give boundary particles their stress (Eq. 75), over the half plane the wall table is
// worked out for.
//
// The stress is kept as a number like stiffness times density error, without the substep or the particle's size, which
// ShearScale puts in, so it holds the same load at any substep and size.
#include "fluid_internal.h"

#include "physics_world.h"
#include "solver.h"

#include <string.h>

// What a particle's near pressure counts as in the pressure the yield limit goes by, beside a pressure of 1: the near
// push is q times the push of a pressure as large, and the first ring of a lattice at rest is at q = 0.44
#define B2F_NEAR_SHARE 0.44f

// How far the gradient leans to none, as a share of the interaction radius squared: it is worked out by least squares,
// which few neighbours, or neighbours in a line, leave open
#define B2F_GRADIENT_LEAN 0.05f

// How long, in seconds, the damper beside the stress's spring takes to match it (Kelvin and Voigt's solid). Without it a
// settled bed shook at 0.01-0.03 m/s for good; with it it rests at 0.0001.
#define B2F_SHEAR_DAMPING 0.016f

// The most a particle's damper may be at the substep scale step, squeezed to density times rest. All pairs move at once,
// so a substep overshoots, and rings, once its gains are too large: with m the pressure's gain, g the stress's, G its
// spring and D its damper, a small error stays bounded while 3 m + g ( G + 2 D ) < 4. On a lattice of sand at the default
// stiffness m is 0.46 at rest density and 1.9 more for each part of density over it, and more by 0.63 times the sine of the
// friction angle for the stress it already holds; a pull between the grains, which damp sand has, adds 2.3 of its cohesion to m;
// g is 0.8 times density over rest (box2d-fluids findings 149 and 156). Both go with the step scale and m with stiffness. Four fifths of that is taken.
static inline float MostDamping( float density, float step, float sine, float cohesion, float pressureStiffness, float shearStiffness )
{
	float squeeze = density > 1.0f ? density : 1.0f;
	float m = ( ( 0.46f + 1.9f * ( squeeze - 1.0f ) ) * ( pressureStiffness / 0.035f ) + 2.3f * cohesion ) * ( 1.0f + 0.63f * sine ), g = 0.8f * squeeze;
	float most = 0.8f * 0.5f * ( ( 4.0f / step - 3.0f * m ) / g - shearStiffness );
	return most > 0.0f ? most : 0.0f;
}

// From the stress kept to the move it gives per pair, as PairState and PairSettings scale the pressure
static inline float ShearScale( const b2fFluid* f, int i )
{
	float scale = 0.5f * b2fStepScale( f->h );
	if ( f->pairSettings.sized )
	{
		float h = 2.0f * b2fLatticeSize( f->size[i] );
		return scale * h * h;
	}
	return scale * f->radius;
}

static inline bool IsGrain( const b2fFluid* f, int i )
{
	return ( f->grainLiquids >> f->liquid[i] & 1u ) != 0;
}

// Adds what one neighbour, at offset x, y and moving by u, v beside the particle in a substep, gives its gradient
static inline void AddGradient( b2fShearSum* s, float weight, float x, float y, float u, float v )
{
	float wx = weight * x, wy = weight * y;
	s->xx += wx * x, s->xy += wx * y, s->yy += wy * y;
	s->ux += wx * u, s->uy += wy * u, s->vx += wx * v, s->vy += wy * v;
}

// How far particle i moved in the last substep. Prediction has added this substep's gravity to its velocity since, which
// is taken off again: what a particle rests on takes gravity's share back, so it is no strain, and an asleep neighbour or
// a wall has had none added. One woken since the prediction still has the zero velocity it slept with.
b2Vec2 b2fLastMove( const b2fFluid* f, int i )
{
	float vx = f->vx[i], vy = f->vy[i], h = f->h;
	if ( f->asleep[i] != 0 || ( vx == 0.0f && vy == 0.0f ) )
	{
		return b2Vec2_zero;
	}
	float fall = h * f->liquids[f->liquid[i]].def.gravityScale;
	return ( b2Vec2 ){ h * ( vx - fall * f->worldGravity.x ), h * ( vy - fall * f->worldGravity.y ) };
}

// The pairs' part of each particle's displacement gradient, both ends of each pair at once (fluid_pairs_wide.inl)
void b2fShearGradientTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	for ( int k = start; k < end; ++k )
	{
		const b2fPairChunk* c = f->pairChunks + k;
#if defined( B2_SIMD_HAS_WIDTH_8 )
		if ( f->world->simdWidth == 8 )
		{
			b2fShearGradientsW8( f, c, f->pairShear + c->at );
			continue;
		}
#endif
		b2fShearGradientsW4( f, c, f->pairShear + c->at );
	}
}

// The asleep neighbours', which hold still
static void AsleepGradient( const b2fFluid* f, int i, b2Vec2 move, b2fShearSum* sum )
{
	const b2fGrid* grid = &f->sleepGrid;
	const int* start = grid->start.data;
	int cell = f->sleepCell[i], r = f->sleepWindow[i];
	b2fLiquidSet sees = f->liquidSees[f->liquid[i]];
	for ( int row = -r; row <= r; ++row )
	{
		for ( int j = start[cell + row * grid->width - r], end = start[cell + row * grid->width + r + 1]; j < end; ++j )
		{
			float x = (float)( f->pos[j].x - f->pos[i].x ), y = (float)( f->pos[j].y - f->pos[i].y ), d2 = x * x + y * y;
			float h = b2fLatticeSize( f->size[i] + f->size[j] ), t = 2.0f * f->size[j] / ( f->size[i] + f->size[j] );
			if ( d2 < h * h && IsGrain( f, j ) && ( sees >> f->liquid[j] & 1u ) != 0 )
			{
				AddGradient( sum, ( 1.0f - sqrtf( d2 ) / h ) * t * t, x, y, -move.x, -move.y );
			}
		}
	}
}

// The walls': the half plane behind each contact, moving with the shape
static void WallGradient( const b2fFluid* f, int i, b2Vec2 move, b2fShearSum* sum )
{
	const b2fContact* contacts = f->contacts + B2F_CONTACTS_PER_PARTICLE * i;
	float radius = 2.0f * b2fLatticeSize( f->size[i] );
	for ( int c = 0; c < f->contactCount[i]; ++c )
	{
		int at = b2ClampInt( (int)( ( 1.0f - contacts[c].share ) * (float)B2F_WALL_TABLE_SIZE + 0.5f ), 0, B2F_WALL_TABLE_SIZE );
		const float* t = b2fWallMoments[at];
		const b2fBody* body = f->bodies.data + contacts[c].bodyIndex;
		float nx = contacts[c].normalX, ny = contacts[c].normalY;
		float out = t[0] * radius, along2 = t[1] * radius * radius, out2 = t[2] * radius * radius;
		float d = ( 1.0f - contacts[c].share ) * radius;
		b2Vec2 r = { (float)( f->pos[i].x - body->center.x ) - d * nx, (float)( f->pos[i].y - body->center.y ) - d * ny };
		float u = f->h * ( body->motion.linearVelocity.x - body->motion.angularVelocity * r.y ) - move.x;
		float v = f->h * ( body->motion.linearVelocity.y + body->motion.angularVelocity * r.x ) - move.y;
		sum->xx += out2 * nx * nx + along2 * ny * ny;
		sum->xy += ( out2 - along2 ) * nx * ny;
		sum->yy += out2 * ny * ny + along2 * nx * nx;
		sum->ux -= out * nx * u, sum->uy -= out * ny * u, sum->vx -= out * nx * v, sum->vy -= out * ny * v;
	}
}

// Each awake particle's new stress, from its gradient
void b2fShearStressTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fFluid* f = context;
	bool sleepGrid = f->settledCount > 0;
	float damp = B2F_SHEAR_DAMPING / f->h, step = b2fStepScale( f->h ), invRest = 1.0f / f->restDensity;
	for ( int k = start; k < end; ++k )
	{
		const b2fPairChunk* chunk = f->pairChunks + k;
		b2fShearSum* own = f->pairShear + chunk->at;
		b2fAddEarlierSums( f, k, &own->xx, &f->pairShear->xx, sizeof( b2fShearSum ) / sizeof( float ) );
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			if ( IsGrain( f, i ) == false || f->asleep[i] != 0 )
			{
				float held = IsGrain( f, i ) ? ShearScale( f, i ) : 0.0f;
				f->shearNow[i] = ( b2Vec2 ){ held * f->shear[i].x, held * f->shear[i].y };
				continue;
			}
			b2fShearSum s = own[i - chunk->first];
			if ( sleepGrid && f->sleepWindow[i] >= 0 )
			{
				AsleepGradient( f, i, f->shearNow[i], &s );
			}
			WallGradient( f, i, f->shearNow[i], &s );

			const b2LiquidDef* def = &f->liquids[f->liquid[i]].def;
			float radius = 2.0f * b2fLatticeSize( f->size[i] ), lean = B2F_GRADIENT_LEAN * radius * radius;
			float a = s.xx + lean, b = s.xy, d = s.yy + lean, inv = 1.0f / ( a * d - b * b );
			float ux = inv * ( s.ux * d - s.uy * b ), uy = inv * ( s.uy * a - s.ux * b );
			float vx = inv * ( s.vx * d - s.vy * b ), vy = inv * ( s.vy * a - s.vx * b );
			float stretch = 0.5f * ( ux - vy ), shear = 0.5f * ( uy + vx ), spin = vx - uy;

			// Compression counts as positive, as the pressure does
			b2Vec2 old = f->shear[i];
			float stiffness = def->tuning.shearStiffness;
			float xx = old.x - spin * old.y - stiffness * stretch, xy = old.y + spin * old.x - stiffness * shear;
			float excess = f->rho[i] - f->restDensity;
			// As the pairs push: below rest density the pressure takes from the near push, down to none
			excess = excess > 0.0f ? excess : def->tuning.tensilePressure * excess;
			float pressure = b2MaxFloat( def->tuning.stiffness * excess + B2F_NEAR_SHARE * def->tuning.nearStiffness * f->rhoNear[i], 0.0f );
			float sine = b2fGrainSine( f, i ), limit = sine * pressure, size2 = xx * xx + xy * xy;
			float cut = size2 > limit * limit ? limit / sqrtf( size2 ) : 1.0f;
			xx *= cut, xy *= cut;
			f->shear[i] = ( b2Vec2 ){ xx, xy };

			// This substep's stress is that and a damper's, which rests the spring, still within the limit
			float damping = b2MinFloat( stiffness * damp, MostDamping( f->rho[i] * invRest, step, sine, def->cohesion * b2fBond( f, i ), def->tuning.stiffness, stiffness ) );
			xx -= damping * stretch, xy -= damping * shear;
			size2 = xx * xx + xy * xy;
			cut = size2 > limit * limit ? limit / sqrtf( size2 ) : 1.0f;
			cut *= ShearScale( f, i );
			f->shearNow[i] = ( b2Vec2 ){ cut * xx, cut * xy };
		}
	}
}

// The stress's move of awake particle i from asleep neighbour j, at offset dx, dy and distance l, with the pair's q and
// one over its reach, before the pair's weight
b2Vec2 b2fShearAsleepMove( const b2fFluid* f, int i, int j, float dx, float dy, float l, float q, float ih )
{
	if ( IsGrain( f, i ) == false || IsGrain( f, j ) == false )
	{
		return b2Vec2_zero;
	}
	float k = ShearScale( f, j ), xx = f->shearNow[i].x + k * f->shear[j].x, xy = f->shearNow[i].y + k * f->shear[j].y;
	float e = ( f->pairSettings.sized ? ih : 1.0f ) * q / l;
	return ( b2Vec2 ){ -e * ( xx * dx + xy * dy ), -e * ( xy * dx - xx * dy ) };
}

// The stress's part of a contact's move, for a wall whose pressure's part is push: along the normal, but never a pull,
// and across it at most the liquid's friction times the whole push, Coulomb's law. radius is the particle's.
void b2fShearWallMove( const b2fFluid* f, int i, float radius, float friction, b2fContact* contact )
{
	if ( IsGrain( f, i ) == false )
	{
		return;
	}
	// shearNow is for half a pair, and in the pair's units with sizes that vary: a wall gives the whole of it
	float nx = contact->normalX, ny = contact->normalY, k = 2.0f * contact->pressureWeight / ( f->pairSettings.sized ? radius : 1.0f );
	float x = k * ( f->shearNow[i].x * nx + f->shearNow[i].y * ny ), y = k * ( f->shearNow[i].y * nx - f->shearNow[i].x * ny );
	float push = contact->move + x * nx + y * ny, slide = y * nx - x * ny;
	push = push > 0.0f ? push : 0.0f;
	float limit = friction * push;
	contact->move = push;
	contact->slide = b2ClampFloat( slide, -limit, limit );
}
