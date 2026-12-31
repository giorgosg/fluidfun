// SPDX-License-Identifier: MIT
// Implicit viscosity: liquids with b2LiquidDef::kinematicViscosity drag on every neighbour, sliding past or pulling
// away as well as closing in, and stay stable however thick.
//
// After Weiler et al. 2018, "A Physically Consistent Implicit Viscosity Solver for SPH Fluids", section 4. Each pair
// pulls the two speeds along the line between its ends together (their Eq. 7), which leaves a body that turns as a
// whole alone. The speeds are the ones that hold once all the pairs have pulled (Eq. 8-10), found by conjugate
// gradients. As every pair gives one end what it takes from the other, the liquid's momentum is kept after any number
// of rounds: each round only adds sums of such pairs. The solve weighs particles by mass, so it is symmetric with sizes
// that vary. The paper's block Jacobi preconditioner is left out: it saves up to a third of the rounds with sizes that vary
// and none with one size, a round is about a fortieth of the step, and the momentum would hold only once the solve is
// done.
//
// Two thick liquids drag on each other by the harmonic mean of their viscosities, as Lagree et al. 2011 have it where two
// liquids meet (their Eq. 2.8), so a thin liquid does not drag on a thick one.
//
// The conjugate gradients are Chronopoulos and Gear's 1989 form, which takes both its dot products from one pass over
// the particles, so a round is three parallel loops: the pairs, the particles' own part, and the step. The pairs'
// lines, the masses and the walls' part are worked out once, before the rounds. The loops are in
// fluid_viscous_wide.inl.
//
// It runs on the pairs the density pass found, from the speeds prediction left, then moves the particles by their
// change of speed and works out the pairs' densities again. A wall counts as a half plane of the liquid that moves with
// the shape, over the same kernel, in the part of the matrix that is the particle's own. A body that forces move is
// part of the solve, its velocity and spin unknown as the particles' are and weighed by its mass and inertia, so it
// takes what the liquid near it gives and the momentum of the two together is kept. Its velocity held still in the
// solve, and the drag not given back, a crate afloat was pushed on by the liquid it had dragged along and never came to
// rest.
#include "fluid_internal.h"
#include "physics_world.h"

#include <string.h>

// Rounds go on until this share of the first error is left, or for this many. Thicker liquid takes more, about 10 at 1
// m^2/s and 19 at 10 from nothing, and about 3 along the last change. A set number would make thick liquid thinner than
// asked.
#define B2F_VISCOUS_LEFT 0.02
#define B2F_VISCOUS_ROUNDS 40

// A body that forces move, in the solve: its velocity and spin x, what is left u, the matrix times it, and the
// directions, all over its mass and inertia
struct b2fViscousBody
{
	double x[3], u[3], out[3], p[3], s[3], mass[3], inverse[3], left[3];
	bool on, held; // held: it touches liquid that a wall holds
};

// A particle within reach of such a body: what its drag weighs along the contact and across, and the drag it last gave
struct b2fViscousTouch
{
	int particle, body;
	float along, across;
	b2Vec2 normal, arm, force;
};

// What the walls near a particle weigh together, and their pull at the walls' own speeds
struct b2fViscousWall
{
	int particle;
	float xx, xy, yy;
	b2Vec2 push;
};

// A body's last change while the bodies are listed anew
struct b2fViscousKept
{
	b2BodyId id;
	b2Vec2 change;
	float turn;
};

typedef struct b2fViscousPass
{
	b2fFluid* f;
	b2fViscousFloats v;
	float alpha, beta;
	bool start;
	double dots[B2F_PAIR_CHUNKS], along[B2F_PAIR_CHUNKS];
} b2fViscousPass;

static inline float Viscosity( const b2fFluid* f, int i )
{
	return f->liquids[f->liquid[i]].def.kinematicViscosity;
}

static inline float Mass( const b2fFluid* f, int i )
{
	// As the liquid's mass is worked out (fluid.c), so a body meets its real weight
	return f->liquids[f->liquid[i]].def.density * (float)b2fRestArea( f->size[i] ) / B2F_REST_FILL;
}

// What a wall's drag on a particle weighs, before the wall's table
static inline float WallFactor( const b2fFluid* f, int i )
{
	float h = 2.0f * b2fLatticeSize( f->size[i] );
	return f->h * Viscosity( f, i ) * Mass( f, i ) * B2F_VISCOUS_KERNEL / ( h * h );
}

static inline int WallAt( const b2fContact* contact )
{
	return b2ClampInt( (int)( 32.0f * ( 1.0f - contact->share ) + 0.5f ), 0, 32 );
}

static inline bool Moves( const b2fBody* body )
{
	return body->awake && body->motion.invMass > 0.0f;
}

// A half plane's part of the kernel's tensor, along its edge and across, times h^2, for an edge at 0 to 32 parts in 32
// of the reach: the sums of ( 1 - r ) / r^3 times x^2 and y^2 over the part of the unit disc past it, on a grid of 200
// a unit
static const float wallAlong[33] = {
	0.7833788f, 0.5919406f, 0.4633315f, 0.3824111f, 0.3180195f, 0.2654525f, 0.2153550f, 0.1799411f, 0.1501056f,
	0.1248860f, 0.1003069f, 0.0827186f, 0.0678406f, 0.0552818f, 0.0431257f, 0.0345306f, 0.0273718f, 0.0214479f,
	0.0158652f, 0.0120459f, 0.0089789f, 0.0065491f, 0.0043847f, 0.0030031f, 0.0019765f, 0.0012372f, 0.0006587f,
	0.0003476f, 0.0001605f, 0.0000602f, 0.0000118f, 0.0000010f, 0.0f,
};
static const float wallAcross[33] = {
	0.7833788f, 0.7267998f, 0.6619402f, 0.6092857f, 0.5592874f, 0.5118909f, 0.4598106f, 0.4178640f, 0.3783455f,
	0.3411995f, 0.3007865f, 0.2685882f, 0.2385834f, 0.2107140f, 0.1808203f, 0.1573754f, 0.1358770f, 0.1162635f,
	0.0956792f, 0.0799315f, 0.0658640f, 0.0534085f, 0.0408205f, 0.0316132f, 0.0237861f, 0.0172597f, 0.0111770f,
	0.0071733f, 0.0041846f, 0.0021044f, 0.0006659f, 0.0001172f, 0.0f,
};

// Whether asleep particles may lie within reach of an awake one
static inline bool BesideAsleep( const b2fFluid* f, int i )
{
	return f->settledCount > 0 && f->sleepWindow[i] >= 0 && f->asleep[i] == 0;
}

// The drag of the asleep particles round awake particle i: the pairs' drag, one at a time. Still as they are,
// they move at what gravity gave every awake particle this substep, which the pressure has yet to take back. At no
// speed they carried part of the weight of the liquid round them, whose density changed by that and woke them.
static void AsleepDrag( const b2fFluid* f, int i, struct b2fViscousWall* wall )
{
	const b2fGrid* grid = &f->sleepGrid;
	const int* start = grid->start.data;
	b2fSpan span = b2fWindowSpan( grid, f->pos[i], f->radius, f->sleepWindow[i], false );
	int liquid = f->liquid[i];
	b2fLiquidSet sees = f->liquidSees[liquid];
	float own = b2fViscousWeight( f, liquid, liquid ), size = f->size[i];
	for ( int row = span.y0; row <= span.y1; ++row )
	{
		int first = f->sleepCell[i] + row * grid->width;
		for ( int j = start[first + span.x0], end = start[first + span.x1 + 1]; j < end; ++j )
		{
			b2Vec2 d = b2SubPos( f->pos[j], f->pos[i] );
			float l = b2Length( d ), ih = 1.0f / b2fLatticeSize( size + f->size[j] ), q = 1.0f - l * ih;
			int other = f->liquid[j];
			float weight = other == liquid ? own : b2fViscousWeight( f, liquid, other );
			if ( q <= 0.0f || l <= 1e-6f || weight <= 0.0f || ( sees >> other & 1u ) == 0 )
			{
				continue;
			}
			float sizes = size * f->size[j], r = ih / l, k = weight * sizes * sizes * q * r * r * r;
			float xx = k * d.x * d.x, xy = k * d.x * d.y, yy = k * d.y * d.y;
			b2Vec2 fall = b2MulSV( f->h * f->liquids[other].def.gravityScale, f->worldGravity );
			wall->xx += xx, wall->xy += xy, wall->yy += yy;
			wall->push.x += xx * fall.x + xy * fall.y, wall->push.y += xy * fall.x + yy * fall.y;
		}
	}
}

// This chunk's sums of what the pairs' drag gives, two floats a particle in the move pass's room
static inline b2Vec2* DragSums( const b2fFluid* f )
{
	return (b2Vec2*)f->pairMove;
}

#if defined( B2_SIMD_HAS_WIDTH_8 )
#define B2F_PICK( f, name ) ( ( f )->world->simdWidth == 8 ? name##W8 : name##W4 )
#else
#define B2F_PICK( f, name ) name##W4
#endif

// Each chunk's masses and first speeds, and how many walls and moving bodies its thick particles touch
static void CountTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fViscousPass* pass = context;
	b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		int walls = 0, touches = 0, pairs = 0;
		for ( int i = f->pairChunks[c].first; i < f->pairChunks[c].last; ++i )
		{
			float mass = Mass( f, i ), inverse = 1.0f / mass;
			for ( int k = 2 * i; k < 2 * i + 2; ++k )
			{
				pass->v.mass[k] = mass, pass->v.inverse[k] = inverse;
			}
			pass->v.x[2 * i] = pass->v.u[2 * i] = f->vx[i];
			pass->v.x[2 * i + 1] = pass->v.u[2 * i + 1] = f->vy[i];
			// Filled up to a multiple of four
			pairs += ( f->pairCounts[i] + 3 ) & ~3;
			bool beside = BesideAsleep( f, i );
			if ( ( f->contactCount[i] == 0 && beside == false ) || Viscosity( f, i ) <= 0.0f )
			{
				continue;
			}
			int moving = 0;
			for ( int k = 0; k < f->contactCount[i]; ++k )
			{
				moving += Moves( f->bodies.data + f->contacts[B2F_CONTACTS_PER_PARTICLE * i + k].bodyIndex ) ? 1 : 0;
			}
			touches += moving;
			walls += moving < f->contactCount[i] || beside ? 1 : 0;
		}
		f->viscousAt[c + 1] = pairs, f->viscousWallAt[c + 1] = walls, f->viscousTouchAt[c + 1] = touches;
	}
}

// The first particle of the piece i is in so far. A link always leads to an earlier one.
static inline int FirstOf( int* link, int i )
{
	while ( link[i] != i )
	{
		link[i] = link[link[i]];
		i = link[i];
	}
	return i;
}

static inline void Join( int* link, int i, int j )
{
	int a = FirstOf( link, i ), b = FirstOf( link, j );
	link[b2MaxInt( a, b )] = b2MinInt( a, b );
}

// The pieces of liquid that hold together by this chunk's pairs, over its particles and those its pairs reach
static void FindPieces( b2fFluid* f, int c )
{
	const b2fPairChunk* chunk = f->pairChunks + c;
	int* link = (int*)( DragSums( f ) + chunk->at );
	for ( int k = 0; k < chunk->reach - chunk->first; ++k )
	{
		link[k] = k;
	}
	const int* j = f->viscousJ + f->viscousAt[c];
	for ( int i = chunk->first; i < chunk->last; ++i )
	{
		// The pairs lead to later particles, so most are new or in this piece already
		int piece = FirstOf( link, i - chunk->first );
		link[i - chunk->first] = piece;
		for ( const int* end = j + f->viscousCounts[i]; j < end; ++j )
		{
			int other = link[*j];
			if ( other == *j )
			{
				link[*j] = b2MinInt( piece, other );
			}
			else if ( other != piece )
			{
				Join( link, piece, other );
				piece = FirstOf( link, piece );
			}
		}
	}
	for ( int k = 0; k < chunk->reach - chunk->first; ++k )
	{
		link[k] = link[link[k]];
	}
	for ( int i = chunk->first; i < chunk->last; ++i )
	{
		f->viscousPieces[i] = chunk->first + link[i - chunk->first];
	}
}

// Joins the chunks' pieces and marks the ones a wall holds, with -1 for their first particle, and the bodies touching
// those
static void HoldPieces( b2fFluid* f )
{
	int chunks = f->pairChunkCount, *pieces = f->viscousPieces;
	for ( int c = 0; c < chunks; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		const int* link = (const int*)( DragSums( f ) + chunk->at );
		for ( int j = chunk->last; j < chunk->reach; ++j )
		{
			int k = j - chunk->first;
			if ( link[k] != k )
			{
				Join( pieces, chunk->first + link[k], j );
			}
		}
	}
	for ( int k = 0; k < f->viscousWallAt[chunks]; ++k )
	{
		const struct b2fViscousWall* w = f->viscousWalls + k;
		int i = w->particle;
		if ( w->xx + w->yy <= 0.0f )
		{
			continue; // nothing asleep in reach after all
		}
		while ( pieces[i] >= 0 && pieces[i] != i )
		{
			i = pieces[i];
		}
		pieces[i] = -1;
	}
}

static inline bool Held( const b2fFluid* f, int i )
{
	const int* pieces = f->viscousPieces;
	while ( pieces[i] >= 0 && pieces[i] != i )
	{
		i = pieces[i];
	}
	return pieces[i] < 0;
}

// Each chunk's lines, walls and touches
static void SetTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fViscousPass* pass = context;
	b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		B2F_PICK( f, b2fViscousLines )
		( f, chunk, (const b2Vec2*)pass->v.u, f->viscousJ + f->viscousAt[c], f->viscousLines + f->viscousAt[c],
		  f->viscousCounts, f->pairDensity + chunk->at );
		FindPieces( f, c );
		int walls = f->viscousWallAt[c], touches = f->viscousTouchAt[c];
		for ( int i = chunk->first;
			  i < chunk->last && ( walls < f->viscousWallAt[c + 1] || touches < f->viscousTouchAt[c + 1] ); ++i )
		{
			bool beside = BesideAsleep( f, i );
			if ( ( f->contactCount[i] == 0 && beside == false ) || Viscosity( f, i ) <= 0.0f )
			{
				continue;
			}
			float weight = WallFactor( f, i );
			struct b2fViscousWall wall = { .particle = i };
			bool any = beside;
			if ( beside )
			{
				AsleepDrag( f, i, &wall );
			}
			for ( int k = 0; k < f->contactCount[i]; ++k )
			{
				const b2fContact* contact = f->contacts + B2F_CONTACTS_PER_PARTICLE * i + k;
				const b2fBody* body = f->bodies.data + contact->bodyIndex;
				float along = weight * wallAlong[WallAt( contact )], across = weight * wallAcross[WallAt( contact )];
				b2Vec2 n = { contact->normalX, contact->normalY };
				b2Vec2 arm = { (float)( f->pos[i].x - body->center.x ), (float)( f->pos[i].y - body->center.y ) };
				if ( Moves( body ) )
				{
					f->viscousTouches[touches++] = (struct b2fViscousTouch){ .particle = i,
																			 .body = contact->bodyIndex,
																			 .along = along,
																			 .across = across,
																			 .normal = n,
																			 .arm = arm };
					continue;
				}
				any = true;
				float xx = along + ( across - along ) * n.x * n.x, xy = ( across - along ) * n.x * n.y;
				float yy = along + ( across - along ) * n.y * n.y;
				b2Vec2 v = b2Add( body->motion.linearVelocity, b2CrossSV( body->motion.angularVelocity, arm ) );
				wall.xx += xx, wall.xy += xy, wall.yy += yy;
				wall.push.x += xx * v.x + xy * v.y, wall.push.y += xy * v.x + yy * v.y;
			}
			if ( any )
			{
				f->viscousWalls[walls++] = wall;
			}
		}
	}
}

// The pairs' drag at the speeds u
static void PairsTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fViscousPass* pass = context;
	const b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		int at = f->viscousAt[c];
		B2F_PICK( f, b2fViscousPairs )
		( chunk, f->viscousJ + at, f->viscousLines + at, f->viscousCounts, (const b2Vec2*)pass->v.u,
		  DragSums( f ) + chunk->at );
	}
}

// A vector turned by a small angle
static inline b2Vec2 Turned( b2Vec2 v, float angle )
{
	return b2RotateVector( b2NormalizeRot( (b2Rot){ 1.0f, angle } ), v );
}

// The rest of the drag on this chunk's particles, from the walls and bodies near them, and the matrix's product. At the
// start it turns the speeds into the first error instead: what the drag does to them, over their mass.
static void OwnTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fViscousPass* pass = context;
	b2fFluid* f = pass->f;
	b2Vec2* u = (b2Vec2*)pass->v.u;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		b2Vec2 *own = DragSums( f ) + chunk->at, *drag = own - chunk->first;
		b2fAddEarlierSums( f, c, &own->x, &DragSums( f )->x, 2 );
		for ( int k = f->viscousWallAt[c]; k < f->viscousWallAt[c + 1]; ++k )
		{
			const struct b2fViscousWall* w = f->viscousWalls + k;
			b2Vec2 v = u[w->particle], push = pass->start ? w->push : b2Vec2_zero;
			drag[w->particle].x += w->xx * v.x + w->xy * v.y - push.x;
			drag[w->particle].y += w->xy * v.x + w->yy * v.y - push.y;
		}
		for ( int k = f->viscousTouchAt[c]; k < f->viscousTouchAt[c + 1]; ++k )
		{
			struct b2fViscousTouch* t = f->viscousTouches + k;
			const double* b = f->viscousBodies[t->body].u;
			b2Vec2 v = u[t->particle];
			b2Vec2 slip = { v.x - (float)( b[0] - b[2] * t->arm.y ), v.y - (float)( b[1] + b[2] * t->arm.x ) };
			float across = b2Dot( slip, t->normal );
			t->force =
				b2MulAdd( b2MulSV( t->along, b2MulSub( slip, across, t->normal ) ), t->across * across, t->normal );
			drag[t->particle] = b2Add( drag[t->particle], t->force );
		}
		if ( pass->start == false )
		{
			pass->dots[c] = B2F_PICK( f, b2fViscousOwn )( &pass->v, 2 * chunk->first, 2 * chunk->last, &own->x );
			continue;
		}
		// The last change is the first direction, turned as far as the liquid there turns in a substep. The pairs'
		// pulls turn with them: left as they were, they twisted a drop turning as a whole until it stopped.
		b2fPairDensity* turns = f->pairDensity + chunk->at;
		b2fAddEarlierSums( f, c, &turns->rho, &f->pairDensity->rho, 2 );
		double dot = 0.0, along = 0.0;
		b2Vec2 *first = (b2Vec2*)pass->v.p, *product = (b2Vec2*)pass->v.s;
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			u[i] = b2MulSV( -pass->v.inverse[2 * i], drag[i] );
			b2fPairDensity turn = turns[i - chunk->first];
			first[i] = product[i] = b2Vec2_zero;
			if ( Held( f, i ) )
			{
				first[i] = Turned( f->viscousChange[i], turn.nearRho > 0.0f ? f->h * turn.rho / turn.nearRho : 0.0f );
			}
			dot += (double)( pass->v.mass[2 * i] * b2LengthSquared( u[i] ) );
			along += (double)( pass->v.mass[2 * i] * b2Dot( u[i], first[i] ) );
		}
		pass->dots[c] = dot, pass->along[c] = along;
	}
}

static void StepTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fViscousPass* pass = context;
	const b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		pass->dots[c] = B2F_PICK( f, b2fViscousStep )( &pass->v, 2 * f->pairChunks[c].first, 2 * f->pairChunks[c].last,
													   pass->alpha, pass->beta );
	}
}

// The step along the first direction, p, which out is the matrix times
static void FirstTask( int start, int end, int worker, void* context )
{
	(void)worker;
	b2fViscousPass* pass = context;
	const b2fViscousFloats* v = &pass->v;
	for ( int c = start; c < end; ++c )
	{
		double dot = 0.0;
		for ( int k = 2 * pass->f->pairChunks[c].first; k < 2 * pass->f->pairChunks[c].last; ++k )
		{
			v->x[k] += pass->alpha * v->p[k];
			v->u[k] -= pass->alpha * v->out[k];
			dot += (double)( v->mass[k] * v->u[k] * v->u[k] );
		}
		pass->dots[c] = dot;
	}
}

// The bodies' part of the product, in the particles' order, or at the start their first error. Returns their share of
// the dot.
static double OwnBodies( b2fFluid* f, bool start )
{
	int touches = f->viscousTouchAt[f->pairChunkCount];
	double dot = 0.0;
	if ( touches == 0 )
	{
		return dot;
	}
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		struct b2fViscousBody* body = f->viscousBodies + b;
		body->out[0] = body->out[1] = body->out[2] = 0.0;
	}
	for ( int k = 0; k < touches; ++k )
	{
		const struct b2fViscousTouch* t = f->viscousTouches + k;
		double* out = f->viscousBodies[t->body].out;
		out[0] -= t->force.x, out[1] -= t->force.y, out[2] -= t->arm.x * t->force.y - t->arm.y * t->force.x;
	}
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		struct b2fViscousBody* body = f->viscousBodies + b;
		for ( int k = 0; k < 3 && body->on; ++k )
		{
			double drag = body->inverse[k] * body->out[k];
			if ( start )
			{
				body->u[k] = -drag;
				dot += body->mass[k] * drag * drag;
				continue;
			}
			body->out[k] = body->u[k] + drag;
			dot += body->mass[k] * body->u[k] * body->out[k];
		}
	}
	return dot;
}

static double StepBodies( b2fFluid* f, double alpha, double beta )
{
	double dot = 0.0;
	for ( int b = 0; b < f->bodies.count && f->viscousTouchAt[f->pairChunkCount] > 0; ++b )
	{
		struct b2fViscousBody* body = f->viscousBodies + b;
		for ( int k = 0; k < 3 && body->on; ++k )
		{
			body->p[k] = body->u[k] + beta * body->p[k], body->s[k] = body->out[k] + beta * body->s[k];
			body->x[k] += alpha * body->p[k], body->u[k] -= alpha * body->s[k];
			dot += body->mass[k] * body->u[k] * body->u[k];
		}
	}
	return dot;
}

// The bodies' change of motion goes to Box2D with the rest of the liquid's push, and counts for the passes after this
// one
static void PushBodies( b2fFluid* f )
{
	for ( int b = 0; b < f->bodies.count && f->viscousTouchAt[f->pairChunkCount] > 0; ++b )
	{
		const struct b2fViscousBody* v = f->viscousBodies + b;
		b2fBody* body = f->bodies.data + b;
		if ( v->on == false )
		{
			continue;
		}
		b2Vec2 change = { (float)( v->x[0] - body->motion.linearVelocity.x ),
						  (float)( v->x[1] - body->motion.linearVelocity.y ) };
		float turn = (float)( v->x[2] - body->motion.angularVelocity );
		b2Vec2 impulse = b2MulSV( (float)v->mass[0], change );
		body->viscousChange = change, body->viscousTurn = turn;
		body->pendingImpulse = b2Add( body->pendingImpulse, impulse );
		body->pendingAngular += (float)v->mass[2] * turn;
		body->stepImpulse = b2Add( body->stepImpulse, impulse );
		body->stepAngular += (float)v->mass[2] * turn;
		body->motion.linearVelocity = b2Add( body->motion.linearVelocity, change );
		body->motion.angularVelocity += turn;
		body->lastVelocity = b2Add( body->lastVelocity, change );
		body->lastAngularVelocity += turn;
	}
}

// Moves the particles by their change of speed, and keeps their moves, in the last direction's place, for the pairs
static void MoveTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fViscousPass* pass = context;
	b2fFluid* f = pass->f;
	const b2Vec2* speeds = (const b2Vec2*)pass->v.x;
	b2Vec2* moves = (b2Vec2*)pass->v.p;
	for ( int c = start; c < end; ++c )
	{
		for ( int i = f->pairChunks[c].first; i < f->pairChunks[c].last; ++i )
		{
			f->viscousChange[i] = (b2Vec2){ speeds[i].x - f->vx[i], speeds[i].y - f->vy[i] };
			moves[i] = b2MulSV( f->h, f->viscousChange[i] );
			f->pos[i] = b2OffsetPos( f->pos[i], moves[i] );
			f->vx[i] = speeds[i].x, f->vy[i] = speeds[i].y;
		}
	}
}

static void DensityTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fViscousPass* pass = context;
	const b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		B2F_PICK( f, b2fViscousDensity )( f, chunk, (const b2Vec2*)pass->v.p, f->pairDensity + chunk->at );
	}
}

// Counts to where each chunk starts
static void Running( int* at, int chunks, int pad )
{
	at[0] = 0;
	for ( int c = 0; c < chunks; ++c )
	{
		at[c + 1] += at[c] + pad;
	}
}

// Room for count things of this size, with a quarter to spare. What it held is lost.
static void* Room( void* old, int* room, int count, size_t size )
{
	if ( count <= *room )
	{
		return old;
	}
	b2Free( old, (size_t)*room * size );
	*room = count + count / 4;
	return b2Alloc( (size_t)*room * size );
}

static void SetBodies( b2fFluid* f )
{
	f->viscousBodies = Room( f->viscousBodies, &f->viscousBodyRoom, f->bodies.count, sizeof( struct b2fViscousBody ) );
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		const b2fMotion* m = &f->bodies.data[b].motion;
		f->viscousBodies[b] = (struct b2fViscousBody){ 0 };
		if ( Moves( f->bodies.data + b ) )
		{
			double speed[3] = { m->linearVelocity.x, m->linearVelocity.y, m->angularVelocity };
			double inverse[3] = { m->invMass, m->invMass, m->invInertia };
			struct b2fViscousBody* body = f->viscousBodies + b;
			body->on = true;
			for ( int k = 0; k < 3; ++k )
			{
				// One that does not turn keeps its spin
				body->x[k] = body->u[k] = speed[k];
				body->inverse[k] = inverse[k], body->mass[k] = inverse[k] > 0.0 ? 1.0 / inverse[k] : 0.0;
			}
		}
	}
}

// Chunk sums added in the chunks' order, so the same at any worker count
static double Sum( const b2fViscousPass* pass )
{
	double sum = 0.0;
	for ( int c = 0; c < pass->f->pairChunkCount; ++c )
	{
		sum += pass->dots[c];
	}
	return sum;
}

void b2fKeepViscousBodies( b2fFluid* f )
{
	f->viscousKeptCount = 0;
	if ( f->thick == false )
	{
		return;
	}
	f->viscousKept = Room( f->viscousKept, &f->viscousKeptRoom, f->bodies.count, sizeof( struct b2fViscousKept ) );
	for ( int b = 0; b < f->bodies.count; ++b )
	{
		const b2fBody* body = f->bodies.data + b;
		if ( body->viscousChange.x != 0.0f || body->viscousChange.y != 0.0f || body->viscousTurn != 0.0f )
		{
			f->viscousKept[f->viscousKeptCount++] =
				(struct b2fViscousKept){ body->id, body->viscousChange, body->viscousTurn };
		}
	}
}

void b2fReturnViscousBodies( b2fFluid* f )
{
	for ( int k = 0; k < f->viscousKeptCount; ++k )
	{
		const struct b2fViscousKept* kept = f->viscousKept + k;
		int index = kept->id.index1 - 1, b = index < f->bodyOfIndex.count ? f->bodyOfIndex.data[index] : -1;
		if ( 0 <= b && b < f->bodies.count && B2_ID_EQUALS( f->bodies.data[b].id, kept->id ) )
		{
			f->bodies.data[b].viscousChange = kept->change, f->bodies.data[b].viscousTurn = kept->turn;
		}
	}
	f->viscousKeptCount = 0;
}

// The step along the last substep's change of speed, as much of it as leaves the least error, after Fischer 1998's
// projection onto earlier solutions, with one of them. Only for liquid that a wall holds, which it stops much the same
// way every substep. A drop no longer attached to it kept being pushed the way it had last been: the pairs cannot move
// a drop as a whole, so that push was all error, but too little of the whole for the rounds to go on for it. Returns
// the error left.
static double StepAlongLast( b2fFluid* f, b2SubStepContext* context, b2fViscousPass* pass, double error )
{
	int chunks = f->pairChunkCount;
	bool bodies = f->viscousTouchAt[chunks] > 0;
	double along = 0.0;
	for ( int k = 0; k < f->viscousTouchAt[chunks]; ++k )
	{
		const struct b2fViscousTouch* t = f->viscousTouches + k;
		f->viscousBodies[t->body].held |= Held( f, t->particle );
	}
	for ( int c = 0; c < chunks; ++c )
	{
		along += pass->along[c];
	}
	for ( int b = 0; b < f->bodies.count && bodies; ++b )
	{
		struct b2fViscousBody* body = f->viscousBodies + b;
		const b2fBody* source = f->bodies.data + b;
		b2Vec2 change = Turned( source->viscousChange, f->h * source->motion.angularVelocity );
		double last[3] = { change.x, change.y, source->viscousTurn };
		for ( int k = 0; k < 3 && body->on; ++k )
		{
			body->left[k] = body->u[k];
			body->u[k] = body->p[k] = body->held ? last[k] : 0.0;
			along += body->mass[k] * body->left[k] * body->p[k];
		}
	}

	// The matrix times p, in u's place
	float* u = pass->v.u;
	pass->v.u = pass->v.p;
	b2SubStep_ParallelFor( context, PairsTask, chunks, 1, pass );
	b2SubStep_ParallelFor( context, OwnTask, chunks, 1, pass );
	pass->v.u = u;
	double product = Sum( pass ) + OwnBodies( f, false ), alpha = product > 0.0 ? along / product : 0.0;
	double left = 0.0;
	for ( int b = 0; b < f->bodies.count && bodies; ++b )
	{
		struct b2fViscousBody* body = f->viscousBodies + b;
		for ( int k = 0; k < 3 && body->on; ++k )
		{
			body->x[k] += alpha * body->p[k];
			body->u[k] = body->left[k] - alpha * body->out[k];
			left += body->mass[k] * body->u[k] * body->u[k];
		}
	}
	if ( product <= 0.0 )
	{
		return error;
	}
	pass->alpha = (float)alpha;
	b2SubStep_ParallelFor( context, FirstTask, chunks, 1, pass );
	return left + Sum( pass );
}

void b2fRelaxViscosity( b2fFluid* f, b2SubStepContext* context )
{
	int chunks = f->pairChunkCount;
	if ( f->activeCount > f->viscousRoom )
	{
		f->viscousFloats = Room( f->viscousFloats, &f->viscousRoom, f->activeCount, 14 * sizeof( float ) );
	}
	b2fViscousPass pass = { .f = f };
	float** arrays[7] = { &pass.v.x, &pass.v.u, &pass.v.out, &pass.v.p, &pass.v.s, &pass.v.mass, &pass.v.inverse };
	for ( int k = 0; k < 7; ++k )
	{
		*arrays[k] = f->viscousFloats + 2 * k * f->viscousRoom;
	}

	b2SubStep_ParallelFor( context, CountTask, chunks, 1, &pass );
	Running( f->viscousAt, chunks, B2F_PAIR_PAD );
	Running( f->viscousWallAt, chunks, 0 );
	Running( f->viscousTouchAt, chunks, 0 );
	f->viscousLines = Room( f->viscousLines, &f->viscousLineRoom, f->viscousAt[chunks], sizeof( b2Vec2 ) );
	f->viscousJ = Room( f->viscousJ, &f->viscousJRoom, f->viscousAt[chunks], sizeof( int ) );
	f->viscousCounts = Room( f->viscousCounts, &f->viscousCountRoom, f->activeCount, sizeof( int ) );
	f->viscousPieces = Room( f->viscousPieces, &f->viscousPieceRoom, f->activeCount, sizeof( int ) );
	f->viscousWalls =
		Room( f->viscousWalls, &f->viscousWallRoom, f->viscousWallAt[chunks], sizeof( struct b2fViscousWall ) );
	f->viscousTouches =
		Room( f->viscousTouches, &f->viscousTouchRoom, f->viscousTouchAt[chunks], sizeof( struct b2fViscousTouch ) );
	if ( f->viscousTouchAt[chunks] > 0 )
	{
		SetBodies( f );
	}
	b2SubStep_ParallelFor( context, SetTask, chunks, 1, &pass );
	HoldPieces( f );

	// From the speeds as they are, then along the last substep's change. All of that change as a head start, as the
	// paper has it, is stale once the particles have moved, and turned a weightless drop the wrong way.
	pass.start = true;
	b2SubStep_ParallelFor( context, PairsTask, chunks, 1, &pass );
	b2SubStep_ParallelFor( context, OwnTask, chunks, 1, &pass );
	pass.start = false;
	double error = Sum( &pass ) + OwnBodies( f, true ), enough = B2F_VISCOUS_LEFT * B2F_VISCOUS_LEFT * error,
		   alpha = 0.0, beta = 0.0;
	if ( error > 1e-14 )
	{
		error = StepAlongLast( f, context, &pass, error );
	}
	for ( int k = 0; k < B2F_VISCOUS_ROUNDS && error > 1e-14 && error > enough; ++k )
	{
		b2SubStep_ParallelFor( context, PairsTask, chunks, 1, &pass );
		b2SubStep_ParallelFor( context, OwnTask, chunks, 1, &pass );
		double product = Sum( &pass ) + OwnBodies( f, false );
		alpha = error / ( k == 0 ? product : product - beta * error / alpha );
		pass.alpha = (float)alpha, pass.beta = (float)beta;
		b2SubStep_ParallelFor( context, StepTask, chunks, 1, &pass );
		double next = Sum( &pass ) + StepBodies( f, alpha, beta );
		beta = next / error, error = next;
	}
	PushBodies( f );
	b2SubStep_ParallelFor( context, MoveTask, chunks, 1, &pass );
	b2SubStep_ParallelFor( context, DensityTask, chunks, 1, &pass );
}

void b2fDestroyViscosity( b2fFluid* f )
{
	b2Free( f->viscousFloats, 14 * (size_t)f->viscousRoom * sizeof( float ) );
	b2Free( f->viscousLines, (size_t)f->viscousLineRoom * sizeof( b2Vec2 ) );
	b2Free( f->viscousJ, (size_t)f->viscousJRoom * sizeof( int ) );
	b2Free( f->viscousCounts, (size_t)f->viscousCountRoom * sizeof( int ) );
	b2Free( f->viscousPieces, (size_t)f->viscousPieceRoom * sizeof( int ) );
	b2Free( f->viscousWalls, (size_t)f->viscousWallRoom * sizeof( struct b2fViscousWall ) );
	b2Free( f->viscousBodies, (size_t)f->viscousBodyRoom * sizeof( struct b2fViscousBody ) );
	b2Free( f->viscousKept, (size_t)f->viscousKeptRoom * sizeof( struct b2fViscousKept ) );
	b2Free( f->viscousTouches, (size_t)f->viscousTouchRoom * sizeof( struct b2fViscousTouch ) );
}
