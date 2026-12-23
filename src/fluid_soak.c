// SPDX-License-Identifier: MIT
// Soaking: sand with b2LiquidDef::porosity takes in the liquid beside it, and passes it on.
//
// Each grain has a wetness, how full its room for liquid is, as the porous particles of Lenaerts et al. 2008 (Eq. 2). It
// keeps what it can hold (B2F_DAMP) and passes on only what is over that, as Rungjiratananon et al. 2008 section 4.4, so
// poured water spreads as a damp patch with an edge and stops. What it passes on goes to its neighbours by how much more
// they are over than it, and down with gravity to those with room, the two parts of Lenaerts' Eq. 7 that need no pressure.
// A particle of liquid counts as a grain that is full and nothing but room (their section 4.1). Unlike theirs it keeps its
// size while it is taken in, since shrinking particles were what made such methods blow up (Böttcher et al. 2025 section
// 4.1): it carries the share of it that has gone, and is removed once all has.
//
// The pass runs once a step, over the pairs the last substep found, each worked out once for both ends, so what one end
// gives the other gets. Grains that take in or pass on stay awake, and wake the ones asleep they would pass to.
#include "fluid_internal.h"

#include "physics_world.h"

#include <string.h>

// The most of a neighbour's surplus a pair passes on in one go. A grain has about 3 neighbours' worth of kernel round it
// and passes on two parts, so this keeps every grain between empty and full; a faster speed takes more goes a step.
#define B2F_SOAK_SHARE 0.15f

// The most a particle of liquid gives in one go, as a share of its area times a pair's share times porosity: about 4
// neighbours' worth of kernel at the most, each taking 0.6 for its surplus and 0.6 more straight down. With less than
// that left it gives in proportion, so it never gives more than it has.
#define B2F_SOAK_MOST 4.8f

// A particle of liquid with less than this share left is gone
#define B2F_SOAK_LEFT 1e-3f

// A grain passing less than this share of its room in a step counts as still. It then holds about 0.01 more than damp, which
// does not show; at a fifth of this a tenth of a wetted bed was still awake after a minute.
#define B2F_SOAK_STILL 1e-3f

typedef struct b2fSoakPass
{
	b2fFluid* f;
	float perSpeed;	 // how far, in spacings, a speed of one takes liquid in one go
	b2Vec2 down;
	int goes;	 // in the step
} b2fSoakPass;

static inline bool IsPorous( const b2fFluid* f, int i )
{
	return ( f->porousLiquids >> f->liquid[i] & 1u ) != 0;
}

static inline bool TakesPart( const b2fFluid* f, int i )
{
	return ( ( f->porousLiquids | f->soakingLiquids ) >> f->liquid[i] & 1u ) != 0;
}

// The area of liquid particle i can hold: all of it, for a particle of liquid
static inline float Room( const b2fFluid* f, int i )
{
	float area = f->size[i] * f->size[i];
	return IsPorous( f, i ) ? f->liquids[f->liquid[i]].def.porosity * area : area;
}

// The area of liquid that goes from i to j, at offset x, y and distance l, in one go
static float Passed( const b2fSoakPass* pass, int i, int j, float x, float y, float l )
{
	const b2fFluid* f = pass->f;
	bool pi = IsPorous( f, i ), pj = IsPorous( f, j );
	if ( pi == false && pj == false )
	{
		return 0.0f;
	}
	float h = b2fLatticeSize( f->size[i] + f->size[j] ), q = 1.0f - l / h;
	if ( q <= 0.0f || l <= 1e-6f )
	{
		return 0.0f;
	}
	float wi = pi ? f->wetness[i] : 1.0f, wj = pj ? f->wetness[j] : 1.0f;
	float overI = b2MaxFloat( wi - B2F_DAMP, 0.0f ), overJ = b2MaxFloat( wj - B2F_DAMP, 0.0f );
	int li = f->liquid[i], lj = f->liquid[j];
	float speed = pi && pj ? b2MinFloat( f->passSpeed[li], f->passSpeed[lj] ) : ( pi ? f->soakSpeed[li][lj] : f->soakSpeed[lj][li] );
	if ( speed == 0.0f )
	{
		return 0.0f;
	}
	float share = speed * pass->perSpeed * f->def.particleSpacing / ( 0.5f * ( f->size[i] + f->size[j] ) );
	float limit = 1.0f;
	if ( pi == false || pj == false )
	{
		int grain = pi ? i : j, liquid = pi ? j : i;
		float most = B2F_SOAK_MOST * share * f->liquids[f->liquid[grain]].def.porosity, left = 1.0f - f->wetness[liquid];
		limit = left < most ? left / most : 1.0f;
	}
	// By height, as the surplus goes by distance, so every pair of a puddle comes to rest at the same balance
	float fall = ( x * pass->down.x + y * pass->down.y ) / ( 0.5f * ( f->size[i] + f->size[j] ) );
	float sink = fall > 0.0f ? fall * overI * ( 1.0f - wj ) : fall * overJ * ( 1.0f - wi );
	return limit * share * q * ( overI - overJ + sink ) * b2MinFloat( Room( f, i ), Room( f, j ) );
}

// The mass over area of the liquid particle i passes on
static inline float PassedDensity( const b2fFluid* f, int i )
{
	const b2LiquidDef* def = &f->liquids[f->liquid[i]].def;
	return IsPorous( f, i ) ? f->soaked[i] / ( def->porosity * f->wetness[i] ) : def->density;
}

// The pairs' part. A chunk's sums are the move pass's, done with by now: x is what a particle gets, y what it passes either
// way, and viscX the mass it gets.
static void SoakPairsTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fSoakPass* pass = context;
	const b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		b2fPairMove* sums = f->pairMove + chunk->at;
		memset( sums, 0, (size_t)( chunk->reach - chunk->first ) * sizeof( b2fPairMove ) );
		int at = 0;
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			int n = f->pairCounts[i];
			for ( int p = at; TakesPart( f, i ) && p < at + n; ++p )
			{
				int j = chunk->j[p];
				if ( TakesPart( f, chunk->first + j ) )
				{
					float area = Passed( pass, i, chunk->first + j, chunk->x[p], chunk->y[p], chunk->l[p] );
					if ( area == 0.0f )
					{
						continue;
					}
					float mass = area * PassedDensity( f, area > 0.0f ? i : chunk->first + j );
					b2fPairMove *a = sums + ( i - chunk->first ), *b = sums + j;
					a->x -= area, a->y += b2AbsFloat( area ), a->viscX -= mass;
					b->x += area, b->y += b2AbsFloat( area ), b->viscX += mass;
				}
			}
			at += n;
		}
	}
}

static void SoakTask( int start, int end, int worker, void* context )
{
	(void)worker;
	const b2fSoakPass* pass = context;
	b2fFluid* f = pass->f;
	for ( int c = start; c < end; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		b2fPairMove* own = f->pairMove + chunk->at;
		b2fAddEarlierSums( f, c, &own->x, &f->pairMove->x, 4 );
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			b2fPairMove sum = own[i - chunk->first];
			if ( sum.y == 0.0f )
			{
				continue;
			}
			float room = Room( f, i ), change = sum.x / room;
			if ( IsPorous( f, i ) )
			{
				f->wetness[i] = b2ClampFloat( f->wetness[i] + change, 0.0f, 1.0f );
				f->soaked[i] = b2MaxFloat( f->soaked[i] + sum.viscX / ( f->size[i] * f->size[i] ), 0.0f );
			}
			else
			{
				float gone = f->wetness[i] - change;
				f->wetness[i] = gone > 1.0f - B2F_SOAK_LEFT ? 1.0f : gone;
			}
			if ( sum.y > B2F_SOAK_STILL * room )
			{
				if ( f->asleep[i] != 0 )
				{
					b2fWakeParticle( f, i );
				}
				f->sleepTime[i] = 0.0f;
			}
		}
	}
}

// Wakes the asleep particles an awake one would pass liquid to, or take it from. They take part from the next substep on.
static void WakeSoaking( const b2fSoakPass* pass )
{
	b2fFluid* f = pass->f;
	const b2fGrid* grid = &f->sleepGrid;
	const int* start = grid->start.data;
	for ( int i = 0; i < f->activeCount; ++i )
	{
		if ( f->asleep[i] != 0 || f->sleepWindow[i] < 0 || TakesPart( f, i ) == false )
		{
			continue;
		}
		int cell = f->sleepCell[i], r = f->sleepWindow[i];
		for ( int row = -r; row <= r; ++row )
		{
			for ( int j = start[cell + row * grid->width - r], end = start[cell + row * grid->width + r + 1]; j < end; ++j )
			{
				if ( f->asleep[j] == 0 || TakesPart( f, j ) == false || ( f->liquidSees[f->liquid[i]] >> f->liquid[j] & 1u ) == 0 )
				{
					continue;
				}
				float x = (float)( f->pos[j].x - f->pos[i].x ), y = (float)( f->pos[j].y - f->pos[i].y ), d2 = x * x + y * y;
				float h = b2fLatticeSize( f->size[i] + f->size[j] );
				if ( d2 < h * h && (float)pass->goes * b2AbsFloat( Passed( pass, i, j, x, y, sqrtf( d2 ) ) ) > B2F_SOAK_STILL * b2MinFloat( Room( f, i ), Room( f, j ) ) )
				{
					b2fWakeParticle( f, j );
				}
			}
		}
	}
}

void b2fSoak( b2fFluid* f, b2SubStepContext* context )
{
	if ( f->soakingLiquids == 0 || f->activeCount == 0 || f->stepTime <= 0.0f )
	{
		return;
	}

	// How far liquid sinks in the step, in spacings, and how many goes that takes
	float fastest = 0.0f, perSpeed = f->stepTime / f->def.particleSpacing;
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		fastest = b2MaxFloat( fastest, f->passSpeed[l] * perSpeed );
	}
	int goes = b2MaxInt( (int)ceilf( fastest / B2F_SOAK_SHARE ), 1 );
	b2fSoakPass pass = { f, perSpeed / (float)goes, b2Normalize( f->worldGravity ), goes };

	for ( int k = 0; k < pass.goes; ++k )
	{
		b2SubStep_ParallelFor( context, SoakPairsTask, f->pairChunkCount, 1, &pass );
		b2SubStep_ParallelFor( context, SoakTask, f->pairChunkCount, 1, &pass );
	}
	if ( f->settledCount > 0 )
	{
		WakeSoaking( &pass );
	}
	b2fCountAsleep( f );
}

void b2fSetWetness( b2fFluid* f, int i, float wetness )
{
	int liquid = f->liquid[i];
	f->wetness[i] = wetness;
	f->soaked[i] = 0.0f;
	for ( int l = 0; l < f->liquidCount && ( f->porousLiquids >> liquid & 1u ) != 0; ++l )
	{
		if ( ( f->soakingLiquids >> l & 1u ) != 0 && f->soakSpeed[liquid][l] > 0.0f )
		{
			f->soaked[i] = wetness * f->liquids[liquid].def.porosity * f->liquids[l].def.density;
			return;
		}
	}
}

double b2fAreaLeft( const b2fFluid* f, int i )
{
	double area = b2fRestArea( f->size[i] );
	return ( f->soakingLiquids >> f->liquid[i] & 1u ) != 0 ? area * ( 1.0 - f->wetness[i] ) : area;
}

void b2fRemoveSoaked( b2fFluid* f )
{
	if ( f->soakingLiquids == 0 )
	{
		return;
	}
	b2fClearMarks( f );
	bool some = false;
	for ( int i = 0; i < f->count; ++i )
	{
		if ( f->wetness[i] >= 1.0f && ( f->soakingLiquids >> f->liquid[i] & 1u ) != 0 )
		{
			b2SetBit( &f->marked, (uint32_t)i );
			some = true;
		}
	}
	if ( some )
	{
		b2fRemoveMarked( f );
	}
}
