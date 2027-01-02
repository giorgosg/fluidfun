// SPDX-License-Identifier: MIT

#include "test_macros.h"

#include "fluid_internal.h"
#include "physics_world.h"
#include "snapshot.h"

#include "box2d/soft_body.h"
#include "box2d/box2d.h"
#include "box2d/fluidfun.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

// The world owns its fluid: one at a time, stepped by b2World_Step, gone with the world. A liquid, emitter or fluid id
// stays invalid once what it named is gone, however often its slot was used: a slot used eight times in one fluid once
// gave the same generation as its first use in the next.
static int FluidLifetime( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );

	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 10.0f, 1.0f, ( b2Vec2 ){ 0.0f, -1.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );

	ENSURE( b2Fluid_IsValid( b2_nullFluidId ) == false );
	// A world without a fluid has no liquid to report
	ENSURE( b2Body_GetLiquidState( groundId ).inLiquid == false );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 1000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	ENSURE( b2Fluid_IsValid( fluidId ) );

	// A second fluid in the same world is turned away with the null id, as the header says
	b2FluidId refusedId = b2CreateFluid( worldId, &def );
	ENSURE( B2_IS_NULL( refusedId ) && b2Fluid_IsValid( refusedId ) == false && b2Fluid_IsValid( fluidId ) );

	// A fluid starts with no liquids, and stepping it then does nothing
	ENSURE( b2Fluid_GetLiquidCount( fluidId ) == 0 );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	ENSURE( b2Liquid_IsValid( waterId ) );
	ENSURE( b2Liquid_GetIndex( waterId ) == 0 );
	int added = b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.0f, 1.0f }, ( b2Pos ){ 1.0f, 1.5f }, b2Vec2_zero );
	ENSURE( added > 0 );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == added );

	// Stepping the world moves the liquid, with no call on the fluid
	float startY = (float)b2Fluid_GetParticles( fluidId ).positions[0].y;
	for ( int i = 0; i < 10; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	// Sizes change, so the count is read again: the box coarsens before it moves
	const b2Pos* positions = b2Fluid_GetParticles( fluidId ).positions;
	float lowest = (float)positions[0].y;
	for ( int i = 1; i < b2Fluid_GetParticleCount( fluidId ); ++i )
	{
		lowest = positions[i].y < lowest ? (float)positions[i].y : lowest;
	}
	ENSURE( lowest < startY );
	ENSURE( lowest > 0.0f );

	// A second liquid, then the first destroyed: its particles go, the other's stay, and its slot is used again
	b2LiquidDef oil = b2MakeOilDef();
	b2LiquidId oilId = b2CreateLiquid( fluidId, &oil );
	ENSURE( b2Liquid_GetIndex( oilId ) == 1 );
	int oilAdded = b2Liquid_SpawnBox( oilId, ( b2Pos ){ -1.0f, 3.0f }, ( b2Pos ){ 1.0f, 3.5f }, b2Vec2_zero );
	ENSURE( oilAdded > 0 );
	ENSURE( b2Fluid_GetLiquidCount( fluidId ) == 2 );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	// Sizes adapt as the liquid steps, so the oil is counted now, not taken from what was added
	int oilCount = 0;
	const unsigned char* liquids = b2Fluid_GetParticles( fluidId ).liquids;
	for ( int i = 0; i < b2Fluid_GetParticleCount( fluidId ); ++i )
	{
		oilCount += liquids[i] == 1 ? 1 : 0;
	}
	ENSURE( oilCount > 0 && oilCount < b2Fluid_GetParticleCount( fluidId ) );

	b2DestroyLiquid( waterId );
	ENSURE( b2Liquid_IsValid( waterId ) == false );
	ENSURE( b2Liquid_IsValid( oilId ) );
	ENSURE( b2Fluid_GetLiquidCount( fluidId ) == 1 );
	b2LiquidId listed[2] = { 0 };
	ENSURE( b2Fluid_GetLiquids( fluidId, listed, 2 ) == 1 );
	ENSURE( B2_ID_EQUALS( listed[0], oilId ) && B2_IS_NULL( listed[1] ) );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == oilCount );
	liquids = b2Fluid_GetParticles( fluidId ).liquids;
	for ( int i = 0; i < oilCount; ++i )
	{
		ENSURE( liquids[i] == 1 );
	}
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	b2LiquidDef honey = b2MakeHoneyDef();
	b2LiquidId honeyId = b2CreateLiquid( fluidId, &honey );
	ENSURE( b2Liquid_GetIndex( honeyId ) == 0 );
	ENSURE( b2Liquid_IsValid( waterId ) == false );
	ENSURE( b2Liquid_GetDef( honeyId ).density == honey.density );
	// Listed in slot order, not in the order made, and no more than asked for
	listed[0] = b2_nullLiquidId;
	ENSURE( b2Fluid_GetLiquids( fluidId, NULL, 0 ) == 0 );
	ENSURE( b2Fluid_GetLiquids( fluidId, listed, 1 ) == 1 );
	ENSURE( B2_ID_EQUALS( listed[0], honeyId ) && B2_IS_NULL( listed[1] ) );
	ENSURE( b2Fluid_GetLiquids( fluidId, listed, 2 ) == 2 );
	ENSURE( B2_ID_EQUALS( listed[0], honeyId ) && B2_ID_EQUALS( listed[1], oilId ) );
	b2Liquid_SetCohesionBetween( honeyId, oilId, 0.05f );
	b2Liquid_SpawnBox( honeyId, ( b2Pos ){ -1.0f, 5.0f }, ( b2Pos ){ 1.0f, 5.5f }, b2Vec2_zero );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	// With the oil gone only the honey is left, in the first slot
	b2DestroyLiquid( oilId );
	ENSURE( b2Fluid_GetLiquidCount( fluidId ) == 1 );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	// The second slot used eight times, and an emitter slot as often
	b2LiquidId staleLiquids[8];
	for ( int i = 0; i < 8; ++i )
	{
		staleLiquids[i] = b2CreateLiquid( fluidId, &water );
		ENSURE( b2Liquid_GetIndex( staleLiquids[i] ) == 1 );
		if ( i < 7 )
		{
			b2DestroyLiquid( staleLiquids[i] );
		}
	}
	b2EmitterDef mouth = b2DefaultEmitterDef();
	b2EmitterId staleEmitters[8];
	for ( int i = 0; i < 8; ++i )
	{
		staleEmitters[i] = b2CreateEmitter( staleLiquids[7], &mouth );
		ENSURE( staleEmitters[i].index1 == 1 );
		if ( i < 7 )
		{
			b2DestroyEmitter( staleEmitters[i] );
		}
	}
	ENSURE( b2Liquid_IsValid( staleLiquids[7] ) && b2Emitter_IsValid( staleEmitters[7] ) );

	// Destroying the fluid ends its id and its liquids', and the world can then have another, whose new liquids and
	// emitters do not bring the old ids back
	b2DestroyFluid( fluidId );
	ENSURE( b2Fluid_IsValid( fluidId ) == false );
	ENSURE( b2Liquid_IsValid( honeyId ) == false );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	b2FluidId secondId = b2CreateFluid( worldId, &def );
	ENSURE( b2Fluid_IsValid( secondId ) );
	ENSURE( b2Fluid_IsValid( fluidId ) == false );
	ENSURE( b2Fluid_GetParticleCount( secondId ) == 0 );
	b2CreateLiquid( secondId, &water );
	b2LiquidId liquidId = b2CreateLiquid( secondId, &water );
	b2EmitterId emitterId = b2CreateEmitter( liquidId, &mouth );
	ENSURE( b2Liquid_IsValid( liquidId ) && b2Emitter_IsValid( emitterId ) );
	for ( int i = 0; i < 8; ++i )
	{
		ENSURE( b2Liquid_IsValid( staleLiquids[i] ) == false );
		ENSURE( b2Emitter_IsValid( staleEmitters[i] ) == false );
	}

	// A slot used 32 times, then the world destroyed, which frees the fluid it still has
	b2LiquidId stale = b2_nullLiquidId;
	for ( int i = 0; i < 32; ++i )
	{
		stale = b2CreateLiquid( secondId, &water );
		if ( i < 31 )
		{
			b2DestroyLiquid( stale );
		}
	}
	b2DestroyWorld( worldId );
	ENSURE( b2Fluid_IsValid( secondId ) == false );

	// A new world in the same slot does not bring the old ids back
	b2WorldId sameSlotId = b2CreateWorld( &worldDef );
	ENSURE( sameSlotId.index1 == worldId.index1 );
	ENSURE( b2Fluid_IsValid( secondId ) == false );
	b2FluidId thirdId = b2CreateFluid( sameSlotId, &def );
	liquidId = b2CreateLiquid( thirdId, &water );
	ENSURE( b2Fluid_IsValid( thirdId ) && b2Liquid_IsValid( liquidId ) );
	ENSURE( b2Fluid_IsValid( secondId ) == false );
	ENSURE( b2Liquid_IsValid( stale ) == false );
	b2DestroyWorld( sameSlotId );

	return 0;
}

static int CompareInts( const void* a, const void* b )
{
	int x = *(const int*)a, y = *(const int*)b;
	return ( x > y ) - ( x < y );
}

// Whether no two particles share an id, which sorting a copy of the ids shows
static bool IdsAreUnique( b2FluidParticles particles )
{
	int* sorted = malloc( (size_t)particles.count * sizeof( int ) );
	memcpy( sorted, particles.ids, (size_t)particles.count * sizeof( int ) );
	qsort( sorted, (size_t)particles.count, sizeof( int ), CompareInts );
	bool unique = particles.count == 0 || sorted[0] >= 0;
	for ( int i = 1; i < particles.count; ++i )
	{
		unique = unique && sorted[i] != sorted[i - 1];
	}
	free( sorted );
	return unique;
}

// b2Fluid_GetParticles: one particle keeps its id as the order changes, and sizes come in particleSpacing
static int FluidParticles( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 10.0f, 1.0f, ( b2Vec2 ){ 0.0f, -1.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 4000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );

	// Uniform sizes, so no particle splits or merges and the same particles are there throughout
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.0f, 0.05f }, ( b2Pos ){ 1.0f, 0.6f }, b2Vec2_zero );

	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	int count = particles.count;
	ENSURE( count > 0 && count == b2Fluid_GetParticleCount( fluidId ) );
	ENSURE( IdsAreUnique( particles ) );
	ENSURE( particles.restDensity > 0.0f );

	// Where each particle is and how fast it moves, by id. Ids start at zero, so they index an array as long as the
	// count.
	b2Pos* last = malloc( (size_t)count * sizeof( b2Pos ) );
	b2Vec2* lastVelocity = malloc( (size_t)count * sizeof( b2Vec2 ) );
	int* firstOrder = malloc( (size_t)count * sizeof( int ) );
	for ( int i = 0; i < count; ++i )
	{
		int id = particles.ids[i];
		ENSURE( 0 <= id && id < count );
		last[id] = particles.positions[i];
		lastVelocity[id] = ( b2Vec2 ){ particles.velocitiesX[i], particles.velocitiesY[i] };
		firstOrder[i] = id;
	}

	// Each frame every id is still there, and its particle went about where its velocities at the start and end of
	// the frame take it. Neighbours are a spacing apart, so an id passed to one would be off by that much.
	float timeStep = 1.0f / 60.0f, largestMiss = 0.0f;
	bool reordered = false;
	for ( int frame = 0; frame < 20; ++frame )
	{
		b2World_Step( worldId, timeStep, 4 );
		particles = b2Fluid_GetParticles( fluidId );
		ENSURE( particles.count == count && particles.count == b2Fluid_GetParticleCount( fluidId ) );
		ENSURE( IdsAreUnique( particles ) );
		for ( int i = 0; i < count; ++i )
		{
			int id = particles.ids[i];
			ENSURE( 0 <= id && id < count );
			b2Vec2 velocity = { particles.velocitiesX[i], particles.velocitiesY[i] };
			float dx = (float)( particles.positions[i].x - last[id].x ) - 0.5f * timeStep * ( lastVelocity[id].x + velocity.x );
			float dy = (float)( particles.positions[i].y - last[id].y ) - 0.5f * timeStep * ( lastVelocity[id].y + velocity.y );
			float miss = sqrtf( dx * dx + dy * dy );
			largestMiss = miss > largestMiss ? miss : largestMiss;
			last[id] = particles.positions[i];
			lastVelocity[id] = velocity;
			reordered = reordered || id != firstOrder[i];

			// Every particle is at the finest size, which is the fluid's spacing
			ENSURE( fabsf( particles.sizes[i] - def.particleSpacing ) <= 1e-6f * def.particleSpacing );
			ENSURE( particles.liquids[i] == b2Liquid_GetIndex( waterId ) );
		}
	}
	ENSURE( largestMiss < 0.25f * def.particleSpacing );
	// The sort changed the order, so the ids were followed through it rather than left in place
	ENSURE( reordered );
	free( last );
	free( lastVelocity );
	free( firstOrder );
	b2DestroyLiquid( waterId );
	ENSURE( b2Fluid_GetParticles( fluidId ).count == 0 );

	// With adaptive sizes particles split and merge, and new particles still get ids no other has
	b2LiquidDef adaptive = b2DefaultLiquidDef();
	b2LiquidId adaptiveId = b2CreateLiquid( fluidId, &adaptive );
	b2Liquid_SpawnBox( adaptiveId, ( b2Pos ){ -1.0f, 0.05f }, ( b2Pos ){ 1.0f, 1.0f }, b2Vec2_zero );
	int sizeChanges = 0;
	for ( int frame = 0; frame < 20; ++frame )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		sizeChanges += b2Fluid_GetProfile( fluidId ).sizeChanges;
	}
	particles = b2Fluid_GetParticles( fluidId );
	ENSURE( sizeChanges > 0 );
	ENSURE( particles.count == b2Fluid_GetParticleCount( fluidId ) );
	ENSURE( IdsAreUnique( particles ) );

	b2DestroyWorld( worldId );
	return 0;
}

// Body state, events and queries: a crate dropped into a tank of water, and a sensor under the surface
static int FluidState( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	float halfWidth = 1.5f;
	b2Polygon floor = b2MakeOffsetBox( halfWidth + 0.2f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
	b2Polygon left = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ -halfWidth - 0.1f, 1.0f }, b2Rot_identity );
	b2Polygon right = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ halfWidth + 0.1f, 1.0f }, b2Rot_identity );
	b2ShapeId floorId = b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2CreatePolygonShape( groundId, &shapeDef, &left );
	b2CreatePolygonShape( groundId, &shapeDef, &right );

	// A sensor box low in the water on the left, away from the crate
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Polygon sensorBox = b2MakeOffsetBox( 0.4f, 0.15f, ( b2Vec2 ){ -0.8f, 0.4f }, b2Rot_identity );
	b2ShapeId sensorId = b2CreatePolygonShape( groundId, &sensorDef, &sensorBox );
	float sensorArea = 0.8f * 0.3f;

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 4000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -halfWidth + 0.05f, 0.05f }, ( b2Pos ){ halfWidth - 0.05f, 0.75f }, b2Vec2_zero );

	// A crate of half the water's density, let go just above the water on the right
	b2BodyDef crateDef = b2DefaultBodyDef();
	crateDef.type = b2_dynamicBody;
	crateDef.position = ( b2Pos ){ 0.7f, 1.3f };
	b2BodyId crateId = b2CreateBody( worldId, &crateDef );
	b2ShapeDef crateShape = b2DefaultShapeDef();
	crateShape.density = 0.5f * water.density;
	b2Polygon crateBox = b2MakeBox( 0.3f, 0.3f );
	b2CreatePolygonShape( crateId, &crateShape, &crateBox );
	float weight = b2Body_GetMass( crateId ) * b2Length( b2World_GetGravity( worldId ) );

	// Not near liquid yet, and not an error to ask, nor for a static body
	b2FluidBodyState state = b2Body_GetLiquidState( crateId );
	ENSURE( state.inLiquid == false && state.force.y == 0.0f && B2_IS_NULL( state.liquidId ) );

	int crateBegins = 0, crateEnds = 0, sensorBegins = 0, sensorEnds = 0;
	float forceSum = 0.0f, submergedSum = 0.0f, levelSum = 0.0f, areaSum = 0.0f;
	int settled = 0;
	for ( int frame = 0; frame < 90; ++frame )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		ENSURE( b2Body_GetLiquidState( groundId ).inLiquid == false );

		// Falling, clear of the water
		if ( b2Body_GetPosition( crateId ).y > 1.25f )
		{
			state = b2Body_GetLiquidState( crateId );
			ENSURE( state.inLiquid == false && state.force.y == 0.0f );
		}

		b2FluidEvents events = b2Fluid_GetEvents( fluidId );
		for ( int i = 0; i < events.bodyBeginCount; ++i )
		{
			ENSURE( B2_ID_EQUALS( events.bodyBeginEvents[i].bodyId, crateId ) );
			ENSURE( B2_ID_EQUALS( events.bodyBeginEvents[i].liquidId, waterId ) );
			crateBegins += 1;
		}
		crateEnds += events.bodyEndCount;
		for ( int i = 0; i < events.sensorBeginCount; ++i )
		{
			ENSURE( B2_ID_EQUALS( events.sensorBeginEvents[i].sensorShapeId, sensorId ) );
			ENSURE( B2_ID_EQUALS( events.sensorBeginEvents[i].liquidId, waterId ) );
			sensorBegins += 1;
		}
		sensorEnds += events.sensorEndCount;

		// The last half second, once the crate floats still
		if ( frame >= 60 )
		{
			state = b2Body_GetLiquidState( crateId );
			ENSURE( state.inLiquid && B2_ID_EQUALS( state.liquidId, waterId ) );
			ENSURE( 0.0f <= state.submerged && state.submerged < 1.0f );
			forceSum += state.force.y;
			submergedSum += state.submerged;

			// The crate's level, from the surface just beside it
			b2Pos at = b2Body_GetPosition( crateId ), surface = { 0.0f, 0.0f };
			ENSURE( b2Fluid_FindSurface( fluidId, ( b2Pos ){ at.x + 0.3f + 2.0f * def.particleSpacing, at.y }, &surface ) );
			levelSum += (float)( surface.y - ( at.y - 0.3f ) ) / 0.6f;
			areaSum += b2Shape_GetLiquidArea( sensorId, waterId );
			settled += 1;
		}
	}
	ENSURE( crateBegins == 1 && crateEnds == 0 );
	ENSURE( sensorBegins == 1 && sensorEnds == 0 );

	// Afloat, the liquid holds the crate up with its weight, and the share under is its level
	float force = forceSum / (float)settled, submerged = submergedSum / (float)settled, level = levelSum / (float)settled;
	ENSURE( fabsf( force - weight ) < 0.25f * weight );
	ENSURE( fabsf( submerged - level ) < 0.15f );

	// The sensor is under the surface, full of water. Particles cross its edges as the water sloshes, so this is the
	// mean over the last second. Liquid packs about as it was spawned, 0.97 particleSpacing apart, so the particles'
	// area in the sensor is about 1 / 0.97^2 of its own; it reads 1.04 of that.
	float held = areaSum / (float)settled, packed = sensorArea / ( 0.97f * 0.97f );
	ENSURE( fabsf( held - packed ) < 0.1f * packed );
	ENSURE( b2Shape_GetLiquidArea( floorId, b2_nullLiquidId ) == 0.0f );

	// Everything is in the tank, and the surface stands as high as the water's area, and what the crate displaces,
	// spread over the tank's width
	b2FluidAmount amount = b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeBoxRegion( ( b2Pos ){ -halfWidth, -0.1f }, ( b2Pos ){ halfWidth, 2.0f } ) );
	ENSURE( amount.count == b2Fluid_GetParticleCount( fluidId ) );
	ENSURE( fabsf( amount.mass - amount.area * water.density ) < 1e-3f * amount.mass );
	float depth = ( amount.area + b2Body_GetMass( crateId ) / water.density ) / ( 2.0f * halfWidth );
	b2Pos surface = { 0.0f, 0.0f };
	ENSURE( b2Fluid_FindSurface( fluidId, ( b2Pos ){ -0.5f, 0.1f }, &surface ) );
	ENSURE( fabsf( (float)surface.y - depth ) < def.particleSpacing );
	ENSURE( surface.x == -0.5f );
	ENSURE( b2Fluid_FindSurface( fluidId, ( b2Pos ){ 3.0f, 0.1f }, &surface ) == false );

	// A ball in the water for one step, as a passing splash would be, begins and ends with it, and again when it comes back
	b2BodyDef ballDef = b2DefaultBodyDef();
	ballDef.type = b2_dynamicBody;
	ballDef.gravityScale = 0.0f;
	ballDef.position = ( b2Pos ){ -0.5f, 3.0f };
	b2BodyId ballId = b2CreateBody( worldId, &ballDef );
	b2Circle ball = { { 0.0f, 0.0f }, 0.1f };
	b2CreateCircleShape( ballId, &crateShape, &ball );
	int ballBegins = 0, ballEnds = 0;
	for ( int frame = 0; frame < 6; ++frame )
	{
		bool inWater = frame == 0 || frame >= 3;
		b2Body_SetTransform( ballId, ( b2WorldTransform ){ { -0.5f, inWater ? 0.4f : 3.0f }, b2Rot_identity } );
		b2Body_SetLinearVelocity( ballId, b2Vec2_zero );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		b2FluidEvents events = b2Fluid_GetEvents( fluidId );
		ballBegins += events.bodyBeginCount;
		ballEnds += events.bodyEndCount;
		ENSURE( b2Body_GetLiquidState( ballId ).inLiquid == inWater );
	}
	ENSURE( ballBegins == 2 && ballEnds == 1 );

	// Destroyed in the liquid, the crate ends once at the next step, and its id gives nothing after
	b2DestroyBody( crateId );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	b2FluidEvents events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.bodyEndCount == 1 && B2_ID_EQUALS( events.bodyEndEvents[0].bodyId, crateId ) );
	ENSURE( events.bodyBeginCount == 0 );
	ENSURE( b2Body_GetLiquidState( crateId ).inLiquid == false );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Fluid_GetEvents( fluidId ).bodyEndCount == 0 );

	// So does a sensor
	b2DestroyShape( sensorId, false );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorEndCount == 1 && B2_ID_EQUALS( events.sensorEndEvents[0].sensorShapeId, sensorId ) );
	ENSURE( B2_ID_EQUALS( events.sensorEndEvents[0].liquidId, waterId ) );
	ENSURE( b2Shape_GetLiquidArea( sensorId, b2_nullLiquidId ) == 0.0f );

	b2DestroyWorld( worldId );
	return 0;
}

// The particles added since first, with the velocity asked for, all passing an inside test
typedef bool InsideFcn( b2Pos p, const void* shape );

static bool CheckSpawned( b2FluidId fluidId, int first, b2Vec2 velocity, InsideFcn* inside, const void* shape )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	bool good = true;
	for ( int i = first; i < particles.count; ++i )
	{
		good = good && particles.velocitiesX[i] == velocity.x && particles.velocitiesY[i] == velocity.y;
		good = good && inside( particles.positions[i], shape );
	}
	return good;
}

// A small allowance for rounding at the edge
#define SPAWN_EDGE 1e-4f

static bool InsideCircle( b2Pos p, const void* shape )
{
	const b2Circle* c = shape;
	return b2Length( b2Sub( b2ToVec2( p ), c->center ) ) <= c->radius + SPAWN_EDGE;
}

static bool InsideCapsule( b2Pos p, const void* shape )
{
	const b2Capsule* c = shape;
	b2Vec2 d = b2Sub( c->center2, c->center1 ), q = b2Sub( b2ToVec2( p ), c->center1 );
	float t = b2ClampFloat( b2Dot( q, d ) / b2Dot( d, d ), 0.0f, 1.0f );
	return b2Length( b2Sub( q, b2MulSV( t, d ) ) ) <= c->radius + SPAWN_EDGE;
}

typedef struct SpawnBox
{
	b2Vec2 center, half;
	b2Rot rotation;
} SpawnBox;

static bool InsideBox( b2Pos p, const void* shape )
{
	const SpawnBox* box = shape;
	b2Vec2 local = b2InvRotateVector( box->rotation, b2Sub( b2ToVec2( p ), box->center ) );
	return fabsf( local.x ) <= box->half.x + SPAWN_EDGE && fabsf( local.y ) <= box->half.y + SPAWN_EDGE;
}

// A valley with a step in its floor and an island left dry, which a line leads in to and out of again
static const b2Pos s_valley[] = {
	{ -0.9f, 0.7f }, { -0.8f, -0.1f }, { -0.2f, -0.5f }, { 0.5f, -0.5f }, { 0.5f, 0.1f },  { 1.1f, 0.1f },	{ 1.2f, 0.7f },
	{ -0.2f, 0.7f }, { -0.2f, 0.5f },  { 0.0f, 0.5f },	 { 0.0f, 0.3f },  { -0.2f, 0.3f }, { -0.2f, 0.5f }, { -0.2f, 0.7f },
};
enum { VALLEY_POINTS = sizeof( s_valley ) / sizeof( s_valley[0] ) };

// Previews or spawns the test's shape of one kind: a box, a circle, a capsule, a polygon or an outline
static int PreviewKind( b2LiquidId liquidId, int kind, b2Pos* positions, int capacity )
{
	b2Polygon tile = b2MakeRoundedBox( 0.7f, 0.5f, 0.1f );
	switch ( kind )
	{
		case 0:
			return b2Liquid_PreviewBox( liquidId, ( b2Pos ){ -1.03f, -0.61f }, ( b2Pos ){ 0.9f, 0.72f }, positions, capacity );
		case 1:
			return b2Liquid_PreviewCircle( liquidId, ( b2Pos ){ 0.13f, 0.07f }, 0.8f, positions, capacity );
		case 2:
			return b2Liquid_PreviewCapsule( liquidId, ( b2Pos ){ -0.6f, -0.2f }, ( b2Pos ){ 0.7f, 0.3f }, 0.4f, positions, capacity );
		case 3:
			return b2Liquid_PreviewOutline( liquidId, s_valley, VALLEY_POINTS, positions, capacity );
		default:
			return b2Liquid_PreviewPolygon( liquidId, ( b2Pos ){ 0.1f, 0.2f }, b2MakeRot( 0.4f ), &tile, positions, capacity );
	}
}

static int SpawnKind( b2LiquidId liquidId, int kind )
{
	b2Polygon tile = b2MakeRoundedBox( 0.7f, 0.5f, 0.1f );
	switch ( kind )
	{
		case 0:
			return b2Liquid_SpawnBox( liquidId, ( b2Pos ){ -1.03f, -0.61f }, ( b2Pos ){ 0.9f, 0.72f }, b2Vec2_zero );
		case 1:
			return b2Liquid_SpawnCircle( liquidId, ( b2Pos ){ 0.13f, 0.07f }, 0.8f, b2Vec2_zero );
		case 2:
			return b2Liquid_SpawnCapsule( liquidId, ( b2Pos ){ -0.6f, -0.2f }, ( b2Pos ){ 0.7f, 0.3f }, 0.4f, b2Vec2_zero );
		case 3:
			return b2Liquid_SpawnOutline( liquidId, s_valley, VALLEY_POINTS, b2Vec2_zero );
		default:
			return b2Liquid_SpawnPolygon( liquidId, ( b2Pos ){ 0.1f, 0.2f }, b2MakeRot( 0.4f ), &tile, b2Vec2_zero );
	}
}

// A preview changes nothing, and gives exactly the particles the spawn after it adds: round a crate, a chain's front
// and over a sensor and a shape the liquid's filter leaves out, at any spacing, and up to the fluid's limit
static int FluidSpawnPreview( void )
{
	enum { PREVIEW_CAPACITY = 4096 };
	b2Pos* positions = calloc( PREVIEW_CAPACITY, sizeof( b2Pos ) );
	for ( int kind = 0; kind < 5; ++kind )
	{
		b2WorldDef worldDef = b2DefaultWorldDef();
		b2WorldId worldId = b2CreateWorld( &worldDef );
		b2FluidDef def = b2DefaultFluidDef();
		def.capacity = 64;
		b2FluidId fluidId = b2CreateFluid( worldId, &def );
		b2LiquidDef water = b2DefaultLiquidDef();
		water.categoryBits = 0x2;
		water.tuning.spawnSpacing = kind & 1 ? 0.97f : 1.09f;
		b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
		int open = PreviewKind( waterId, kind, NULL, 0 );

		// Neither of these leaves any particle out
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		shapeDef.isSensor = true;
		b2Circle circle = { { -0.3f, 0.1f }, 0.2f };
		b2CreateCircleShape( groundId, &shapeDef, &circle );
		shapeDef = b2DefaultShapeDef();
		shapeDef.filter.maskBits = ~(uint64_t)0x2;
		b2CreateCircleShape( groundId, &shapeDef, &circle );
		ENSURE( PreviewKind( waterId, kind, NULL, 0 ) == open );

		// These do
		b2Vec2 points[2] = { { 0.5f, -0.3f }, { -0.5f, -0.35f } };
		b2ChainDef chainDef = b2DefaultChainDef();
		chainDef.points = points;
		chainDef.pointCount = 2;
		chainDef.ghost1 = ( b2Vec2 ){ 2.0f, -0.3f };
		chainDef.ghost2 = ( b2Vec2 ){ -2.0f, -0.3f };
		b2CreateChain( groundId, &chainDef );
		int overChain = PreviewKind( waterId, kind, NULL, 0 );
		ENSURE( 0 < overChain && overChain < open );
		bodyDef.type = b2_dynamicBody;
		bodyDef.position = ( b2Pos ){ 0.2f, 0.2f };
		bodyDef.rotation = b2MakeRot( 0.3f );
		b2BodyId crateId = b2CreateBody( worldId, &bodyDef );
		shapeDef = b2DefaultShapeDef();
		b2Polygon crate = b2MakeBox( 0.15f, 0.2f );
		b2CreatePolygonShape( crateId, &shapeDef, &crate );

		uint64_t hash = b2World_GetStateHash( worldId );
		b2fFluid* f = b2GetWorldFromId( worldId )->fluid;
		int nextId = f->nextParticleId, count = PreviewKind( waterId, kind, positions, PREVIEW_CAPACITY );
		ENSURE( 0 < count && count < overChain && count <= PREVIEW_CAPACITY );
		ENSURE( b2World_GetStateHash( worldId ) == hash && f->nextParticleId == nextId && f->coarsenLiquids == 0 );
		ENSURE( b2Fluid_GetCapacity( fluidId ) == 64 && b2Fluid_GetParticleCount( fluidId ) == 0 );

		// Room for fewer gets the first of them, and the same count
		b2Pos few[4];
		few[3] = ( b2Pos ){ 77.0f, 77.0f };
		ENSURE( PreviewKind( waterId, kind, few, 3 ) == count );
		ENSURE( memcmp( few, positions, 3 * sizeof( b2Pos ) ) == 0 && few[3].x == 77.0f );

		ENSURE( SpawnKind( waterId, kind ) == count );
		b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
		ENSURE( particles.count == count );
		ENSURE( memcmp( particles.positions, positions, (size_t)count * sizeof( b2Pos ) ) == 0 );
		float area = b2Fluid_Measure( fluidId, waterId, b2MakeBoxRegion( ( b2Pos ){ -3.0f, -3.0f }, ( b2Pos ){ 3.0f, 3.0f } ) ).area;
		ENSURE( fabsf( area - (float)count * 0.8660254f * def.particleSpacing * def.particleSpacing ) < 1e-3f * area );

		// With liquid there already, and room for only ten more before the limit
		b2Fluid_SetMaxCapacity( fluidId, 0 );
		int limit = b2Fluid_GetMaxCapacity( fluidId ), room = 10, first = limit - room;
		b2ParticleSpawnDef fill = b2DefaultParticleSpawnDef();
		fill.count = first - count;
		fill.positions = positions;
		ENSURE( 0 < fill.count && fill.count <= PREVIEW_CAPACITY );
		ENSURE( b2Liquid_SpawnParticles( waterId, &fill ) == fill.count );
		hash = b2World_GetStateHash( worldId );
		ENSURE( PreviewKind( waterId, kind, positions, PREVIEW_CAPACITY ) == room );
		ENSURE( b2World_GetStateHash( worldId ) == hash );
		ENSURE( SpawnKind( waterId, kind ) == room );
		particles = b2Fluid_GetParticles( fluidId );
		ENSURE( memcmp( particles.positions + first, positions, (size_t)room * sizeof( b2Pos ) ) == 0 );
		ENSURE( PreviewKind( waterId, kind, positions, PREVIEW_CAPACITY ) == 0 && SpawnKind( waterId, kind ) == 0 );
		b2DestroyWorld( worldId );
	}
	free( positions );
	return 0;
}

// Whether a point is in the valley, taken apart by hand, or within an allowance for rounding of its edges
static bool InsideValley( b2Pos p, const void* shape )
{
	(void)shape;
	float x = (float)p.x, y = (float)p.y, e = 1e-3f;
	float left = y > -0.1f ? -0.8f - 0.125f * ( y + 0.1f ) : -0.8f - 1.5f * ( y + 0.1f );
	float right = y < 0.1f - e ? 0.5f : 1.1f + ( y - 0.1f ) / 6.0f;
	bool island = -0.2f + e < x && x < -e && 0.3f + e < y && y < 0.5f - e;
	return -0.5f - e <= y && y <= 0.7f + e && left - e <= x && x <= right + e && island == false;
}

// An outline fills evenly up to its edges, corners that go in and all, the same from any corner and either way round
static int FluidSpawnOutline( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );

	// One lattice over the whole: every particle in the outline's bounds is a particle of the box round them
	enum { OUTLINE_CAPACITY = 1024 };
	b2Pos box[OUTLINE_CAPACITY], first[OUTLINE_CAPACITY], again[OUTLINE_CAPACITY], points[VALLEY_POINTS];
	int boxCount = b2Liquid_PreviewBox( waterId, ( b2Pos ){ -0.9f, -0.5f }, ( b2Pos ){ 1.2f, 0.7f }, box, OUTLINE_CAPACITY );
	int count = b2Liquid_PreviewOutline( waterId, s_valley, VALLEY_POINTS, first, OUTLINE_CAPACITY ), k = 0;
	ENSURE( 0 < count && count < boxCount && boxCount <= OUTLINE_CAPACITY );
	for ( int i = 0; i < boxCount; ++i )
	{
		bool in = k < count && memcmp( box + i, first + k, sizeof( b2Pos ) ) == 0;
		ENSURE( in == InsideValley( box[i], NULL ) );
		k += in ? 1 : 0;
	}
	ENSURE( k == count );

	for ( int start = 0; start < VALLEY_POINTS; ++start )
	{
		for ( int way = 1; way < VALLEY_POINTS; way += VALLEY_POINTS - 2 )
		{
			for ( int i = 0; i < VALLEY_POINTS; ++i )
			{
				points[i] = s_valley[( start + i * way ) % VALLEY_POINTS];
			}
			ENSURE( b2Liquid_PreviewOutline( waterId, points, VALLEY_POINTS, again, OUTLINE_CAPACITY ) == count );
			ENSURE( memcmp( first, again, (size_t)count * sizeof( b2Pos ) ) == 0 );
		}
	}

	b2Vec2 velocity = { 1.0f, -2.0f };
	ENSURE( b2Liquid_SpawnOutline( waterId, s_valley, VALLEY_POINTS, velocity ) == count );
	ENSURE( CheckSpawned( fluidId, 0, velocity, InsideValley, NULL ) );
	b2DestroyWorld( worldId );
	return 0;
}

// Still liquid sleeps over a floor with corners of many angles. Where the wall farther from a particle counted in full or
// not at all, one resting in some corners buzzed for good and kept the liquid around it awake.
static int FluidSleepInCorners( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	float heights[7] = { 3.0f, 1.1f, 1.2f, 0.7f, 1.0f, 1.9f, 3.0f };
	for ( int i = 0; i < 6; ++i )
	{
		float x = (float)i;
		b2Vec2 points[4] = { { x, 0.0f }, { x + 1.0f, 0.0f }, { x + 1.0f, heights[i + 1] }, { x, heights[i] } };
		b2Hull hull = b2ComputeHull( points, 4 );
		b2Polygon column = b2MakePolygon( &hull, 0.0f );
		b2CreatePolygonShape( groundId, &shapeDef, &column );
	}

	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	int count = b2Liquid_SpawnBox( waterId, ( b2Pos ){ 0.5f, 0.7f }, ( b2Pos ){ 5.0f, 1.5f }, b2Vec2_zero ), asleep = 0;
	ENSURE( count > 0 );
	for ( int i = 0; i < 900 && asleep < count; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
		count = particles.count;
		asleep = 0;
		for ( int j = 0; j < count; ++j )
		{
			asleep += particles.asleep[j] != 0 ? 1 : 0;
		}
	}
	ENSURE( asleep == count );
	b2DestroyWorld( worldId );
	return 0;
}

// Spawning in shapes, removing by box, shape and liquid, emitters, and capacity that grows
static int FluidSpawnAndRemove( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );

	// Small to start with, so every spawn below makes it grow
	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 64;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	ENSURE( b2Fluid_GetCapacity( fluidId ) == 64 );

	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );

	// A particle spawned fills a triangle-lattice cell 0.97 particleSpacing across, 1.09 of the solver's spacing
	float spawnSpacing = 1.09f * def.particleSpacing / 1.125f, cellArea = 0.8660254f * spawnSpacing * spawnSpacing;

	b2Vec2 velocity = { 1.0f, -2.0f };
	b2Circle circle = { { 0.0f, 0.0f }, 0.5f };
	int count = b2Liquid_SpawnCircle( waterId, b2ToPos( circle.center ), circle.radius, velocity );
	ENSURE( fabsf( (float)count - B2_PI * circle.radius * circle.radius / cellArea ) < 0.1f * (float)count );
	ENSURE( CheckSpawned( fluidId, 0, velocity, InsideCircle, &circle ) );
	ENSURE( b2Fluid_GetCapacity( fluidId ) >= count );

	int first = b2Fluid_GetParticleCount( fluidId );
	b2Capsule capsule = { { 1.5f, -0.2f }, { 2.5f, 0.3f }, 0.3f };
	count = b2Liquid_SpawnCapsule( waterId, b2ToPos( capsule.center1 ), b2ToPos( capsule.center2 ), capsule.radius, velocity );
	float capsuleArea = 2.0f * capsule.radius * b2Distance( capsule.center1, capsule.center2 ) + B2_PI * capsule.radius * capsule.radius;
	ENSURE( fabsf( (float)count - capsuleArea / cellArea ) < 0.1f * (float)count );
	ENSURE( CheckSpawned( fluidId, first, velocity, InsideCapsule, &capsule ) );

	first = b2Fluid_GetParticleCount( fluidId );
	SpawnBox box = { { 0.0f, 2.0f }, { 0.6f, 0.4f }, b2MakeRot( 0.3f ) };
	b2Polygon polygon = b2MakeBox( box.half.x, box.half.y );
	count = b2Liquid_SpawnPolygon( waterId, b2ToPos( box.center ), box.rotation, &polygon, velocity );
	ENSURE( fabsf( (float)count - 4.0f * box.half.x * box.half.y / cellArea ) < 0.1f * (float)count );
	ENSURE( CheckSpawned( fluidId, first, velocity, InsideBox, &box ) );

	// An upright box, filled as the polygon was
	first = b2Fluid_GetParticleCount( fluidId );
	SpawnBox upright = { { -3.0f, 2.0f }, { 1.5f, 1.0f }, b2Rot_identity };
	count = b2Liquid_SpawnBox( waterId, b2ToPos( b2Sub( upright.center, upright.half ) ), b2ToPos( b2Add( upright.center, upright.half ) ), velocity );
	ENSURE( fabsf( (float)count - 4.0f * upright.half.x * upright.half.y / cellArea ) < 0.1f * (float)count );
	ENSURE( CheckSpawned( fluidId, first, velocity, InsideBox, &upright ) );
	int total = b2Fluid_GetParticleCount( fluidId );
	ENSURE( b2Fluid_GetCapacity( fluidId ) >= total );

	// A step, so the particles are sorted and the removals below run on a grid that holds
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	// Removing the right half of the circle takes exactly the particles in it, and the rest keep their ids
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	ENSURE( particles.count == total );
	bool* outside = calloc( (size_t)total, sizeof( bool ) );
	b2Pos lower = { 0.0f, -1.0f }, upper = { 1.0f, 1.0f };
	int inBox = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		b2Pos p = particles.positions[i];
		bool in = p.x >= lower.x && p.x <= upper.x && p.y >= lower.y && p.y <= upper.y;
		inBox += in ? 1 : 0;
		ENSURE( 0 <= particles.ids[i] && particles.ids[i] < total );
		outside[particles.ids[i]] = in == false;
	}
	ENSURE( inBox > 0 );
	ENSURE( b2Fluid_Remove( fluidId, b2_nullLiquidId, b2MakeBoxRegion( lower, upper ), FLT_MAX ).count == inBox );
	particles = b2Fluid_GetParticles( fluidId );
	ENSURE( particles.count == total - inBox && b2Fluid_GetParticleCount( fluidId ) == particles.count );
	ENSURE( IdsAreUnique( particles ) );
	for ( int i = 0; i < particles.count; ++i )
	{
		ENSURE( outside[particles.ids[i]] );
	}
	free( outside );
	ENSURE( b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeBoxRegion( lower, upper ) ).count == 0 );

	// A capped removal takes that many, from the bottom up: the upright box's lowest row and a bit, so every one that
	// goes is within a grid row, under 0.2 m, of the box's lowest particle
	{
		b2Pos boxLower = { -4.6f, 0.9f }, boxUpper = { -1.4f, 3.1f };
		particles = b2Fluid_GetParticles( fluidId );
		int startCount = particles.count, maxId = 0;
		float lowest = FLT_MAX;
		for ( int i = 0; i < particles.count; ++i )
		{
			maxId = particles.ids[i] > maxId ? particles.ids[i] : maxId;
			bool in = particles.positions[i].x >= boxLower.x && particles.positions[i].x <= boxUpper.x &&
					  particles.positions[i].y >= boxLower.y && particles.positions[i].y <= boxUpper.y;
			lowest = in && (float)particles.positions[i].y < lowest ? (float)particles.positions[i].y : lowest;
		}
		float* heightOf = calloc( (size_t)maxId + 1, sizeof( float ) );
		bool* gone = calloc( (size_t)maxId + 1, sizeof( bool ) );
		for ( int i = 0; i < particles.count; ++i )
		{
			heightOf[particles.ids[i]] = (float)particles.positions[i].y;
			gone[particles.ids[i]] = true;
		}
		// Half a particle over ten, which all have the finest size
		float each = 0.8660254f * def.particleSpacing * def.particleSpacing;
		b2FluidAmount capped = b2Fluid_Remove( fluidId, b2_nullLiquidId, b2MakeBoxRegion( boxLower, boxUpper ), 10.5f * each );
		ENSURE( capped.count == 10 );
		ENSURE( fabsf( capped.area - 10.0f * each ) < 0.001f * each );
		ENSURE( fabsf( capped.mass - water.density * capped.area ) < 0.001f * capped.mass );
		particles = b2Fluid_GetParticles( fluidId );
		ENSURE( particles.count == startCount - 10 );
		for ( int i = 0; i < particles.count; ++i )
		{
			gone[particles.ids[i]] = false;
		}
		int goneCount = 0;
		for ( int id = 0; id <= maxId; ++id )
		{
			if ( gone[id] )
			{
				ENSURE( heightOf[id] < lowest + 0.2f );
				goneCount += 1;
			}
		}
		ENSURE( goneCount == 10 );
		ENSURE( b2Fluid_Remove( fluidId, b2_nullLiquidId, b2MakeBoxRegion( boxLower, boxUpper ), 0.0f ).count == 0 );
		free( heightOf );
		free( gone );
	}

	// Removing one liquid's particles leaves the other's, by box and by a sensor shape
	b2LiquidDef oil = b2MakeOilDef();
	oil.tuning.adaptiveRatio = 1.0f;
	b2LiquidId oilId = b2CreateLiquid( fluidId, &oil );
	int oilCount = b2Liquid_SpawnCircle( oilId, ( b2Pos ){ -0.3f, 0.0f }, 0.3f, b2Vec2_zero );
	int before = b2Fluid_GetParticleCount( fluidId );
	ENSURE( b2Fluid_Remove( fluidId, oilId, b2MakeBoxRegion( ( b2Pos ){ -1.0f, -1.0f }, ( b2Pos ){ 0.0f, 1.0f } ), FLT_MAX ).count == oilCount );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == before - oilCount );
	ENSURE( b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeBoxRegion( ( b2Pos ){ -0.5f, -0.5f }, ( b2Pos ){ -0.1f, 0.5f } ) ).count > 0 );

	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Circle drain = { { -3.0f, 2.0f }, 0.5f };
	b2ShapeId drainId = b2CreateCircleShape( groundId, &sensorDef, &drain );
	ENSURE( b2Fluid_Remove( fluidId, oilId, b2MakeShapeRegion( drainId ), FLT_MAX ).count == 0 );
	ENSURE( b2Fluid_Remove( fluidId, waterId, b2MakeShapeRegion( drainId ), FLT_MAX ).count > 0 );
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < particles.count; ++i )
	{
		ENSURE( b2Length( b2Sub( b2ToVec2( particles.positions[i] ), drain.center ) ) > drain.radius - SPAWN_EDGE );
	}

	// Removal leaves the liquid stepping as before
	for ( int i = 0; i < 3; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( IdsAreUnique( b2Fluid_GetParticles( fluidId ) ) );
	b2DestroyLiquid( waterId );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == 0 );

	// An emitter adds speed times mouth length times time, laid as its liquid spawns, spawnSpacing of the solver's
	// spacing apart
	float oilSpacing = oil.tuning.spawnSpacing * def.particleSpacing / 1.125f;
	float speed = 2.0f, mouth = 0.5f, restArea = 0.8660254f * oilSpacing * oilSpacing;
	b2EmitterDef tapDef = b2DefaultEmitterDef();
	tapDef.point1 = ( b2Pos ){ 10.0f, 0.0f };
	tapDef.point2 = ( b2Pos ){ 10.0f + mouth, 0.0f };
	tapDef.velocity = ( b2Vec2 ){ 0.3f, -speed };
	b2EmitterId tapId = b2CreateEmitter( oilId, &tapDef );
	ENSURE( b2Emitter_IsValid( tapId ) );
	ENSURE( b2Emitter_GetDef( tapId ).velocity.y == -speed );
	for ( int i = 0; i < 30; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	int emitted = b2Fluid_GetParticleCount( fluidId );
	float expected = speed * mouth * 0.5f / restArea;
	ENSURE( fabsf( (float)emitted - expected ) < 0.1f * expected );

	// Disabled, it adds nothing; destroyed, its id is gone; and destroying its liquid ends another
	tapDef.enabled = false;
	b2Emitter_SetDef( tapId, &tapDef );
	for ( int i = 0; i < 5; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == emitted );
	b2DestroyEmitter( tapId );
	ENSURE( b2Emitter_IsValid( tapId ) == false );
	tapDef.enabled = true;
	b2EmitterId secondId = b2CreateEmitter( oilId, &tapDef );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	b2DestroyLiquid( oilId );
	ENSURE( b2Emitter_IsValid( secondId ) == false );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == 0 );
	b2DestroyFluid( fluidId );

	// A fluid with springs grows from 64 while they are in use, and stops at its most
	def.capacity = 64;
	def.maxCapacity = 500;
	fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef jelly = b2MakeJellyDef();
	jelly.tuning.adaptiveRatio = 1.0f;
	b2LiquidId jellyId = b2CreateLiquid( fluidId, &jelly );
	count = b2Liquid_SpawnCircle( jellyId, ( b2Pos ){ 0.0f, 0.0f }, 0.5f, b2Vec2_zero );
	ENSURE( count > 64 && count < def.maxCapacity );
	for ( int i = 0; i < 3; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	int more = b2Liquid_SpawnCircle( jellyId, ( b2Pos ){ 2.0f, 0.0f }, 0.8f, b2Vec2_zero );
	ENSURE( count + more == def.maxCapacity );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == def.maxCapacity && b2Fluid_GetCapacity( fluidId ) == def.maxCapacity );
	b2EmitterId fullId = b2CreateEmitter( jellyId, &tapDef );
	for ( int i = 0; i < 3; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Emitter_IsValid( fullId ) );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == def.maxCapacity );
	ENSURE( IdsAreUnique( b2Fluid_GetParticles( fluidId ) ) );

	// Raising the most lets the emitter go on; lowering it below the room there is keeps that room
	b2Fluid_SetMaxCapacity( fluidId, 4 * def.maxCapacity );
	ENSURE( b2Fluid_GetMaxCapacity( fluidId ) == 4 * def.maxCapacity );
	for ( int i = 0; i < 3; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Fluid_GetParticleCount( fluidId ) > def.maxCapacity );
	b2Fluid_SetMaxCapacity( fluidId, 10 );
	ENSURE( b2Fluid_GetMaxCapacity( fluidId ) == b2Fluid_GetCapacity( fluidId ) );
	ENSURE( b2Fluid_GetParticleSpacing( fluidId ) == def.particleSpacing );

	b2DestroyWorld( worldId );
	ENSURE( b2Emitter_IsValid( fullId ) == false );
	return 0;
}

// Each particle's velocity, by id, in an array longer than the largest id
static void VelocitiesById( b2FluidId fluidId, b2Vec2* velocities )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < particles.count; ++i )
	{
		velocities[particles.ids[i]] = ( b2Vec2 ){ particles.velocitiesX[i], particles.velocitiesY[i] };
	}
}

// Changing velocity in a box or a shape, blending it toward a velocity, and explosions, in a world without gravity
static int FluidPush( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 1000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );

	// Uniform sizes, so every particle has the same mass and the total velocity stands for momentum
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	int count = b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.0f, -0.5f }, ( b2Pos ){ 1.0f, 0.5f }, b2Vec2_zero );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == count );

	b2Vec2* before = malloc( (size_t)count * sizeof( b2Vec2 ) );
	b2Vec2* after = malloc( (size_t)count * sizeof( b2Vec2 ) );
	bool* inside = malloc( (size_t)count * sizeof( bool ) );

	// The right of the blob, with one edge through it, which no particle is on
	float left = 0.0123f, right = 2.0f, bottom = -2.0f, top = 2.0f;
	b2Pos lower = { left, bottom }, upper = { right, top };
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	int inBox = 0;
	for ( int i = 0; i < count; ++i )
	{
		b2Pos p = particles.positions[i];
		ENSURE( fabsf( (float)p.x - left ) > 1e-4f );
		inside[particles.ids[i]] = p.x >= left;
		inBox += p.x >= left ? 1 : 0;
	}
	ENSURE( 0 < inBox && inBox < count );

	// Exactly the particles inside change, by exactly the change
	b2Vec2 change = { 0.5f, 0.25f };
	VelocitiesById( fluidId, before );
	ENSURE( b2Fluid_AddVelocity( fluidId, b2_nullLiquidId, b2MakeBoxRegion( lower, upper ), change ) == inBox );
	VelocitiesById( fluidId, after );
	for ( int id = 0; id < count; ++id )
	{
		b2Vec2 expected = inside[id] ? b2Add( before[id], change ) : before[id];
		ENSURE( after[id].x == expected.x && after[id].y == expected.y );
	}

	// A sensor box over the same region takes the same particles: taking the change off again leaves the velocities
	// as they were, to rounding
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Polygon region = b2MakeOffsetBox( 0.5f * ( right - left ), 0.5f * ( top - bottom ),
										( b2Vec2 ){ 0.5f * ( left + right ), 0.5f * ( bottom + top ) }, b2Rot_identity );
	b2ShapeId regionId = b2CreatePolygonShape( groundId, &sensorDef, &region );
	ENSURE( b2Fluid_AddVelocity( fluidId, b2_nullLiquidId, b2MakeShapeRegion( regionId ), b2Neg( change ) ) == inBox );
	VelocitiesById( fluidId, after );
	for ( int id = 0; id < count; ++id )
	{
		ENSURE( b2Distance( after[id], before[id] ) < 1e-6f );
	}

	// Naming a liquid picks only its particles
	b2LiquidDef oil = b2MakeOilDef();
	b2LiquidId oilId = b2CreateLiquid( fluidId, &oil );
	ENSURE( b2Fluid_AddVelocity( fluidId, oilId, b2MakeBoxRegion( lower, upper ), change ) == 0 );
	ENSURE( b2Fluid_AddVelocity( fluidId, waterId, b2MakeBoxRegion( lower, upper ), b2Vec2_zero ) == inBox );
	b2DestroyLiquid( oilId );

	// A share of 1 sets the velocity, and a half halves the difference
	b2Vec2 target = { 1.0f, 0.0f };
	VelocitiesById( fluidId, before );
	ENSURE( b2Fluid_BlendVelocity( fluidId, b2_nullLiquidId, b2MakeBoxRegion( lower, upper ), ( b2Vec2 ){ 0.0f, 2.0f }, 0.5f ) == inBox );
	VelocitiesById( fluidId, after );
	for ( int id = 0; id < count; ++id )
	{
		b2Vec2 expected = inside[id] ? b2Lerp( before[id], ( b2Vec2 ){ 0.0f, 2.0f }, 0.5f ) : before[id];
		ENSURE( b2Distance( after[id], expected ) < 1e-6f );
	}
	ENSURE( b2Fluid_BlendVelocity( fluidId, b2_nullLiquidId, b2MakeShapeRegion( regionId ), target, 1.0f ) == inBox );
	VelocitiesById( fluidId, after );
	for ( int id = 0; id < count; ++id )
	{
		ENSURE( inside[id] == false || ( after[id].x == target.x && after[id].y == target.y ) );
	}

	// The next step moves them the way they were pushed
	b2Pos* start = malloc( (size_t)count * sizeof( b2Pos ) );
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		start[particles.ids[i]] = particles.positions[i];
	}
	float timeStep = 1.0f / 60.0f, pushedMove = 0.0f, otherMove = 0.0f;
	b2World_Step( worldId, timeStep, 4 );
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		float dx = (float)( particles.positions[i].x - start[particles.ids[i]].x );
		pushedMove += inside[particles.ids[i]] ? dx : 0.0f;
		otherMove += inside[particles.ids[i]] ? 0.0f : dx;
	}
	ENSURE( pushedMove / (float)inBox > 0.5f * target.x * timeStep );
	ENSURE( fabsf( otherMove / (float)( count - inBox ) ) < 0.5f * pushedMove / (float)inBox );

	free( start );
	free( before );
	free( after );
	free( inside );

	// An explosion in the middle of a still blob throws particles out from the centre, by impulsePerLength over
	// density times radius + falloff / 2 within the radius, less through the falloff, and none past it: nothing of the
	// particle spacing, so the blob is thrown as hard at any spacing. The new blob's ids follow the old one's.
	b2DestroyLiquid( waterId );
	waterId = b2CreateLiquid( fluidId, &water );
	int firstId = count;
	count = b2Liquid_SpawnCircle( waterId, ( b2Pos ){ 0.0f, 0.0f }, 0.6f, b2Vec2_zero );
	before = malloc( (size_t)( firstId + count ) * sizeof( b2Vec2 ) );
	after = malloc( (size_t)( firstId + count ) * sizeof( b2Vec2 ) );
	b2Explosion blast = b2DefaultExplosion();
	blast.position = ( b2Pos ){ 0.01f, 0.02f };
	blast.radius = 0.2f;
	blast.falloff = 0.2f;
	blast.impulsePerLength = 0.5f;
	float reach = blast.radius + blast.falloff, length = blast.radius + 0.5f * blast.falloff;
	int expectedCount = 0;
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		expectedCount += b2Distance( b2ToVec2( particles.positions[i] ), b2ToVec2( blast.position ) ) < reach ? 1 : 0;
	}
	ENSURE( b2Fluid_Explode( fluidId, &blast ) == expectedCount );

	float nearSpeed = 0.0f, farSpeed = 0.0f;
	int nearCount = 0, farCount = 0;
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		b2Vec2 offset = b2Sub( b2ToVec2( particles.positions[i] ), b2ToVec2( blast.position ) );
		b2Vec2 velocity = { particles.velocitiesX[i], particles.velocitiesY[i] };
		float d = b2Length( offset );
		float scale = d <= blast.radius ? 1.0f : b2MaxFloat( ( reach - d ) / blast.falloff, 0.0f );
		float expected = blast.impulsePerLength * scale / ( water.density * length );
		ENSURE( fabsf( b2Length( velocity ) - expected ) < 1e-3f * expected + 1e-6f );
		ENSURE( d >= reach ? b2Length( velocity ) == 0.0f : b2Dot( velocity, offset ) > 0.999f * b2Length( velocity ) * d );
		nearSpeed += d < blast.radius ? b2Length( velocity ) : 0.0f;
		nearCount += d < blast.radius ? 1 : 0;
		farSpeed += d > blast.radius && d < reach ? b2Length( velocity ) : 0.0f;
		farCount += d > blast.radius && d < reach ? 1 : 0;
	}
	ENSURE( nearCount > 0 && farCount > 0 && nearSpeed / (float)nearCount > 1.5f * farSpeed / (float)farCount );

	// b2World_Explode throws the liquid the same way, adding the same again
	VelocitiesById( fluidId, before );
	b2World_Explode( worldId, &blast );
	VelocitiesById( fluidId, after );
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		int id = particles.ids[i];
		float d = b2Distance( b2ToVec2( particles.positions[i] ), b2ToVec2( blast.position ) );
		b2Vec2 expected = d < reach ? b2MulSV( 2.0f, before[id] ) : before[id];
		ENSURE( b2Distance( after[id], expected ) < 1e-5f );
	}

	// And a step carries the particles out from the centre
	float spread = 0.0f, spreadBefore = 0.0f;
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		spreadBefore += b2Distance( b2ToVec2( particles.positions[i] ), b2ToVec2( blast.position ) );
	}
	b2World_Step( worldId, timeStep, 4 );
	particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < count; ++i )
	{
		spread += b2Distance( b2ToVec2( particles.positions[i] ), b2ToVec2( blast.position ) );
	}
	ENSURE( spread > spreadBefore );

	free( before );
	free( after );
	b2DestroyWorld( worldId );
	return 0;
}

// The highest particle of a liquid, or of every liquid for -1, and how many particles of it there are
static float TopOfLiquid( b2FluidId fluidId, int liquid, int* count )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	float top = -FLT_MAX;
	*count = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		if ( liquid < 0 || particles.liquids[i] == liquid )
		{
			top = (float)particles.positions[i].y > top ? (float)particles.positions[i].y : top;
			*count += 1;
		}
	}
	return top;
}

// Two liquids in one box over a floor, which pass through each other
static b2FluidId PoolOfTwo( b2WorldId worldId, b2LiquidId* liquids )
{
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 0.7f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
	b2Polygon left = b2MakeOffsetBox( 0.1f, 0.8f, ( b2Vec2 ){ -0.6f, 0.8f }, b2Rot_identity );
	b2Polygon right = b2MakeOffsetBox( 0.1f, 0.8f, ( b2Vec2 ){ 0.6f, 0.8f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2CreatePolygonShape( groundId, &shapeDef, &left );
	b2CreatePolygonShape( groundId, &shapeDef, &right );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 400;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef first = b2DefaultLiquidDef(), second = b2DefaultLiquidDef();
	first.tuning.adaptiveRatio = second.tuning.adaptiveRatio = 1.0f;
	first.categoryBits = 0x2;
	second.categoryBits = 0x4;
	first.maskBits = ~(uint64_t)0x4;
	second.maskBits = ~(uint64_t)0x2;
	liquids[0] = b2CreateLiquid( fluidId, &first );
	liquids[1] = b2CreateLiquid( fluidId, &second );

	// They share the box, the second shifted a little so that no two particles start at one point
	b2Liquid_SpawnBox( liquids[0], ( b2Pos ){ -0.45f, 0.05f }, ( b2Pos ){ 0.45f, 0.35f }, b2Vec2_zero );
	b2Liquid_SpawnBox( liquids[1], ( b2Pos ){ -0.43f, 0.06f }, ( b2Pos ){ 0.47f, 0.36f }, b2Vec2_zero );
	return fluidId;
}

// The final state of a scene that uses every filter at once, run with some number of workers: water and oil with
// adaptive sizes that pass through each other, and honey that pushes on both, so the several-liquid passes and three
// sets of depth boxes run; a shelf the oil passes through above the floor; and a crate the water passes through,
// dropped into the liquid. Particles 0.05 apart make 889 at the start, so each pass that reads neighbours (512
// particles a block at the least) is split in two. Returns the particle count and copies of positions
// and velocities, which the caller frees.
typedef struct FilterRun
{
	int count;
	b2Pos* positions;
	float *velocitiesX, *velocitiesY;
	b2Pos crate;
	b2Rot crateRotation;
} FilterRun;

static FilterRun RunFilterScene( int workerCount, int frames )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.workerCount = workerCount;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 1.7f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
	b2Polygon left = b2MakeOffsetBox( 0.1f, 1.5f, ( b2Vec2 ){ -1.6f, 1.5f }, b2Rot_identity );
	b2Polygon right = b2MakeOffsetBox( 0.1f, 1.5f, ( b2Vec2 ){ 1.6f, 1.5f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2CreatePolygonShape( groundId, &shapeDef, &left );
	b2CreatePolygonShape( groundId, &shapeDef, &right );
	b2ShapeDef shelfDef = b2DefaultShapeDef();
	shelfDef.filter.categoryBits = 0x10;
	shelfDef.filter.maskBits = ~(uint64_t)0x4;
	b2Polygon shelf = b2MakeOffsetBox( 1.5f, 0.05f, ( b2Vec2 ){ 0.0f, 0.8f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shelfDef, &shelf );

	b2BodyDef crateDef = b2DefaultBodyDef();
	crateDef.type = b2_dynamicBody;
	crateDef.position = ( b2Pos ){ 0.7f, 1.7f };
	crateDef.linearVelocity = ( b2Vec2 ){ -1.0f, -2.0f };
	b2BodyId crateId = b2CreateBody( worldId, &crateDef );
	b2ShapeDef crateShape = b2DefaultShapeDef();
	crateShape.density = 0.5f;
	crateShape.filter.maskBits = ~(uint64_t)( 0x2 | 0x10 );
	b2Polygon crateBox = b2MakeBox( 0.15f, 0.15f );
	b2CreatePolygonShape( crateId, &crateShape, &crateBox );

	b2FluidDef def = b2DefaultFluidDef();
	def.particleSpacing = 0.05f;
	def.capacity = 4000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef(), oil = b2MakeOilDef(), honey = b2MakeHoneyDef();
	water.categoryBits = 0x2;
	water.maskBits = ~(uint64_t)0x4;
	oil.categoryBits = 0x4;
	oil.maskBits = ~(uint64_t)0x2;
	honey.categoryBits = 0x8;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2LiquidId oilId = b2CreateLiquid( fluidId, &oil );
	b2LiquidId honeyId = b2CreateLiquid( fluidId, &honey );
	b2Liquid_SpawnBox( honeyId, ( b2Pos ){ -1.45f, 0.05f }, ( b2Pos ){ 1.45f, 0.35f }, b2Vec2_zero );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.45f, 0.9f }, ( b2Pos ){ 0.0f, 1.5f }, b2Vec2_zero );
	b2Liquid_SpawnBox( oilId, ( b2Pos ){ -1.4f, 0.95f }, ( b2Pos ){ 0.3f, 1.45f }, b2Vec2_zero );

	for ( int frame = 0; frame < frames; ++frame )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}

	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	FilterRun run = { 0 };
	run.count = particles.count;
	run.positions = malloc( (size_t)run.count * sizeof( b2Pos ) );
	run.velocitiesX = malloc( (size_t)run.count * sizeof( float ) );
	run.velocitiesY = malloc( (size_t)run.count * sizeof( float ) );
	memcpy( run.positions, particles.positions, (size_t)run.count * sizeof( b2Pos ) );
	memcpy( run.velocitiesX, particles.velocitiesX, (size_t)run.count * sizeof( float ) );
	memcpy( run.velocitiesY, particles.velocitiesY, (size_t)run.count * sizeof( float ) );
	run.crate = b2Body_GetPosition( crateId );
	run.crateRotation = b2Body_GetRotation( crateId );
	b2DestroyWorld( worldId );
	return run;
}

static void FreeFilterRun( FilterRun* run )
{
	free( run->positions );
	free( run->velocitiesX );
	free( run->velocitiesY );
}

// A sensor holding two liquids counts and reports each by itself, in the order of their ids, through a filter that
// leaves one out, a liquid made in the slot of one destroyed between steps, and the sensor's own end
static int SensorOfTwo( b2WorldId worldId, b2FluidId fluidId, b2LiquidId liquids[2] )
{
	float dt = 1.0f / 60.0f;
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId bodyId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Polygon box = b2MakeOffsetBox( 0.3f, 0.5f, ( b2Vec2 ){ 0.0f, 0.5f }, b2Rot_identity );
	b2ShapeId sensorId = b2CreatePolygonShape( bodyId, &sensorDef, &box );
	b2World_Step( worldId, dt, 4 );
	b2FluidEvents events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorBeginCount == 2 && events.sensorEndCount == 0 );
	float sum = 0.0f;
	for ( int l = 0; l < 2; ++l )
	{
		ENSURE( B2_ID_EQUALS( events.sensorBeginEvents[l].sensorShapeId, sensorId ) );
		ENSURE( B2_ID_EQUALS( events.sensorBeginEvents[l].liquidId, liquids[l] ) );
		float area = b2Fluid_Measure( fluidId, liquids[l], b2MakeShapeRegion( sensorId ) ).area;
		ENSURE( area > 0.0f && b2Shape_GetLiquidArea( sensorId, liquids[l] ) == area );
		sum += area;
	}
	float total = b2Shape_GetLiquidArea( sensorId, b2_nullLiquidId );
	ENSURE( fabsf( total - sum ) < 1e-5f * sum );

	// A step of no time changes nothing
	b2World_Step( worldId, 0.0f, 4 );
	events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorBeginCount == 0 && events.sensorEndCount == 0 );
	ENSURE( b2Shape_GetLiquidArea( sensorId, b2_nullLiquidId ) == total );

	// The first liquid, category 2, filtered out and back in
	b2Filter filter = b2Shape_GetFilter( sensorId ), without = filter;
	without.maskBits = ~(uint64_t)0x2;
	b2Shape_SetFilter( sensorId, without );
	b2World_Step( worldId, dt, 4 );
	events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorBeginCount == 0 && events.sensorEndCount == 1 );
	ENSURE( B2_ID_EQUALS( events.sensorEndEvents[0].liquidId, liquids[0] ) );
	ENSURE( b2Shape_GetLiquidArea( sensorId, liquids[0] ) == 0.0f );
	ENSURE( b2Shape_GetLiquidArea( sensorId, liquids[1] ) > 0.0f );
	b2Shape_SetFilter( sensorId, filter );
	b2World_Step( worldId, dt, 4 );
	events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorBeginCount == 1 && B2_ID_EQUALS( events.sensorBeginEvents[0].liquidId, liquids[0] ) );

	// Another liquid takes the first one's slot and place: until the step it has nothing in the sensor
	b2LiquidDef def = b2Liquid_GetDef( liquids[0] );
	b2LiquidId old = liquids[0];
	total = b2Shape_GetLiquidArea( sensorId, b2_nullLiquidId );
	b2DestroyLiquid( old );
	liquids[0] = b2CreateLiquid( fluidId, &def );
	ENSURE( liquids[0].index1 == old.index1 );
	b2Liquid_SpawnBox( liquids[0], ( b2Pos ){ -0.3f, 0.05f }, ( b2Pos ){ 0.3f, 0.3f }, b2Vec2_zero );
	ENSURE( b2Shape_GetLiquidArea( sensorId, liquids[0] ) == 0.0f );
	ENSURE( b2Shape_GetLiquidArea( sensorId, b2_nullLiquidId ) == total );
	b2World_Step( worldId, dt, 4 );
	events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorBeginCount == 1 && B2_ID_EQUALS( events.sensorBeginEvents[0].liquidId, liquids[0] ) );
	ENSURE( events.sensorEndCount == 1 && B2_ID_EQUALS( events.sensorEndEvents[0].liquidId, old ) );
	ENSURE( b2Shape_GetLiquidArea( sensorId, liquids[0] ) > 0.0f );

	// Destroyed, it ends both
	b2DestroyBody( bodyId );
	b2World_Step( worldId, dt, 4 );
	events = b2Fluid_GetEvents( fluidId );
	ENSURE( events.sensorBeginCount == 0 && events.sensorEndCount == 2 );
	for ( int l = 0; l < 2; ++l )
	{
		ENSURE( B2_ID_EQUALS( events.sensorEndEvents[l].sensorShapeId, sensorId ) );
		ENSURE( B2_ID_EQUALS( events.sensorEndEvents[l].liquidId, liquids[l] ) );
	}
	return 0;
}

// Liquids that pass through each other are given sizes by themselves, wherever the others are: two pools so far apart that
// their depths are measured apart, so that each part holds nothing of the other liquid, both awake and with the second
// asleep while the first is stirred; and one pool, with nothing yet of the second liquid. Each once divided by zero.
static int FluidFilterApart( void )
{
	for ( int scene = 0; scene < 3; ++scene )
	{
		float gap = scene == 0 ? 200.0f : 20.0f;
		b2WorldDef worldDef = b2DefaultWorldDef();
		b2WorldId worldId = b2CreateWorld( &worldDef );
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2FluidDef def = b2DefaultFluidDef();
		def.capacity = 1000;
		b2FluidId fluidId = b2CreateFluid( worldId, &def );
		b2LiquidId liquids[2];
		for ( int l = 0; l < 2; ++l )
		{
			float x = (float)l * gap;
			b2Polygon floor = b2MakeOffsetBox( 0.9f, 0.1f, ( b2Vec2 ){ x, -0.1f }, b2Rot_identity );
			b2Polygon left = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ x - 0.8f, 1.0f }, b2Rot_identity );
			b2Polygon right = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ x + 0.8f, 1.0f }, b2Rot_identity );
			b2CreatePolygonShape( groundId, &shapeDef, &floor );
			b2CreatePolygonShape( groundId, &shapeDef, &left );
			b2CreatePolygonShape( groundId, &shapeDef, &right );

			b2LiquidDef liquid = b2DefaultLiquidDef();
			ENSURE( liquid.tuning.adaptiveRatio > 1.0f );
			liquid.categoryBits = l == 0 ? 0x2 : 0x4;
			liquid.maskBits = ~(uint64_t)( l == 0 ? 0x4 : 0x2 );
			liquids[l] = b2CreateLiquid( fluidId, &liquid );
			if ( scene < 2 || l == 0 )
			{
				b2Liquid_SpawnBox( liquids[l], ( b2Pos ){ x - 0.65f, 0.05f }, ( b2Pos ){ x + 0.65f, 0.6f }, b2Vec2_zero );
			}
		}

		int awake[2] = { 0, 0 }, total[2] = { 0, 0 };
		for ( int i = 0; i < ( scene == 1 ? 1500 : 60 ); ++i )
		{
			b2Vec2 push = { i / 30 % 2 == 0 ? 0.1f : -0.1f, 0.0f };
			b2Fluid_AddVelocity( fluidId, liquids[0], b2MakeBoxRegion( ( b2Pos ){ -1.0f, 0.0f }, ( b2Pos ){ 1.0f, 2.0f } ), push );
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
			b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
			awake[0] = awake[1] = total[0] = total[1] = 0;
			for ( int k = 0; k < particles.count; ++k )
			{
				int l = particles.liquids[k] == b2Liquid_GetIndex( liquids[0] ) ? 0 : 1;
				total[l] += 1;
				awake[l] += particles.asleep[k] ? 0 : 1;
			}
			// A second of stirring beside the pool that sleeps
			if ( scene == 1 && awake[1] == 0 && i % 60 == 59 )
			{
				break;
			}
		}
		ENSURE( total[0] > 50 && ( scene < 2 ? total[1] > 50 : total[1] == 0 ) );
		ENSURE( awake[0] > 0 );
		ENSURE( scene != 1 || awake[1] == 0 );
		b2DestroyWorld( worldId );
	}
	return 0;
}

static b2FluidId MakeFilterTank( b2WorldId worldId, float spacing )
{
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 0.9f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
	b2Polygon left = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ -0.8f, 1.0f }, b2Rot_identity );
	b2Polygon right = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ 0.8f, 1.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2CreatePolygonShape( groundId, &shapeDef, &left );
	b2CreatePolygonShape( groundId, &shapeDef, &right );
	b2FluidDef def = b2DefaultFluidDef();
	def.particleSpacing = spacing;
	def.capacity = 2000;
	return b2CreateFluid( worldId, &def );
}

static int CountAwake( b2FluidId fluidId, b2LiquidId liquidId )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	int awake = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		awake += particles.liquids[i] == b2Liquid_GetIndex( liquidId ) && particles.asleep[i] == 0 ? 1 : 0;
	}
	return awake;
}

// What passes through still liquid does not wake it: a paddle, another liquid poured in and drained again, and one spawned
// a particle at a time. A paddle that pushes on it does, and so does more of the same liquid. Liquid settles and falls
// asleep round a paddle that passes through it, too.
static int FluidFilterWakes( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidId fluidId = MakeFilterTank( worldId, 0.05f );
	b2LiquidDef still = b2DefaultLiquidDef(), other = b2DefaultLiquidDef();
	still.categoryBits = 0x2;
	still.maskBits = ~(uint64_t)0x4;
	other.categoryBits = 0x4;
	other.maskBits = ~(uint64_t)0x2;
	b2LiquidId stillId = b2CreateLiquid( fluidId, &still ), otherId = b2CreateLiquid( fluidId, &other );
	b2Liquid_SpawnBox( stillId, ( b2Pos ){ -0.65f, 0.05f }, ( b2Pos ){ 0.65f, 0.6f }, b2Vec2_zero );

	b2BodyDef bodyDef = b2DefaultBodyDef();
	bodyDef.type = b2_kinematicBody;
	bodyDef.position = ( b2Pos ){ 0.0f, 0.3f };
	b2BodyId paddleId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	shapeDef.filter.maskBits = ~(uint64_t)0x2;
	b2Polygon paddle = b2MakeBox( 0.05f, 0.15f );
	b2ShapeId shapeId = b2CreatePolygonShape( paddleId, &shapeDef, &paddle );

	float dt = 1.0f / 60.0f;
	int steps = 0;
	do
	{
		b2Body_SetLinearVelocity( paddleId, ( b2Vec2 ){ steps / 20 % 2 == 0 ? 1.0f : -1.0f, 0.0f } );
		b2World_Step( worldId, dt, 4 );
		steps += 1;
	}
	while ( steps < 1200 && CountAwake( fluidId, stillId ) > 0 );
	ENSURE( CountAwake( fluidId, stillId ) == 0 );

	b2EmitterDef emitterDef = b2DefaultEmitterDef();
	emitterDef.point1 = ( b2Pos ){ -0.1f, 0.5f };
	emitterDef.point2 = ( b2Pos ){ 0.1f, 0.5f };
	emitterDef.velocity = ( b2Vec2 ){ 0.0f, -1.0f };
	b2EmitterId emitterId = b2CreateEmitter( otherId, &emitterDef );
	b2FluidRegion tank = b2MakeBoxRegion( ( b2Pos ){ -1.0f, 0.0f }, ( b2Pos ){ 1.0f, 2.0f } );
	for ( int i = 0; i < 120; ++i )
	{
		b2Body_SetLinearVelocity( paddleId, ( b2Vec2 ){ i / 20 % 2 == 0 ? 1.0f : -1.0f, 0.0f } );
		if ( i == 60 )
		{
			b2DestroyEmitter( emitterId );
			b2Pos at = { 0.2f, 0.3f };
			b2ParticleSpawnDef spawn = b2DefaultParticleSpawnDef();
			spawn.count = 1;
			spawn.positions = &at;
			ENSURE( b2Liquid_SpawnParticles( otherId, &spawn ) == 1 );
			ENSURE( b2Liquid_SpawnBox( otherId, ( b2Pos ){ -0.4f, 0.1f }, ( b2Pos ){ -0.2f, 0.3f }, b2Vec2_zero ) > 0 );
		}
		if ( i == 90 )
		{
			ENSURE( b2Fluid_Remove( fluidId, otherId, tank, FLT_MAX ).count > 0 );
		}
		b2World_Step( worldId, dt, 4 );
		ENSURE( i < 30 || i >= 90 || CountAwake( fluidId, otherId ) > 0 );
		ENSURE( CountAwake( fluidId, stillId ) == 0 );
	}

	// What pushes on it wakes it
	b2FluidAmount taken = b2Fluid_Remove( fluidId, b2_nullLiquidId, b2MakeBoxRegion( ( b2Pos ){ 0.4f, 0.0f }, ( b2Pos ){ 0.5f, 0.1f } ), FLT_MAX );
	ENSURE( taken.count > 0 && CountAwake( fluidId, stillId ) > 0 );
	b2Body_SetLinearVelocity( paddleId, b2Vec2_zero );
	for ( int i = 0; i < 1200 && CountAwake( fluidId, stillId ) > 0; ++i )
	{
		b2World_Step( worldId, dt, 4 );
	}
	ENSURE( CountAwake( fluidId, stillId ) == 0 );
	b2Shape_SetFilter( shapeId, b2DefaultFilter() );
	b2Body_SetLinearVelocity( paddleId, ( b2Vec2 ){ 0.5f, 0.0f } );
	b2World_Step( worldId, dt, 4 );
	ENSURE( CountAwake( fluidId, stillId ) > 0 );
	b2DestroyWorld( worldId );
	return 0;
}

// A moving body put into still liquid wakes all the liquid near it in the next substep, also just after part of the liquid
// fell asleep beside the rest, when that substep files the particles and they are not yet where the grid of sleeping ones
// holds them
static int FluidWakeFiled( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidId fluidId = MakeFilterTank( worldId, 0.05f );
	b2LiquidDef def = b2DefaultLiquidDef();
	def.tuning.adaptiveRatio = 1.0f;
	b2LiquidId liquidId = b2CreateLiquid( fluidId, &def );
	b2Liquid_SpawnBox( liquidId, ( b2Pos ){ -0.65f, 0.05f }, ( b2Pos ){ 0.65f, 0.6f }, b2Vec2_zero );
	for ( int round = 0; round < 2; ++round )
	{
		for ( int i = 0; i < 6000 && ( i == 0 || CountAwake( fluidId, liquidId ) > 0 ); ++i )
		{
			b2World_Step( worldId, 1.0f / 240.0f, 1 );
		}
		ENSURE( CountAwake( fluidId, liquidId ) == 0 && b2fNeedsFiling( b2fGetFluid( fluidId ) ) );
		if ( round == 0 )
		{
			// Filed, then part of it woken, too gently to wake the rest
			b2World_Step( worldId, 1.0f / 240.0f, 1 );
			b2FluidRegion part = b2MakeBoxRegion( ( b2Pos ){ -0.7f, 0.0f }, ( b2Pos ){ 0.1f, 1.0f } );
			b2Fluid_AddVelocity( fluidId, liquidId, part, ( b2Vec2 ){ 0.001f, 0.0f } );
			b2World_Step( worldId, 1.0f / 240.0f, 1 );
			int woken = CountAwake( fluidId, liquidId );
			ENSURE( woken > 0 && woken < b2Fluid_GetParticleCount( fluidId ) );
		}
	}

	b2BodyDef bodyDef = b2DefaultBodyDef();
	bodyDef.type = b2_kinematicBody;
	bodyDef.position = ( b2Pos ){ -0.1f, 0.25f };
	bodyDef.linearVelocity = ( b2Vec2 ){ 0.1f, 0.0f };
	b2BodyId bodyId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon box = b2MakeSquare( 0.05f );
	b2CreatePolygonShape( bodyId, &shapeDef, &box );
	b2World_Step( worldId, 1.0f / 1000.0f, 1 );

	// Near is within the bounds the solver has for the box, grown by half their side (b2fWakeHeld), less a little for
	// what moved in this step
	const b2fFluid* f = b2fGetFluid( fluidId );
	const b2fShape* shape = NULL;
	for ( int i = 0; i < f->shapes.count; ++i )
	{
		shape = f->bodies.data[f->shapes.data[i].bodyIndex].awake ? f->shapes.data + i : shape;
	}
	ENSURE( shape != NULL );
	float grow = 0.5f * (float)( shape->maxX - shape->minX ) - 0.01f;
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	int near = 0, awake = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		b2Pos p = particles.positions[i];
		if ( shape->minX - grow < p.x && p.x < shape->maxX + grow && shape->minY - grow < p.y && p.y < shape->maxY + grow )
		{
			near += 1;
			awake += particles.asleep[i] == 0 ? 1 : 0;
		}
	}
	ENSURE( near > 10 && awake == near );
	b2DestroyWorld( worldId );
	return 0;
}

// Two beds of sand asleep in one place that pass through each other. A lump thrown into one of them holds the same
// stresses as with the other bed gone, which it leaves asleep.
static int FluidFilterSand( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidId fluidId = MakeFilterTank( worldId, 0.05f );
	b2LiquidId sands[2];
	for ( int l = 0; l < 2; ++l )
	{
		b2LiquidDef sand = b2MakeSandDef();
		sand.categoryBits = l == 0 ? 0x2 : 0x4;
		sand.maskBits = ~(uint64_t)( l == 0 ? 0x4 : 0x2 );
		sands[l] = b2CreateLiquid( fluidId, &sand );
		b2Liquid_SpawnBox( sands[l], ( b2Pos ){ -0.65f, 0.03f }, ( b2Pos ){ 0.65f, 0.4f }, b2Vec2_zero );
	}
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < 1500 && memchr( particles.asleep, 0, (size_t)particles.count ) != NULL; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		particles = b2Fluid_GetParticles( fluidId );
	}
	ENSURE( memchr( particles.asleep, 0, (size_t)particles.count ) == NULL );
	int size = b2World_GetSnapshot( worldId, NULL, 0 );
	uint8_t* image = malloc( (size_t)size );
	ENSURE( b2World_GetSnapshot( worldId, image, size ) == size );

	b2Vec2 stresses[2][100];
	int counts[2] = { 0, 0 };
	for ( int run = 0; run < 2; ++run )
	{
		ENSURE( b2World_RestoreFromSnapshot( worldId, image, size ) );
		if ( run == 1 )
		{
			b2Fluid_Remove( fluidId, sands[0], b2MakeBoxRegion( ( b2Pos ){ -2.0f, -1.0f }, ( b2Pos ){ 2.0f, 2.0f } ), FLT_MAX );
			ENSURE( CountAwake( fluidId, sands[1] ) == 0 );
		}
		particles = b2Fluid_GetParticles( fluidId );
		int first = 0;
		for ( int i = 0; i < particles.count; ++i )
		{
			first = b2MaxInt( first, particles.ids[i] + 1 );
		}
		ENSURE( b2Liquid_SpawnBox( sands[1], ( b2Pos ){ -0.1f, 0.3f }, ( b2Pos ){ 0.1f, 0.45f }, ( b2Vec2 ){ 2.0f, -1.0f } ) > 0 );
		b2World_Step( worldId, 1.0f / 240.0f, 1 );
		b2World_Step( worldId, 1.0f / 240.0f, 1 );
		ENSURE( CountAwake( fluidId, sands[0] ) == 0 );
		particles = b2Fluid_GetParticles( fluidId );
		for ( int i = 0; i < particles.count; ++i )
		{
			int at = particles.ids[i] - first;
			if ( at >= 0 )
			{
				ENSURE( at < 100 );
				stresses[run][at] = particles.shearStresses[i];
				counts[run] += 1;
			}
		}
	}
	free( image );
	b2DestroyWorld( worldId );
	ENSURE( counts[0] == counts[1] && counts[0] > 5 );
	float most = 0.0f, apart = 0.0f;
	for ( int i = 0; i < counts[0]; ++i )
	{
		most = b2MaxFloat( most, b2Length( stresses[0][i] ) );
		apart = b2MaxFloat( apart, b2Distance( stresses[0][i], stresses[1][i] ) );
	}
	ENSURE( most > 0.0f && apart < 0.001f * most );
	return 0;
}

// What the liquid collides with: a grate it falls through, a crate it ignores and then lifts, two liquids that pass
// through each other, a sensor that counts one of them, and an explosion that throws only one
static int FluidFilter( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 1.0f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
	b2Polygon left = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ -0.9f, 1.0f }, b2Rot_identity );
	b2Polygon right = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ 0.9f, 1.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2CreatePolygonShape( groundId, &shapeDef, &left );
	b2CreatePolygonShape( groundId, &shapeDef, &right );

	// A grate across the tank that the liquid, category 2, passes through, and that the crate passes through too
	float grateY = 0.7f;
	b2ShapeDef grateDef = b2DefaultShapeDef();
	grateDef.filter.categoryBits = 0x8;
	grateDef.filter.maskBits = ~(uint64_t)0x2;
	b2Polygon grate = b2MakeOffsetBox( 0.8f, 0.05f, ( b2Vec2 ){ 0.0f, grateY }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &grateDef, &grate );

	// A crate of half the liquid's density on the floor, which at first ignores the liquid
	b2BodyDef crateDef = b2DefaultBodyDef();
	crateDef.type = b2_dynamicBody;
	crateDef.position = ( b2Pos ){ 0.0f, 0.1f };
	b2BodyId crateId = b2CreateBody( worldId, &crateDef );
	b2ShapeDef crateShape = b2DefaultShapeDef();
	crateShape.density = 0.5f;
	crateShape.filter.categoryBits = 0x4;
	crateShape.filter.maskBits = ~(uint64_t)( 0x2 | 0x8 );
	b2Polygon crateBox = b2MakeBox( 0.1f, 0.1f );
	b2ShapeId crateShapeId = b2CreatePolygonShape( crateId, &crateShape, &crateBox );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 400;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	ENSURE( water.categoryBits == B2_DEFAULT_CATEGORY_BITS && water.maskBits == B2_DEFAULT_MASK_BITS );
	water.categoryBits = 0x2;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -0.75f, grateY + 0.1f }, ( b2Pos ){ 0.75f, grateY + 0.4f }, b2Vec2_zero );

	// The liquid falls through the grate onto the floor and over the crate, which feels nothing of it
	for ( int frame = 0; frame < 40; ++frame )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		b2FluidBodyState state = b2Body_GetLiquidState( crateId );
		ENSURE( state.inLiquid == false && state.force.x == 0.0f && state.force.y == 0.0f );
	}
	int count;
	float top = TopOfLiquid( fluidId, -1, &count );
	ENSURE( top < grateY - 0.1f );
	b2FluidAmount amount = b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeBoxRegion( ( b2Pos ){ -0.8f, 0.0f }, ( b2Pos ){ 0.8f, grateY } ) );
	ENSURE( amount.count == count );
	ENSURE( b2Body_GetPosition( crateId ).y < 0.12f );

	// Let it collide with the liquid, still not with the grate, and it rises
	b2Filter filter = crateShape.filter;
	filter.maskBits = ~(uint64_t)0x8;
	b2Shape_SetFilter( crateShapeId, filter );
	// The liquid inside the crate is thrown out when it starts colliding, so the crate can be in the air at any one
	// frame; it has to have been in the liquid
	float lift = 0.0f;
	bool wet = false;
	for ( int frame = 0; frame < 30; ++frame )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		b2FluidBodyState state = b2Body_GetLiquidState( crateId );
		lift = state.force.y > lift ? state.force.y : lift;
		wet = wet || state.inLiquid;
	}
	ENSURE( wet );
	ENSURE( lift > 0.0f );
	ENSURE( b2Body_GetPosition( crateId ).y > 0.2f );
	b2DestroyWorld( worldId );

	// Two liquids that do not collide, spawned in one place, pass through each other: each stays at the depth it would
	// have alone, 0.3, where liquids that push on each other would stack to twice that
	{
		worldId = b2CreateWorld( &worldDef );
		b2LiquidId liquids[2];
		fluidId = PoolOfTwo( worldId, liquids );
		for ( int frame = 0; frame < 20; ++frame )
		{
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
		}
		int counts[2];
		float first = TopOfLiquid( fluidId, 0, counts ), second = TopOfLiquid( fluidId, 1, counts + 1 );
		ENSURE( fabsf( first - second ) < 2.0f * def.particleSpacing );
		ENSURE( first < 0.42f && second < 0.42f );

		// A sensor over the pool that only the second liquid collides with holds just that
		b2BodyId sensorBody = b2CreateBody( worldId, &bodyDef );
		b2ShapeDef sensorDef = b2DefaultShapeDef();
		sensorDef.isSensor = true;
		sensorDef.filter.maskBits = ~(uint64_t)0x2;
		b2Polygon sensorBox = b2MakeOffsetBox( 0.5f, 0.5f, ( b2Vec2 ){ 0.0f, 0.5f }, b2Rot_identity );
		b2ShapeId sensorId = b2CreatePolygonShape( sensorBody, &sensorDef, &sensorBox );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
		float area = 0.0f;
		for ( int i = 0; i < particles.count; ++i )
		{
			area += particles.liquids[i] == 1 ? 0.8660254f * particles.sizes[i] * particles.sizes[i] : 0.0f;
		}
		ENSURE( fabsf( b2Shape_GetLiquidArea( sensorId, b2_nullLiquidId ) - area ) < 1e-3f * area );
		ENSURE( b2Shape_GetLiquidArea( sensorId, liquids[0] ) == 0.0f );

		// An explosion whose mask leaves out the first liquid throws only the second
		b2Vec2* before = malloc( (size_t)particles.count * sizeof( b2Vec2 ) );
		b2Vec2* after = malloc( (size_t)particles.count * sizeof( b2Vec2 ) );
		VelocitiesById( fluidId, before );
		b2Explosion blast = b2DefaultExplosion();
		blast.position = ( b2Pos ){ 0.0f, 0.1f };
		blast.radius = 0.15f;
		blast.falloff = 0.1f;
		blast.impulsePerLength = 1.0f;
		blast.maskBits = 0x4;
		int pushed = b2Fluid_Explode( fluidId, &blast );
		VelocitiesById( fluidId, after );
		particles = b2Fluid_GetParticles( fluidId );
		int moved = 0;
		for ( int i = 0; i < particles.count; ++i )
		{
			int id = particles.ids[i];
			bool changed = before[id].x != after[id].x || before[id].y != after[id].y;
			ENSURE( particles.liquids[i] == 1 || changed == false );
			moved += changed ? 1 : 0;
		}
		ENSURE( pushed > 0 && moved == pushed && pushed < counts[1] );
		blast.maskBits = 0x10;
		ENSURE( b2Fluid_Explode( fluidId, &blast ) == 0 );
		free( before );
		free( after );

		b2DestroyBody( sensorBody );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		ENSURE( SensorOfTwo( worldId, fluidId, liquids ) == 0 );
		b2DestroyWorld( worldId );
	}

	// With every filter in use, one worker and four give the same liquid and crate, bit for bit
	FilterRun one = RunFilterScene( 1, 20 ), four = RunFilterScene( 4, 20 );
	ENSURE( one.count == four.count );
	ENSURE( memcmp( one.positions, four.positions, (size_t)one.count * sizeof( b2Pos ) ) == 0 );
	ENSURE( memcmp( one.velocitiesX, four.velocitiesX, (size_t)one.count * sizeof( float ) ) == 0 );
	ENSURE( memcmp( one.velocitiesY, four.velocitiesY, (size_t)one.count * sizeof( float ) ) == 0 );
	ENSURE( memcmp( &one.crate, &four.crate, sizeof( b2Pos ) ) == 0 );
	ENSURE( memcmp( &one.crateRotation, &four.crateRotation, sizeof( b2Rot ) ) == 0 );
	FreeFilterRun( &one );
	FreeFilterRun( &four );
	return 0;
}

// A particle with more neighbours than B2F_PAIRS_PER_PARTICLE, which the passes for sizes that vary keep a list of, still
// forms springs. Three spawns on the same box crowd every particle with about three times the neighbours of liquid at
// rest. Liquid of one size takes the pair passes, whose lists hold each pair once, for the particle that found it.
static int FluidCrowdedSprings( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 4000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	// One size, or the crowded spawn would merge away before the step
	b2LiquidDef jelly = b2MakeJellyDef();
	jelly.tuning.adaptiveRatio = 1.0f;
	b2LiquidId jellyId = b2CreateLiquid( fluidId, &jelly );
	for ( int i = 0; i < 3; ++i )
	{
		b2Liquid_SpawnBox( jellyId, ( b2Pos ){ -0.5f, -0.5f }, ( b2Pos ){ 0.5f, 0.5f }, b2Vec2_zero );
	}
	b2World_Step( worldId, 1.0f / 60.0f, 1 );

	// Each spring is in the table once, so a particle's springs are those with its id at either end
	const b2fFluid* f = b2GetWorld( worldId.index1 - 1 )->fluid;
	int* springsOfId = calloc( (size_t)f->nextParticleId, sizeof( int ) );
	for ( int s = 0; s < f->springs.count; ++s )
	{
		springsOfId[f->springs.data[s].idA] += 1;
		springsOfId[f->springs.data[s].idB] += 1;
	}
	int* neighbours = calloc( (size_t)f->count, sizeof( int ) );
	for ( int c = 0; c < f->pairChunkCount; ++c )
	{
		const b2fPairChunk* chunk = f->pairChunks + c;
		for ( int p = 0; p < chunk->count; ++p )
		{
			neighbours[chunk->first + chunk->j[p]] += 1;
		}
		for ( int i = chunk->first; i < chunk->last; ++i )
		{
			neighbours[i] += f->pairCounts[i];
		}
	}
	int crowded = 0, springless = 0;
	for ( int i = 0; i < f->count; ++i )
	{
		if ( neighbours[i] > B2F_PAIRS_PER_PARTICLE )
		{
			crowded += 1;
			springless += springsOfId[f->id[i]] == 0 ? 1 : 0;
		}
	}
	free( springsOfId );
	free( neighbours );
	ENSURE( crowded > 0 );
	ENSURE( springless == 0 );

	b2DestroyWorld( worldId );
	return 0;
}

// A closed square tank 6 m across, its floor at y = 0, with water 2 m deep against the left wall, or a 2 m square of it
// in the middle for no gravity
static void MakeAdaptiveTank( b2WorldId worldId, b2Vec2 gravity )
{
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId tankId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon walls[4] = {
		b2MakeOffsetBox( 4.0f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity ),
		b2MakeOffsetBox( 4.0f, 0.5f, ( b2Vec2 ){ 0.0f, 6.5f }, b2Rot_identity ),
		b2MakeOffsetBox( 0.5f, 4.0f, ( b2Vec2 ){ -3.5f, 3.0f }, b2Rot_identity ),
		b2MakeOffsetBox( 0.5f, 4.0f, ( b2Vec2 ){ 3.5f, 3.0f }, b2Rot_identity ),
	};
	for ( int i = 0; i < 4; ++i )
	{
		b2CreatePolygonShape( tankId, &shapeDef, walls + i );
	}

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 4000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	float s = def.particleSpacing;
	b2Pos lower = { -3.0f + s, s }, upper = { -1.0f, 6.0f - s };
	if ( gravity.x == 0.0f && gravity.y == 0.0f )
	{
		lower = ( b2Pos ){ -1.0f, 2.0f };
		upper = ( b2Pos ){ 1.0f, 4.0f };
	}
	b2Liquid_SpawnBox( waterId, lower, upper, b2Vec2_zero );
}

// Adaptive sizes do not go by gravity's direction: with sideways gravity or none at all nothing is divided by zero, and
// the liquid does not turn coarsest
static int FluidAdaptiveGravity( void )
{
	b2Vec2 gravities[2] = { { -10.0f, 0.0f }, { 0.0f, 0.0f } };
	for ( int k = 0; k < 2; ++k )
	{
		b2WorldDef worldDef = b2DefaultWorldDef();
		worldDef.gravity = gravities[k];
		b2WorldId worldId = b2CreateWorld( &worldDef );
		MakeAdaptiveTank( worldId, gravities[k] );
		for ( int i = 0; i < 30; ++i )
		{
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
		}

		const b2fFluid* f = b2GetWorld( worldId.index1 - 1 )->fluid;
		float fine = f->def.particleSpacing, coarse = f->liquids[0].def.tuning.adaptiveRatio * fine;
		int coarsest = 0;
		for ( int i = 0; i < f->count; ++i )
		{
			ENSURE( isfinite( f->adaptDepth[i] ) );
			ENSURE( isfinite( (float)f->pos[i].x ) && isfinite( (float)f->pos[i].y ) );
			ENSURE( f->size[i] >= 0.2f * fine && f->size[i] <= 1.01f * coarse );
			coarsest += f->size[i] > 0.7f * coarse ? 1 : 0;
		}
		ENSURE( coarsest < f->count / 10 );
		b2DestroyWorld( worldId );
	}
	return 0;
}

// A circle of water 3 m across resting in a tank, run at a step rate and substep count for some steps, and a crate
// let go just over it, in its reach. Without coarsen the circle is spawned before the liquid has adaptive sizes, so it starts fine and
// coarsens as it moves.
typedef struct CircleRun
{
	// Particles spawned, after the first step and after the last
	int spawned, firstStep, last;
	// When the crate began in the liquid
	float begin;
	// The liquid's area at the spawn and after the first step
	float spawnArea, firstArea;
} CircleRun;

static CircleRun RunCircleAndCrate( float hz, int subSteps, bool coarsen, int steps )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon walls[3] = {
		b2MakeOffsetBox( 3.5f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity ),
		b2MakeOffsetBox( 0.5f, 4.0f, ( b2Vec2 ){ -3.5f, 4.0f }, b2Rot_identity ),
		b2MakeOffsetBox( 0.5f, 4.0f, ( b2Vec2 ){ 3.5f, 4.0f }, b2Rot_identity ),
	};
	for ( int i = 0; i < 3; ++i )
	{
		b2CreatePolygonShape( groundId, &shapeDef, walls + i );
	}

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 8000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	float ratio = water.tuning.adaptiveRatio;
	water.tuning.adaptiveRatio = coarsen ? ratio : 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	CircleRun run = { 0 };
	run.spawned = b2Liquid_SpawnCircle( waterId, ( b2Pos ){ 0.0f, 1.6f }, 1.5f, b2Vec2_zero );
	water.tuning.adaptiveRatio = ratio;
	b2Liquid_SetDef( waterId, &water );
	b2FluidRegion everywhere = b2MakeBoxRegion( ( b2Pos ){ -10.0f, -10.0f }, ( b2Pos ){ 10.0f, 10.0f } );
	run.spawnArea = b2Fluid_Measure( fluidId, b2_nullLiquidId, everywhere ).area;

	bodyDef.type = b2_dynamicBody;
	bodyDef.position = ( b2Pos ){ 0.0f, 3.45f };
	b2BodyId crateId = b2CreateBody( worldId, &bodyDef );
	b2Polygon box = b2MakeBox( 0.3f, 0.3f );
	shapeDef.density = 0.5f;
	b2CreatePolygonShape( crateId, &shapeDef, &box );

	run.begin = -1.0f;
	for ( int i = 1; i <= steps; ++i )
	{
		b2World_Step( worldId, 1.0f / hz, subSteps );
		if ( i == 1 )
		{
			run.firstStep = b2Fluid_GetParticleCount( fluidId );
			run.firstArea = b2Fluid_Measure( fluidId, b2_nullLiquidId, everywhere ).area;
		}
		if ( run.begin < 0.0f && b2Fluid_GetEvents( fluidId ).bodyBeginCount > 0 )
		{
			run.begin = (float)i / hz;
		}
	}
	run.last = b2Fluid_GetParticleCount( fluidId );
	b2DestroyWorld( worldId );
	return run;
}

// b2FluidDef::adaptiveSteps: sizes change in one step of each round, half a round after the step that measures, and the
// other steps leave them. Particles spawned between the two do not upset it, a snapshot between them goes on the same,
// and a round made shorter takes effect.
static int FluidSizeSteps( void )
{
	const int rounds[] = { 1, 2, 3, 8 };
	for ( int k = 0; k < 4; ++k )
	{
		int round = rounds[k];
		b2WorldDef worldDef = b2DefaultWorldDef();
		b2WorldId worldId = b2CreateWorld( &worldDef );
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon floor = b2MakeOffsetBox( 12.0f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &floor );
		b2FluidDef def = b2DefaultFluidDef();
		def.adaptiveSteps = round;
		b2FluidId fluidId = b2CreateFluid( worldId, &def );
		b2LiquidDef water = b2DefaultLiquidDef();
		b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
		b2Liquid_SpawnBox( waterId, ( b2Pos ){ -2.0f, 0.1f }, ( b2Pos ){ 2.0f, 2.0f }, b2Vec2_zero );
		int changed = 0;
		for ( int i = 0; i < 6 * round; ++i )
		{
			if ( i == round && round > 1 )
			{
				// The first step of this round measures, and these come after it, before the change
				b2World_Step( worldId, 1.0f / 60.0f, 4 );
				b2Liquid_SpawnCircle( waterId, ( b2Pos ){ 0.0f, 5.0f }, 0.3f, b2Vec2_zero );
				continue;
			}
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
			int changes = b2Fluid_GetProfile( fluidId ).sizeChanges;
			int place = i % round;
			ENSURE( changes == 0 || place == round / 2 );
			changed += changes > 0 ? 1 : 0;
		}
		ENSURE( changed >= 4 );

		// A snapshot taken after any step of the round goes on as the world did
		uint8_t* image = NULL;
		for ( int i = 0; i < round; ++i )
		{
			int size = b2World_GetSnapshot( worldId, NULL, 0 );
			image = realloc( image, (size_t)size );
			ENSURE( b2World_GetSnapshot( worldId, image, size ) == size );
			uint64_t hashes[2];
			for ( int run = 0; run < 2; ++run )
			{
				for ( int step = 0; step < round + 1; ++step )
				{
					b2World_Step( worldId, 1.0f / 60.0f, 4 );
				}
				hashes[run] = b2HashWorldStateDeep( b2GetWorldFromId( worldId ) );
				ENSURE( b2World_RestoreFromSnapshot( worldId, image, size ) );
			}
			ENSURE( hashes[0] == hashes[1] );
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
		}
		free( image );

		// Halfway through a round the steps change, so the next step starts a new round: with 1, it changes sizes itself
		for ( int i = 0; i < round - 1; ++i )
		{
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
		}
		b2Fluid_SetAdaptiveSteps( fluidId, 1 );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		ENSURE( b2Fluid_GetProfile( fluidId ).sizeChanges > 0 );
		b2DestroyWorld( worldId );
	}
	return 0;
}

// A pool in a box, asleep, and liquid thrown into it and against a wall, with a neighbour search every searchSubSteps
typedef struct SearchRun
{
	b2WorldId worldId;
	b2FluidId fluidId;
	b2LiquidId liquidId;
} SearchRun;

static SearchRun StartSearchRun( int searchSubSteps, bool sand )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	SearchRun run = { .worldId = b2CreateWorld( &worldDef ) };
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( run.worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 2.0f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
	b2Polygon left = b2MakeOffsetBox( 0.1f, 5.0f, ( b2Vec2 ){ -1.5f, 5.0f }, b2Rot_identity );
	b2Polygon right = b2MakeOffsetBox( 0.1f, 5.0f, ( b2Vec2 ){ 1.5f, 5.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2CreatePolygonShape( groundId, &shapeDef, &left );
	b2CreatePolygonShape( groundId, &shapeDef, &right );
	b2FluidDef def = b2DefaultFluidDef();
	def.searchSubSteps = searchSubSteps;
	run.fluidId = b2CreateFluid( run.worldId, &def );
	b2LiquidDef water = sand ? b2MakeSandDef() : b2DefaultLiquidDef();
	run.liquidId = b2CreateLiquid( run.fluidId, &water );
	b2Liquid_SpawnBox( run.liquidId, ( b2Pos ){ -1.4f, 0.0f }, ( b2Pos ){ 1.4f, 0.6f }, b2Vec2_zero );
	return run;
}

static int AwakeParticles( b2FluidId fluidId )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	int awake = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		awake += particles.asleep[i] == 0 ? 1 : 0;
	}
	return awake;
}

static uint32_t HashPositions( b2FluidId fluidId )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	return b2Hash( B2_HASH_INIT, (const uint8_t*)particles.positions, particles.count * (int)sizeof( b2Pos ) );
}

// b2FluidDef::searchSubSteps: the liquid stays in its box and wakes where it is hit however seldom it searches, a snapshot
// goes on as the world did, and nothing changes where every substep searches anyway
static int FluidSearchSubSteps( void )
{
	// One pool falls asleep, and each setting starts from a snapshot of it
	SearchRun run = StartSearchRun( 4, false );
	ENSURE( b2Fluid_GetSearchSubSteps( run.fluidId ) == 4 );
	for ( int i = 0; i < 900 && AwakeParticles( run.fluidId ) > 0; ++i )
	{
		b2World_Step( run.worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( AwakeParticles( run.fluidId ) == 0 );
	int count = b2Fluid_GetParticleCount( run.fluidId );
	int asleepSize = b2World_GetSnapshot( run.worldId, NULL, 0 );
	uint8_t* asleep = malloc( (size_t)asleepSize );
	ENSURE( b2World_GetSnapshot( run.worldId, asleep, asleepSize ) == asleepSize );

	const int searches[] = { 1, 2, 3, 4, 8 };
	for ( int k = 0; k < 5; ++k )
	{
		ENSURE( b2World_RestoreFromSnapshot( run.worldId, asleep, asleepSize ) );
		b2Fluid_SetSearchSubSteps( run.fluidId, searches[k] );

		// Eight substeps take in more than one search in a step at 2, 3 and 4
		b2Liquid_SpawnBox( run.liquidId, ( b2Pos ){ -1.0f, 1.5f }, ( b2Pos ){ -0.6f, 1.9f }, ( b2Vec2 ){ 25.0f, 0.0f } );
		int thrown = b2Fluid_GetParticleCount( run.fluidId ) - count, awake = 0;
		ENSURE( thrown > 0 );
		uint8_t* image = NULL;
		int size = 0;
		for ( int i = 0; i < 60; ++i )
		{
			if ( i == 45 )
			{
				size = b2World_GetSnapshot( run.worldId, NULL, 0 );
				image = malloc( (size_t)size );
				ENSURE( b2World_GetSnapshot( run.worldId, image, size ) == size );
			}
			b2World_Step( run.worldId, 1.0f / 60.0f, i % 2 == 0 ? 4 : 8 );
			int now = AwakeParticles( run.fluidId );
			awake = now > awake ? now : awake;
			b2FluidParticles particles = b2Fluid_GetParticles( run.fluidId );
			for ( int p = 0; p < particles.count; ++p )
			{
				b2Pos at = particles.positions[p];
				ENSURE( at.x > -1.41f && at.x < 1.41f && at.y > -0.01f );
			}
		}
		ENSURE( awake > 2 * thrown );
		uint64_t hash = b2HashWorldStateDeep( b2GetWorldFromId( run.worldId ) );
		ENSURE( b2World_RestoreFromSnapshot( run.worldId, image, size ) );
		for ( int i = 45; i < 60; ++i )
		{
			b2World_Step( run.worldId, 1.0f / 60.0f, i % 2 == 0 ? 4 : 8 );
		}
		ENSURE( b2HashWorldStateDeep( b2GetWorldFromId( run.worldId ) ) == hash );
		free( image );
	}
	free( asleep );
	b2DestroyWorld( run.worldId );

	// One substep a step, and sand at any number, search every time whatever the setting
	for ( int sand = 0; sand < 2; ++sand )
	{
		uint32_t hashes[2];
		for ( int k = 0; k < 2; ++k )
		{
			run = StartSearchRun( k == 0 ? 1 : 4, sand == 1 );
			for ( int i = 0; i < 30; ++i )
			{
				b2World_Step( run.worldId, sand == 1 ? 1.0f / 60.0f : 1.0f / 240.0f, sand == 1 ? 4 : 1 );
			}
			hashes[k] = HashPositions( run.fluidId );
			b2DestroyWorld( run.worldId );
		}
		ENSURE( hashes[0] == hashes[1] );
	}
	return 0;
}

// Adaptive sizes and spawns. Size changes and a body's inLiquid go by seconds, not steps: at 120 Hz with the same
// substep, liquid coarsens about as fast as at 60 Hz, and a crate begins in it at the same time, the step it comes in
// reach. Before, 120 Hz coarsened about twice as fast. With adaptive sizes a spawn coarsens before its first step, keeping its area; spawned
// before the liquid had them, it starts fine.
static int FluidCoarsenSpawns( void )
{
	CircleRun run60 = RunCircleAndCrate( 60.0f, 4, false, 15 );
	CircleRun run120 = RunCircleAndCrate( 120.0f, 2, false, 30 );
	ENSURE( run60.spawned == run120.spawned );
	ENSURE( run60.firstStep == run60.spawned );
	ENSURE( run60.last < 4 * run60.spawned / 5 );
	ENSURE( b2AbsFloat( (float)( run120.last - run60.last ) ) < 0.2f * (float)run60.last );
	ENSURE( run60.begin > 0.0f && run120.begin > 0.0f && b2AbsFloat( run120.begin - run60.begin ) < 0.01f );

	// Area is mass, which merging keeps
	CircleRun coarsened = RunCircleAndCrate( 60.0f, 4, true, 1 );
	ENSURE( coarsened.firstStep < coarsened.spawned / 2 );
	ENSURE( b2AbsFloat( coarsened.firstArea - coarsened.spawnArea ) < 1e-3f * coarsened.spawnArea );

	// Steps of no time, as an app takes while it is paused, leave a spawn waiting: the first real step moves it bit for
	// bit as if there had been none
	{
		b2WorldId worlds[2];
		b2FluidId fluids[2];
		for ( int w = 0; w < 2; ++w )
		{
			b2WorldDef pausedDef = b2DefaultWorldDef();
			worlds[w] = b2CreateWorld( &pausedDef );
			b2FluidDef fluidDef = b2DefaultFluidDef();
			fluids[w] = b2CreateFluid( worlds[w], &fluidDef );
			b2LiquidDef liquidDef = b2DefaultLiquidDef();
			b2LiquidId liquidId = b2CreateLiquid( fluids[w], &liquidDef );
			int spawned = b2Liquid_SpawnCircle( liquidId, ( b2Pos ){ 0.0f, 0.0f }, 2.0f, b2Vec2_zero );
			for ( int step = 0; step < 2 * w; ++step )
			{
				b2World_Step( worlds[w], 0.0f, 4 );
			}
			ENSURE( b2Fluid_GetParticleCount( fluids[w] ) == spawned );
			b2World_Step( worlds[w], 1.0f / 60.0f, 4 );
			ENSURE( b2Fluid_GetParticleCount( fluids[w] ) < spawned / 2 );
		}
		b2FluidParticles a = b2Fluid_GetParticles( fluids[0] ), b = b2Fluid_GetParticles( fluids[1] );
		ENSURE( a.count == b.count && memcmp( a.positions, b.positions, (size_t)a.count * sizeof( b2Pos ) ) == 0 );
		b2DestroyWorld( worlds[0] );
		b2DestroyWorld( worlds[1] );
	}

	// Settling moves the merged particles alone. Liquid spawned before, beside the new spawn and moving, and a crate
	// standing in the spawn, keep where they are and their velocities, and the spawn keeps its own velocity.
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2FluidDef def = b2DefaultFluidDef();
	b2LiquidDef water = b2DefaultLiquidDef();
	{
		b2WorldId worldId = b2CreateWorld( &worldDef );
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon floor = b2MakeOffsetBox( 12.0f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &floor );
		b2FluidId fluidId = b2CreateFluid( worldId, &def );
		b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
		b2Liquid_SpawnBox( waterId, ( b2Pos ){ -6.0f, 0.1f }, ( b2Pos ){ -4.2f, 1.0f }, b2Vec2_zero );
		for ( int i = 0; i < 3; ++i )
		{
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
		}

		bodyDef.type = b2_dynamicBody;
		bodyDef.position = ( b2Pos ){ -1.5f, 3.0f };
		bodyDef.linearVelocity = ( b2Vec2 ){ 0.5f, 0.0f };
		b2BodyId crateId = b2CreateBody( worldId, &bodyDef );
		b2Polygon crate = b2MakeBox( 0.5f, 0.5f );
		b2CreatePolygonShape( crateId, &shapeDef, &crate );

		b2fFluid* f = b2fGetFluid( fluidId );
		int before = f->count, firstNew = f->nextParticleId;
		b2Pos* oldPos = malloc( (size_t)before * sizeof( b2Pos ) );
		b2Vec2* oldVel = malloc( (size_t)before * sizeof( b2Vec2 ) );
		int* oldId = malloc( (size_t)before * sizeof( int ) );
		for ( int i = 0; i < before; ++i )
		{
			oldPos[i] = f->pos[i];
			oldVel[i] = ( b2Vec2 ){ f->vx[i], f->vy[i] };
			oldId[i] = f->id[i];
		}
		b2Vec2 velocity = { 1.0f, 0.0f };
		int added = b2Liquid_SpawnBox( waterId, ( b2Pos ){ -4.0f, 0.1f }, ( b2Pos ){ 0.0f, 4.1f }, velocity );
		f->worldGravity = b2World_GetGravity( worldId );
		b2fCoarsenSpawned( f, NULL, 1.0f / 240.0f );
		ENSURE( f->count < before + added / 2 );

		int kept = 0;
		for ( int i = 0; i < f->count; ++i )
		{
			ENSURE( isfinite( (float)f->pos[i].x ) && isfinite( (float)f->pos[i].y ) );
			if ( f->id[i] >= firstNew )
			{
				ENSURE( b2AbsFloat( f->vx[i] - velocity.x ) < 1e-5f && b2AbsFloat( f->vy[i] - velocity.y ) < 1e-5f );
				continue;
			}
			for ( int k = 0; k < before; ++k )
			{
				if ( oldId[k] == f->id[i] )
				{
					ENSURE( f->pos[i].x == oldPos[k].x && f->pos[i].y == oldPos[k].y );
					ENSURE( f->vx[i] == oldVel[k].x && f->vy[i] == oldVel[k].y );
					kept += 1;
				}
			}
		}
		ENSURE( kept == before );
		ENSURE( b2Body_GetPosition( crateId ).x == -1.5f && b2Body_GetPosition( crateId ).y == 3.0f );
		ENSURE( b2Body_GetLinearVelocity( crateId ).x == 0.5f && b2Body_GetLinearVelocity( crateId ).y == 0.0f );
		free( oldPos );
		free( oldVel );
		free( oldId );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );

		// A destroyed liquid's spawn waiting to coarsen goes with it, and so does one whose liquid loses adaptive
		// sizes, so a liquid made in the same slot before the step is not coarsened for it (review B2)
		ENSURE( f->coarsenLiquids == 0 );
		b2LiquidId otherId = b2CreateLiquid( fluidId, &water );
		int slot = b2Liquid_GetIndex( otherId );
		b2Liquid_SpawnCircle( otherId, ( b2Pos ){ 8.0f, 2.0f }, 1.0f, b2Vec2_zero );
		ENSURE( f->coarsenLiquids == 1u << slot );
		b2DestroyLiquid( otherId );
		ENSURE( f->coarsenLiquids == 0 );

		b2LiquidDef plain = water;
		plain.tuning.adaptiveRatio = 1.0f;
		b2LiquidId plainId = b2CreateLiquid( fluidId, &plain );
		ENSURE( b2Liquid_GetIndex( plainId ) == slot );
		int count = b2Liquid_SpawnCircle( plainId, ( b2Pos ){ 8.0f, 2.0f }, 1.0f, b2Vec2_zero );
		ENSURE( f->coarsenLiquids == 0 );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		ENSURE( b2Fluid_Measure( fluidId, plainId, b2MakeBoxRegion( ( b2Pos ){ 6.0f, 0.0f }, ( b2Pos ){ 10.0f, 4.0f } ) ).count == count );

		b2Liquid_SetDef( plainId, &water );
		b2Liquid_SpawnCircle( plainId, ( b2Pos ){ 8.0f, 6.0f }, 0.5f, b2Vec2_zero );
		ENSURE( f->coarsenLiquids == 1u << slot );
		b2Liquid_SetDef( plainId, &plain );
		ENSURE( f->coarsenLiquids == 0 );
		b2DestroyWorld( worldId );
	}

	// A box coarsens before its first step as other shapes do, at any substep: here 1 a step
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	int boxed = b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.5f, 0.0f }, ( b2Pos ){ 1.5f, 6.0f }, b2Vec2_zero );
	ENSURE( boxed == b2Fluid_GetParticleCount( fluidId ) );
	b2World_Step( worldId, 1.0f / 60.0f, 1 );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) < boxed / 2 );
	b2DestroyWorld( worldId );
	return 0;
}

// The fluid allocates through Box2D, so its memory is in b2GetByteCount, and all of it goes with the fluid or the world.
// Room for 500 particles that grows, with springs, a sensor, a body in the liquid and events, touches every
// array the fluid has.
static int FluidMemory( void )
{
	size_t start = b2GetByteCount();
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2World* world = b2GetWorldFromId( worldId );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 4.0f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2Polygon wall = b2MakeOffsetBox( 0.5f, 3.0f, ( b2Vec2 ){ -4.5f, 2.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &wall );
	wall = b2MakeOffsetBox( 0.5f, 3.0f, ( b2Vec2 ){ 4.5f, 2.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &wall );
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Polygon sensorBox = b2MakeOffsetBox( 1.0f, 0.3f, ( b2Vec2 ){ 2.0f, 0.4f }, b2Rot_identity );
	b2ShapeId sensorId = b2CreatePolygonShape( groundId, &sensorDef, &sensorBox );
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = ( b2Pos ){ -2.0f, 1.4f };
	b2BodyId crateId = b2CreateBody( worldId, &bodyDef );
	shapeDef.density = 0.5f;
	b2Polygon crate = b2MakeBox( 0.3f, 0.3f );
	b2CreatePolygonShape( crateId, &shapeDef, &crate );

	// Steps first, so the world's own arrays have grown before the fluid comes
	for ( int i = 0; i < 10; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	size_t worldOnly = b2GetByteCount();
	ENSURE( worldOnly > start );
	int arenaBefore = b2GetStackCapacity( &world->stack );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 500;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 4.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2LiquidDef jelly = b2MakeJellyDef();
	b2LiquidId jellyId = b2CreateLiquid( fluidId, &jelly );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -3.9f, 0.0f }, ( b2Pos ){ 3.9f, 1.2f }, b2Vec2_zero );
	b2Liquid_SpawnCircle( jellyId, ( b2Pos ){ 2.0f, 2.5f }, 0.4f, b2Vec2_zero );
	b2EmitterDef emitterDef = b2DefaultEmitterDef();
	emitterDef.point1 = ( b2Pos ){ 0.0f, 3.0f };
	emitterDef.point2 = ( b2Pos ){ 0.5f, 3.0f };
	emitterDef.velocity = ( b2Vec2 ){ 0.0f, -2.0f };
	b2CreateEmitter( waterId, &emitterDef );
	ENSURE( b2Fluid_GetCapacity( fluidId ) > def.capacity );

	int bodyBegins = 0;
	for ( int i = 0; i < 10; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		bodyBegins += b2Fluid_GetEvents( fluidId ).bodyBeginCount;
	}
	ENSURE( bodyBegins > 0 );
	ENSURE( b2Shape_GetLiquidArea( sensorId, waterId ) > 0.0f );
	// The fluid's scratch comes from the world's arena and is all given back, also what b2FinishFluid takes after
	// b2EndStep checks the arena is empty
	ENSURE( b2GetStackAllocation( &world->stack ) == 0 );

	// Each particle of room takes 360 bytes with adaptive sizes and springs, as b2FluidDef::maxCapacity says, and with
	// the pairs, springs and grids a step makes, 720 here
	size_t withFluid = b2GetByteCount();
	ENSURE( withFluid - worldOnly > (size_t)b2Fluid_GetCapacity( fluidId ) * 650 );

	// The arena keeps the room the fluid's scratch made it grow to until the world goes, as it does for Box2D's own
	b2DestroyFluid( fluidId );
	ENSURE( b2GetStackAllocation( &world->stack ) == 0 );
	ENSURE( b2GetByteCount() == worldOnly + (size_t)( b2GetStackCapacity( &world->stack ) - arenaBefore ) );

	// A fluid the world destroys goes with it
	fluidId = b2CreateFluid( worldId, &def );
	waterId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -3.9f, 0.0f }, ( b2Pos ){ 3.9f, 1.2f }, b2Vec2_zero );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2GetByteCount() > worldOnly );
	b2DestroyWorld( worldId );
	ENSURE( b2GetByteCount() == start );
	return 0;
}

// A liquid made adaptive after it has moved, in a fluid that starts with room for 64 and grows, moves the same as in a
// fluid with room for everything from the start. The fields only adaptive sizes use are made at that point.
static void RunLateAdaptive( int capacity, b2FluidParticles* out, int* count, size_t* adaptiveBytes )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 3.0f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	b2Polygon wall = b2MakeOffsetBox( 0.5f, 3.0f, ( b2Vec2 ){ -3.5f, 2.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &wall );
	wall = b2MakeOffsetBox( 0.5f, 3.0f, ( b2Vec2 ){ 3.5f, 2.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &wall );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = capacity;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -2.9f, 0.0f }, ( b2Pos ){ -1.0f, 1.0f }, b2Vec2_zero );
	for ( int i = 0; i < 5; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}

	size_t before = b2GetByteCount();
	water.tuning.adaptiveRatio = 4.0f;
	water.tuning.adaptiveSpeed = 3.0f;
	b2Liquid_SetDef( waterId, &water );
	*adaptiveBytes = ( b2GetByteCount() - before ) / ( (size_t)b2Fluid_GetCapacity( fluidId ) + 1 );
	for ( int i = 0; i < 5; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ 0.5f, 1.0f }, ( b2Pos ){ 2.0f, 2.0f }, b2Vec2_zero );
	for ( int i = 0; i < 10; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}

	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	*count = particles.count;
	size_t posBytes = (size_t)particles.count * sizeof( b2Pos ), floatBytes = (size_t)particles.count * sizeof( float );
	b2Pos* positions = malloc( posBytes );
	float* sizes = malloc( floatBytes );
	memcpy( positions, particles.positions, posBytes );
	memcpy( sizes, particles.sizes, floatBytes );
	out->positions = positions;
	out->sizes = sizes;
	b2DestroyWorld( worldId );
}

static int FluidLateAdaptive( void )
{
	b2FluidParticles small = { 0 }, large = { 0 };
	int smallCount, largeCount;
	size_t smallBytes, largeBytes;
	RunLateAdaptive( 64, &small, &smallCount, &smallBytes );
	RunLateAdaptive( 4000, &large, &largeCount, &largeBytes );
	ENSURE( smallCount == largeCount );
	ENSURE( memcmp( small.positions, large.positions, (size_t)smallCount * sizeof( b2Pos ) ) == 0 );
	ENSURE( memcmp( small.sizes, large.sizes, (size_t)smallCount * sizeof( float ) ) == 0 );

	// Eight adaptive fields of 26 bytes a particle, with depth sorted, 4 more, and speed memory, sorted, of 8
	ENSURE( smallBytes == 38 && largeBytes == 38 );
	free( (void*)small.positions );
	free( (void*)small.sizes );
	free( (void*)large.positions );
	free( (void*)large.sizes );
	return 0;
}

// Liquid thrown at the solver's speed limit at a box thinner than a particle spacing, with two substeps, stays in front
// of it. Without the path test against the box's faces, some particles landed past its middle and were pushed out
// behind it.
static int FluidThinWall( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId wallId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon box = b2MakeOffsetBox( 0.01f, 30.0f, b2Vec2_zero, b2Rot_identity );
	b2CreatePolygonShape( wallId, &shapeDef, &box );

	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	int count = b2Liquid_SpawnCircle( waterId, ( b2Pos ){ -1.0f, 0.0f }, 0.5f, ( b2Vec2 ){ 15.0f, 0.0f } );
	ENSURE( count > 100 );
	for ( int i = 0; i < 30; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 2 );
	}

	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < particles.count; ++i )
	{
		ENSURE( particles.positions[i].x < 0.0f );
	}
	b2DestroyWorld( worldId );
	return 0;
}

// The state hash covers what moves the liquid, not its ids. A liquid's id generation comes from the world slot, which
// keeps counting across worlds so a stale id never fits, so the same world built twice in one slot once hashed apart.
static uint64_t BuildPoolHash( b2WorldId* worldId, b2LiquidId* liquidId )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	*worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( *worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 5.0f, 0.5f, ( b2Vec2 ){ 0.0f, -0.5f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );

	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( *worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	*liquidId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SpawnCircle( *liquidId, ( b2Pos ){ 0.0f, 1.0f }, 0.5f, b2Vec2_zero );
	for ( int i = 0; i < 20; ++i )
	{
		b2World_Step( *worldId, 1.0f / 60.0f, 4 );
	}
	return b2World_GetStateHash( *worldId );
}

static int FluidHashAcrossWorlds( void )
{
	b2WorldId firstWorld, secondWorld;
	b2LiquidId firstLiquid, secondLiquid;
	uint64_t first = BuildPoolHash( &firstWorld, &firstLiquid );
	b2DestroyWorld( firstWorld );
	uint64_t second = BuildPoolHash( &secondWorld, &secondLiquid );
	b2DestroyWorld( secondWorld );

	ENSURE( secondWorld.index1 == firstWorld.index1 );
	ENSURE( secondLiquid.generation != firstLiquid.generation );
	ENSURE( second == first );
	return 0;
}

// A drop far from the rest of the liquid neither makes the grid's cells larger nor misses the floor under it. The 3 km
// between them is cut out of the grid's y axis, which then has a stretch for each. Shapes are gathered around the pool
// and around the drop, so a wall reaching both is taken once and the boxes in between not at all.
static int FluidFarStray( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon box = b2MakeOffsetBox( 1.5f, 0.25f, ( b2Vec2 ){ 0.0f, -0.25f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );
	box = b2MakeOffsetBox( 0.25f, 1.5f, ( b2Vec2 ){ -1.25f, 1.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );
	box = b2MakeOffsetBox( 0.25f, 1.5f, ( b2Vec2 ){ 1.25f, 1.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );
	float floorTop = -3000.0f;
	box = b2MakeOffsetBox( 0.5f, 0.25f, ( b2Vec2 ){ 0.9f, floorTop - 0.25f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );
	box = b2MakeOffsetBox( 0.05f, 1501.0f, ( b2Vec2 ){ 2.0f, -1500.0f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );
	for ( int i = 0; i < 10; ++i )
	{
		box = b2MakeOffsetBox( 0.5f, 0.5f, ( b2Vec2 ){ 0.0f, -1000.0f - 100.0f * (float)i }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &box );
	}

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 2000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	ENSURE( b2Liquid_SpawnBox( waterId, ( b2Pos ){ -0.95f, 0.05f }, ( b2Pos ){ 0.95f, 1.0f }, b2Vec2_zero ) > 0 );
	ENSURE( b2Liquid_SpawnCircle( waterId, ( b2Pos ){ 0.9f, floorTop + 0.1f }, 0.02f, b2Vec2_zero ) == 1 );

	for ( int i = 0; i < 30; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}

	const b2fFluid* f = b2GetWorld( worldId.index1 - 1 )->fluid;
	ENSURE( f->grid.cut && f->grid.bulkOnly == false );
	ENSURE( f->grid.cell == f->cellSize );
	ENSURE( f->grid.ax.stretches.count == 1 && f->grid.ay.stretches.count == 2 );
	ENSURE( f->shapes.count == 5 );

	int far = 0;
	for ( int i = 0; i < f->count; ++i )
	{
		if ( f->pos[i].y < -1000.0f )
		{
			far += 1;
			ENSURE( f->pos[i].y > floorTop - 0.01f && f->pos[i].y < floorTop + 0.1f );
		}
	}
	ENSURE( far == 1 );

	b2DestroyWorld( worldId );
	return 0;
}

// Everything a fluid gives of its particles and springs, to spawn them again
static b2ParticleSpawnDef SavedParticles( b2FluidId fluidId )
{
	b2FluidParticles p = b2Fluid_GetParticles( fluidId );
	b2FluidSprings s = b2Fluid_GetSprings( fluidId );
	b2ParticleSpawnDef def = b2DefaultParticleSpawnDef();
	def.count = p.count;
	def.positions = p.positions;
	def.velocitiesX = p.velocitiesX;
	def.velocitiesY = p.velocitiesY;
	def.sizes = p.sizes;
	def.ids = p.ids;
	def.springsFormed = p.springsFormed;
	def.shearStresses = p.shearStresses;
	def.springs = s.springs;
	def.springCount = s.count;
	return def;
}

// Particles read out and put in again in another world, between two boxes of the same liquid that wait for their sizes:
// the start of the step grades the boxes and leaves the array's particles as they came, and so does a world made from a
// snapshot taken while they wait. The fluid's own arrays can be passed as well, and a full fluid takes the first ones.
static int FluidSpawnParticles( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 1;
	b2LiquidDef water = b2DefaultLiquidDef();
	b2WorldId firstId = b2CreateWorld( &worldDef );
	b2FluidId firstFluidId = b2CreateFluid( firstId, &def );
	b2LiquidId firstWaterId = b2CreateLiquid( firstFluidId, &water );
	b2Liquid_SpawnCircle( firstWaterId, ( b2Pos ){ 0.0f, 0.0f }, 1.0f, ( b2Vec2 ){ 0.5f, 0.25f } );
	b2World_Step( firstId, 1.0f / 60.0f, 4 );
	b2FluidParticles saved = b2Fluid_GetParticles( firstFluidId );
	int count = saved.count;

	b2WorldId worldId = b2CreateWorld( &worldDef );
	def.maxCapacity = 20000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	int left = b2Liquid_SpawnBox( waterId, ( b2Pos ){ -4.0f, -1.0f }, ( b2Pos ){ -2.0f, 1.0f }, b2Vec2_zero );
	b2ParticleSpawnDef given = SavedParticles( firstFluidId );
	ENSURE( b2Liquid_SpawnParticles( waterId, &given ) == count );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ 2.0f, -1.0f }, ( b2Pos ){ 4.0f, 1.0f }, b2Vec2_zero );

	int size = b2World_GetSnapshot( worldId, NULL, 0 );
	uint8_t* image = malloc( (size_t)size );
	b2World_GetSnapshot( worldId, image, size );
	b2WorldId copyId = b2CreateWorldFromSnapshot( image, size, 1 );
	free( image );

	b2fFluid* fluids[2] = { b2fGetFluid( fluidId ), b2GetWorldFromId( copyId )->fluid };
	for ( int w = 0; w < 2; ++w )
	{
		b2fFluid* f = fluids[w];
		int before = f->count, found = 0;
		b2fCoarsenSpawned( f, NULL, 1.0f / 240.0f );
		ENSURE( f->count - count < ( before - count ) / 2 );
		for ( int i = 0; i < f->count; ++i )
		{
			int k = f->id[i] - left;
			if ( 0 <= k && k < count )
			{
				ENSURE( f->pos[i].x == saved.positions[k].x && f->pos[i].y == saved.positions[k].y );
				ENSURE( f->vx[i] == saved.velocitiesX[k] && f->vy[i] == saved.velocitiesY[k] );
				ENSURE( f->size[i] == saved.sizes[k] );
				found += 1;
			}
		}
		ENSURE( found == count );
	}
	ENSURE( b2HashWorldStateDeep( b2GetWorldFromId( worldId ) ) == b2HashWorldStateDeep( b2GetWorldFromId( copyId ) ) );
	b2DestroyWorld( copyId );
	b2DestroyWorld( firstId );

	// Its own arrays, which move as the fluid grows, until it is full
	int total = b2Fluid_GetParticleCount( fluidId );
	while ( total < def.maxCapacity )
	{
		b2FluidParticles own = b2Fluid_GetParticles( fluidId );
		b2Pos last = own.positions[def.maxCapacity - total < total ? def.maxCapacity - total - 1 : total - 1];
		given = SavedParticles( fluidId );
		int added = b2Liquid_SpawnParticles( waterId, &given );
		ENSURE( added == b2MinInt( total, def.maxCapacity - total ) );
		total += added;
		own = b2Fluid_GetParticles( fluidId );
		ENSURE( own.count == total && own.positions[total - 1].x == last.x && own.positions[total - 1].y == last.y );
	}
	b2DestroyWorld( worldId );
	return 0;
}

// Liquid already stepped that is given springs forms them all, as after a spawn, in a fluid whose other liquid has
// springs and in one with none. The liquid spreads a little while it has none, so not quite as many form.
static int FluidSpringsSwitchedOn( void )
{
	for ( int other = 0; other < 2; ++other )
	{
		b2WorldDef worldDef = b2DefaultWorldDef();
		worldDef.gravity = b2Vec2_zero;
		b2WorldId worldId = b2CreateWorld( &worldDef );
		b2FluidDef def = b2DefaultFluidDef();
		b2FluidId fluidId = b2CreateFluid( worldId, &def );
		b2LiquidDef jelly = b2MakeJellyDef(), loose = jelly;
		loose.springStiffness = 0.0f;
		b2LiquidId liquidId = b2CreateLiquid( fluidId, &jelly ), otherId = b2CreateLiquid( fluidId, other ? &jelly : &loose );
		b2Liquid_SpawnBox( liquidId, ( b2Pos ){ -0.5f, -0.5f }, ( b2Pos ){ 0.5f, 0.5f }, b2Vec2_zero );
		b2Liquid_SpawnBox( otherId, ( b2Pos ){ 2.5f, -0.5f }, ( b2Pos ){ 3.5f, 0.5f }, b2Vec2_zero );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		int before = b2Fluid_GetSprings( fluidId ).count;
		ENSURE( before > 0 );

		b2Liquid_SetDef( liquidId, &loose );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		int without = b2Fluid_GetSprings( fluidId ).count;
		ENSURE( without == ( other ? before / 2 : 0 ) );

		b2Liquid_SetDef( liquidId, &jelly );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		int formed = b2Fluid_GetSprings( fluidId ).count - without, had = before - without;
		ENSURE( 4 * formed > 3 * had );
		b2DestroyWorld( worldId );
	}
	return 0;
}

// Jelly cut in two, read out with its springs, some of them to particles that went, and put in again in another world
// moves on bit for bit as it would have and stays cut, and a drop of it not yet stepped still forms its springs. The
// fluid's own arrays can be passed, springs too, and a full fluid makes none to a particle it had no room for.
static int FluidSpawnSprings( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2FluidDef def = b2DefaultFluidDef();
	b2LiquidDef jelly = b2MakeJellyDef();
	b2WorldId worlds[2];
	b2FluidId fluids[2];
	b2LiquidId liquids[2];
	for ( int w = 0; w < 2; ++w )
	{
		worlds[w] = b2CreateWorld( &worldDef );
		fluids[w] = b2CreateFluid( worlds[w], &def );
		liquids[w] = b2CreateLiquid( fluids[w], &jelly );
		def.capacity = 1;
		def.maxCapacity = 400;
	}
	b2Liquid_SpawnCircle( liquids[0], ( b2Pos ){ 0.0f, 0.0f }, 0.5f, ( b2Vec2 ){ 0.5f, 0.25f } );
	b2World_Step( worlds[0], 1.0f / 60.0f, 4 );
	b2FluidRegion slice = b2MakeBoxRegion( ( b2Pos ){ -0.05f, -1.0f }, ( b2Pos ){ 0.05f, 1.0f } );
	ENSURE( b2Fluid_Remove( fluids[0], liquids[0], slice, FLT_MAX ).count > 0 );
	b2Liquid_SpawnCircle( liquids[0], ( b2Pos ){ 0.0f, 2.0f }, 0.2f, b2Vec2_zero );

	b2ParticleSpawnDef given = SavedParticles( fluids[0] );
	b2FluidSprings saved = b2Fluid_GetSprings( fluids[0] );
	int count = given.count;
	ENSURE( b2Liquid_SpawnParticles( liquids[1], &given ) == count );
	ENSURE( 0 < b2Fluid_GetSprings( fluids[1] ).count && b2Fluid_GetSprings( fluids[1] ).count < saved.count );
	for ( int step = 0; step < 10; ++step )
	{
		b2World_Step( worlds[0], 1.0f / 60.0f, 4 );
		b2World_Step( worlds[1], 1.0f / 60.0f, 4 );
	}
	b2FluidParticles a = b2Fluid_GetParticles( fluids[0] ), b = b2Fluid_GetParticles( fluids[1] );
	ENSURE( a.count == count && b.count == count );
	ENSURE( memcmp( a.positions, b.positions, (size_t)count * sizeof( b2Pos ) ) == 0 );
	saved = b2Fluid_GetSprings( fluids[1] );
	ENSURE( saved.count == b2Fluid_GetSprings( fluids[0] ).count );

	// Its own arrays, both of which move, until it is full
	int total = count, springs = saved.count, newest = 0;
	for ( int i = 0; i < count; ++i )
	{
		newest = b2MaxInt( newest, b.ids[i] );
	}
	while ( total < def.maxCapacity )
	{
		given = SavedParticles( fluids[1] );
		int added = b2Liquid_SpawnParticles( liquids[1], &given );
		ENSURE( added == b2MinInt( total, def.maxCapacity - total ) );
		saved = b2Fluid_GetSprings( fluids[1] );
		ENSURE( added == total ? saved.count == 2 * springs : saved.count < 2 * springs );
		for ( int s = springs; s < saved.count; ++s )
		{
			ENSURE( newest < b2MinInt( saved.springs[s].idA, saved.springs[s].idB ) );
			ENSURE( b2MaxInt( saved.springs[s].idA, saved.springs[s].idB ) <= newest + added );
		}
		total += added;
		newest += added;
		springs = saved.count;
	}
	b2DestroyWorld( worlds[0] );
	b2DestroyWorld( worlds[1] );
	return 0;
}

// Defs are checked as Box2D checks its own: a value a field does not allow is logged, asserted and turned away, and a
// def that did not come from its b2Default or b2Make function fails an assert. The asserts are silenced and counted
// here, since only the log is there in every build.
static int rejectLogs, rejectAsserts;

static void CountRejectLog( const char* message )
{
	(void)message;
	rejectLogs += 1;
}

static int CountRejectAssert( const char* condition, const char* fileName, int lineNumber )
{
	(void)condition;
	(void)fileName;
	(void)lineNumber;
	rejectAsserts += 1;
	return 0;
}

#define FLUID_REJECTS( CALL )                                                                                                    \
	do                                                                                                                           \
	{                                                                                                                            \
		int logsBefore = rejectLogs;                                                                                             \
		CALL;                                                                                                                    \
		if ( rejectLogs != logsBefore + 1 )                                                                                      \
		{                                                                                                                        \
			printf( "not rejected: " #CALL "\n" );                                                                               \
			return 1;                                                                                                            \
		}                                                                                                                        \
	}                                                                                                                            \
	while ( false )

static int FluidInvalidDefs( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );

	rejectLogs = 0;
	rejectAsserts = 0;
	b2SetLogCallback( CountRejectLog );
	b2SetAssertCallback( CountRejectAssert );

	const float bad[] = { NAN, INFINITY, -1.0f };
	for ( int k = 0; k < 3; ++k )
	{
		b2FluidDef def = b2DefaultFluidDef();
		def.particleSpacing = bad[k];
		b2FluidId badId = b2_nullFluidId;
		FLUID_REJECTS( badId = b2CreateFluid( worldId, &def ) );
		ENSURE( B2_IS_NULL( badId ) );
	}
	b2FluidDef badFluid = b2DefaultFluidDef();
	badFluid.adaptiveFullBox = 0.0f;
	FLUID_REJECTS( b2CreateFluid( worldId, &badFluid ) );
	badFluid = b2DefaultFluidDef();
	badFluid.adaptiveSteps = 0;
	FLUID_REJECTS( b2CreateFluid( worldId, &badFluid ) );
	badFluid = b2DefaultFluidDef();
	badFluid.searchSubSteps = 0;
	FLUID_REJECTS( b2CreateFluid( worldId, &badFluid ) );
	badFluid = b2DefaultFluidDef();
	badFluid.capacity = -1;
	FLUID_REJECTS( b2CreateFluid( worldId, &badFluid ) );
	ENSURE( rejectLogs == 7 );

	b2FluidDef def = b2DefaultFluidDef();
	def.capacity = 1000;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	ENSURE( b2Fluid_IsValid( fluidId ) );

	// Every preset is a valid def
	b2LiquidDef presets[] = { b2DefaultLiquidDef(), b2MakeOilDef(),	  b2MakeHoneyDef(), b2MakeMercuryDef(),
							  b2MakeSlimeDef(),		b2MakeJellyDef(), b2MakeDoughDef(), b2MakeSandDef() };
	for ( int k = 0; k < 8; ++k )
	{
		b2LiquidId presetId = b2CreateLiquid( fluidId, presets + k );
		ENSURE( b2Liquid_IsValid( presetId ) );
		b2DestroyLiquid( presetId );
	}
	ENSURE( rejectLogs == 7 );

	b2LiquidDef badLiquid[12];
	for ( int k = 0; k < 12; ++k )
	{
		badLiquid[k] = b2DefaultLiquidDef();
	}
	badLiquid[0].density = 0.0f;
	badLiquid[1].damping = -1.0f;
	badLiquid[2].friction = 1.5f;
	badLiquid[3].cohesion = NAN;
	badLiquid[4].gravityScale = INFINITY;
	badLiquid[5].springStiffness = -1.0f;
	badLiquid[6].tuning.tensilePressure = 2.0f;
	badLiquid[7].tuning.addedMass = -0.5f;
	badLiquid[8].tuning.adaptiveRatio = 0.5f;
	badLiquid[9].tuning.adaptiveTolerance = 1.0f;
	badLiquid[10].tuning.adaptiveLimit = 1.0f;
	badLiquid[11].tuning.stiffness = NAN;
	for ( int k = 0; k < 12; ++k )
	{
		b2LiquidId badId = b2_nullLiquidId;
		FLUID_REJECTS( badId = b2CreateLiquid( fluidId, badLiquid + k ) );
		ENSURE( B2_IS_NULL( badId ) );
	}
	ENSURE( b2Fluid_GetLiquidCount( fluidId ) == 0 );

	// A set call turns a bad def away and keeps the last good one
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2LiquidId oilId = b2CreateLiquid( fluidId, &presets[1] );
	FLUID_REJECTS( b2Liquid_SetDef( waterId, badLiquid + 0 ) );
	ENSURE( b2Liquid_GetDef( waterId ).density == water.density );
	b2Liquid_SetCohesionBetween( waterId, oilId, 0.03f );
	FLUID_REJECTS( b2Liquid_SetCohesionBetween( waterId, oilId, NAN ) );
	ENSURE( b2Liquid_GetCohesionBetween( oilId, waterId ) == 0.03f );
	ENSURE( b2Liquid_GetCohesionBetween( waterId, waterId ) == water.cohesion );
	FLUID_REJECTS( b2Fluid_SetAdaptiveDepth( fluidId, -1.0f ) );
	FLUID_REJECTS( b2Fluid_SetAdaptiveFullBox( fluidId, NAN ) );
	FLUID_REJECTS( b2Fluid_SetAdaptiveSteps( fluidId, 0 ) );
	FLUID_REJECTS( b2Fluid_SetSearchSubSteps( fluidId, 0 ) );
	FLUID_REJECTS( b2Fluid_SetMaxCapacity( fluidId, -1 ) );
	ENSURE( b2Fluid_GetAdaptiveDepth( fluidId ) == def.adaptiveDepth );
	ENSURE( b2Fluid_GetAdaptiveFullBox( fluidId ) == def.adaptiveFullBox );
	ENSURE( b2Fluid_GetAdaptiveSteps( fluidId ) == def.adaptiveSteps );
	ENSURE( b2Fluid_GetSearchSubSteps( fluidId ) == def.searchSubSteps );
	ENSURE( b2Fluid_GetMaxCapacity( fluidId ) == def.maxCapacity );

	// Shapes to fill, each bad in one way, for the spawns and their previews alike
	b2Pos corner = { 1.0f, 1.0f }, origin = { 0.0f, 0.0f }, badPos = { 0.0f, NAN };
	b2Vec2 still = b2Vec2_zero, badSpeed = { INFINITY, 0.0f };
	b2Polygon square = b2MakeSquare( 0.5f ), badSquares[4] = { square, square, square, square };
	badSquares[0].count = 0;
	badSquares[1].count = B2_MAX_POLYGON_VERTICES + 1;
	badSquares[2].radius = -0.1f;
	badSquares[3].vertices[2].x = NAN;
	FLUID_REJECTS( b2Liquid_SpawnBox( waterId, corner, origin, still ) );
	FLUID_REJECTS( b2Liquid_SpawnBox( waterId, origin, badPos, still ) );
	FLUID_REJECTS( b2Liquid_SpawnBox( waterId, origin, corner, badSpeed ) );
	FLUID_REJECTS( b2Liquid_PreviewBox( waterId, corner, origin, NULL, 0 ) );
	for ( int k = 0; k < 3; ++k )
	{
		FLUID_REJECTS( b2Liquid_SpawnCircle( waterId, origin, bad[k], still ) );
		FLUID_REJECTS( b2Liquid_SpawnCapsule( waterId, origin, corner, bad[k], still ) );
		FLUID_REJECTS( b2Liquid_PreviewCircle( waterId, origin, bad[k], NULL, 0 ) );
		FLUID_REJECTS( b2Liquid_PreviewCapsule( waterId, origin, corner, bad[k], NULL, 0 ) );
	}
	for ( int k = 0; k < 4; ++k )
	{
		FLUID_REJECTS( b2Liquid_SpawnPolygon( waterId, origin, b2Rot_identity, badSquares + k, still ) );
		FLUID_REJECTS( b2Liquid_PreviewPolygon( waterId, origin, b2Rot_identity, badSquares + k, NULL, 0 ) );
	}
	FLUID_REJECTS( b2Liquid_SpawnPolygon( waterId, origin, ( b2Rot ){ 0.0f, 0.0f }, &square, still ) );

	// Outlines: with a corner that is no number, flat, crossing between corners, crossing at a corner, and going round twice
	b2Pos badOutlines[5][6] = {
		{ { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 1.0f, NAN }, { 0.5f, 2.0f }, { 0.2f, 1.0f }, { 0.0f, 1.0f } },
		{ { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 2.0f, 0.0f }, { 3.0f, 0.0f }, { 2.0f, 0.0f }, { 1.0f, 0.0f } },
		{ { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 2.0f, 0.0f }, { 0.0f, 2.0f }, { 2.0f, 2.0f }, { 1.0f, 2.0f } },
		{ { 0.0f, 0.0f }, { 2.0f, 2.0f }, { 2.0f, 1.0f }, { 2.0f, 0.0f }, { 1.0f, 1.0f }, { 0.0f, 2.0f } },
		{ { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 0.0f, 1.0f }, { 0.0f, 0.0f }, { 2.0f, 0.0f }, { 0.0f, 2.0f } },
	};
	for ( int k = 0; k < 5; ++k )
	{
		ENSURE( b2IsValidOutline( badOutlines[k], 6 ) == false );
		FLUID_REJECTS( b2Liquid_SpawnOutline( waterId, badOutlines[k], 6, still ) );
		FLUID_REJECTS( b2Liquid_PreviewOutline( waterId, badOutlines[k], 6, NULL, 0 ) );
	}
	b2Pos triangle[3] = { { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 0.0f, 1.0f } };
	ENSURE( b2IsValidOutline( triangle, 3 ) && b2IsValidOutline( triangle, 2 ) == false && b2IsValidOutline( NULL, 3 ) == false );
	FLUID_REJECTS( b2Liquid_SpawnOutline( waterId, triangle, 2, still ) );
	FLUID_REJECTS( b2Liquid_SpawnOutline( waterId, triangle, 3, badSpeed ) );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == 0 );

	// Particles with one bad value among them add none, and neither do sizes the liquid cannot have
	b2Pos points[2] = { { 0.0f, 0.0f }, { 1.0f, 0.0f } }, badPoints[2] = { { 0.0f, 0.0f }, { 0.0f, NAN } };
	float badFloats[2] = { 0.0f, INFINITY }, spacing = def.particleSpacing;
	float badSizes[4][2] = { { spacing, 0.0f }, { spacing, 0.4f * spacing }, { spacing, 1.1f * water.tuning.adaptiveRatio * spacing }, { spacing, NAN } };
	b2ParticleSpawnDef good = b2DefaultParticleSpawnDef(), badSpawns[10];
	b2Vec2 badStresses[2] = { { 0.0f, 0.0f }, { NAN, 0.0f } };
	good.count = 2;
	good.positions = points;
	for ( int k = 0; k < 10; ++k )
	{
		badSpawns[k] = good;
	}
	badSpawns[9].shearStresses = badStresses;
	badSpawns[0].count = -1;
	badSpawns[1].positions = NULL;
	badSpawns[2].positions = badPoints;
	badSpawns[3].velocitiesX = badFloats;
	badSpawns[4].velocitiesY = badFloats;
	for ( int k = 0; k < 4; ++k )
	{
		badSpawns[5 + k].sizes = badSizes[k];
	}
	for ( int k = 0; k < 10; ++k )
	{
		FLUID_REJECTS( b2Liquid_SpawnParticles( waterId, badSpawns + k ) );
	}

	// Nor do bad springs: without ids, two particles of one id, a pair twice, a particle to itself, bad rest lengths,
	// and more at a particle than a fluid gives it
	b2Pos row[18] = { 0 };
	int ids[18], sameIds[18] = { 0 };
	b2FluidSpring star[17];
	for ( int i = 0; i < 18; ++i )
	{
		ids[i] = 50 - 3 * i;
	}
	for ( int i = 0; i < 17; ++i )
	{
		star[i] = ( b2FluidSpring ){ ids[i + 1], ids[0], spacing };
	}
	good.count = 18;
	good.positions = row;
	good.ids = ids;
	good.springs = star;
	good.springCount = 17;
	FLUID_REJECTS( b2Liquid_SpawnParticles( waterId, &good ) );
	good.springCount = 16;
	good.ids = NULL;
	FLUID_REJECTS( b2Liquid_SpawnParticles( waterId, &good ) );
	good.ids = sameIds;
	FLUID_REJECTS( b2Liquid_SpawnParticles( waterId, &good ) );
	good.ids = ids;
	b2FluidSpring badSprings[4] = {
		{ ids[0], ids[1], spacing },
		{ ids[5], ids[5], spacing },
		{ ids[5], ids[6], -spacing },
		{ ids[5], ids[6], NAN },
	};
	for ( int k = 0; k < 4; ++k )
	{
		b2FluidSpring was = star[15];
		star[15] = badSprings[k];
		FLUID_REJECTS( b2Liquid_SpawnParticles( waterId, &good ) );
		star[15] = was;
	}
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == 0 );

	// What a get call returns can be passed back
	b2LiquidDef got = b2Liquid_GetDef( waterId );
	got.damping = 2.0f;
	int logsBeforeGood = rejectLogs, assertsBefore = rejectAsserts;
	b2Liquid_SetDef( waterId, &got );
	ENSURE( rejectLogs == logsBeforeGood && rejectAsserts == assertsBefore );
	ENSURE( b2Liquid_GetDef( waterId ).damping == 2.0f );

	b2EmitterDef emitterDef = b2DefaultEmitterDef();
	emitterDef.point1 = ( b2Pos ){ NAN, 0.0f };
	b2EmitterId badEmitter = b2_nullEmitterId;
	FLUID_REJECTS( badEmitter = b2CreateEmitter( waterId, &emitterDef ) );
	ENSURE( B2_IS_NULL( badEmitter ) );
	emitterDef = b2DefaultEmitterDef();
	emitterDef.velocity = ( b2Vec2 ){ 0.0f, -1.0f };
	b2EmitterId emitterId = b2CreateEmitter( waterId, &emitterDef );
	ENSURE( b2Emitter_IsValid( emitterId ) );
	b2EmitterDef badVelocity = b2Emitter_GetDef( emitterId );
	badVelocity.velocity = ( b2Vec2 ){ 0.0f, INFINITY };
	FLUID_REJECTS( b2Emitter_SetDef( emitterId, &badVelocity ) );
	ENSURE( b2Emitter_GetDef( emitterId ).velocity.y == -1.0f );
	b2EmitterDef badSupply = b2Emitter_GetDef( emitterId );
	badSupply.supply = -1.0f;
	FLUID_REJECTS( b2Emitter_SetDef( emitterId, &badSupply ) );
	ENSURE( b2Emitter_GetDef( emitterId ).supply == FLT_MAX );
	b2FluidRegion place = b2MakeBoxRegion( ( b2Pos ){ -1.0f, -1.0f }, ( b2Pos ){ 1.0f, 1.0f } );
	FLUID_REJECTS( b2Fluid_Remove( fluidId, waterId, place, NAN ) );
	for ( int k = 0; k < 3; ++k )
	{
		b2FluidSurfaceDef badSurface = b2DefaultFluidSurfaceDef();
		badSurface.cellSize = bad[k];
		FLUID_REJECTS( b2Fluid_BuildSurface( fluidId, &badSurface ) );
		badSurface = b2DefaultFluidSurfaceDef();
		badSurface.cellsPerParticle = bad[k];
		FLUID_REJECTS( b2Fluid_BuildSurface( fluidId, &badSurface ) );
		badSurface = b2DefaultFluidSurfaceDef();
		badSurface.lastCellSize = bad[k];
		FLUID_REJECTS( b2Fluid_BuildSurface( fluidId, &badSurface ) );
		badSurface = b2DefaultFluidSurfaceDef();
		badSurface.threshold = bad[k];
		FLUID_REJECTS( b2Fluid_BuildSurface( fluidId, &badSurface ) );
		badSurface = b2DefaultFluidSurfaceDef();
		badSurface.view.upperBound.x = k < 2 ? bad[k] : -INFINITY;
		FLUID_REJECTS( b2Fluid_BuildSurface( fluidId, &badSurface ) );
		b2FluidDrawDef badDraw = b2DefaultFluidDrawDef();
		badDraw.fullSpeed = bad[k];
		b2FluidDrawParticle drawn;
		FLUID_REJECTS( b2Fluid_GetDrawParticles( fluidId, &badDraw, &drawn, 1 ) );
		badDraw = b2DefaultFluidDrawDef();
		badDraw.liquidCount = 1;
		FLUID_REJECTS( b2Fluid_GetDrawParticles( fluidId, &badDraw, &drawn, 1 ) );
	}

	// A def that skipped its default function fails the cookie assert, where asserts are built in
#if !defined( NDEBUG ) || defined( B2_ENABLE_ASSERT )
	assertsBefore = rejectAsserts;
	b2LiquidDef zeroed = water;
	zeroed.internalValue = 0;
	b2Liquid_SetDef( waterId, &zeroed );
	ENSURE( rejectAsserts == assertsBefore + 1 );
#endif

	// Calls that change the fluid are turned away while the world steps, as from one of its callbacks
	b2FluidDef fluidBefore = b2DefaultFluidDef();
	b2EmitterDef faster = b2Emitter_GetDef( emitterId );
	faster.velocity.y = -2.0f;
	b2World* world = b2GetWorldFromId( worldId );
	assertsBefore = rejectAsserts;
	world->locked = true;
	b2Fluid_SetAdaptiveDepth( fluidId, 0.5f * fluidBefore.adaptiveDepth );
	b2Fluid_SetAdaptiveFullBox( fluidId, 0.5f );
	b2Fluid_SetAdaptiveSteps( fluidId, 7 );
	b2Fluid_SetSearchSubSteps( fluidId, 7 );
	b2Fluid_SetMaxCapacity( fluidId, 123456 );
	b2Fluid_EnableSleep( fluidId, false );
	b2Liquid_SetCohesionBetween( waterId, oilId, 0.01f );
	b2Liquid_SetSoaking( waterId, oilId, 1.0f );
	b2Emitter_SetDef( emitterId, &faster );
	b2DestroyEmitter( emitterId );
	world->locked = false;
#if !defined( NDEBUG ) || defined( B2_ENABLE_ASSERT )
	ENSURE( rejectAsserts == assertsBefore + 10 );
#endif
	ENSURE( b2Fluid_GetAdaptiveDepth( fluidId ) == fluidBefore.adaptiveDepth );
	ENSURE( b2Fluid_GetAdaptiveFullBox( fluidId ) == fluidBefore.adaptiveFullBox );
	ENSURE( b2Fluid_GetAdaptiveSteps( fluidId ) == fluidBefore.adaptiveSteps );
	ENSURE( b2Fluid_GetSearchSubSteps( fluidId ) == fluidBefore.searchSubSteps );
	ENSURE( b2Fluid_GetMaxCapacity( fluidId ) == fluidBefore.maxCapacity );
	ENSURE( b2Fluid_IsSleepEnabled( fluidId ) );
	ENSURE( b2Liquid_GetCohesionBetween( waterId, oilId ) == 0.03f );
	ENSURE( b2Liquid_GetSoaking( waterId, oilId ) == 0.0f );
	ENSURE( b2Emitter_IsValid( emitterId ) && b2Emitter_GetDef( emitterId ).velocity.y == -1.0f );

	b2SetAssertCallback( TestAssertFcn );
	b2SetLogCallback( TestLogFcn );
	b2DestroyWorld( worldId );
	return 0;
}

// Each kind of region takes the same particles as the others where they describe the same place: a proxy and a shape
// for a rotated box, a circle and a capsule, and a box region and a box proxy. Particles are counted by hand too.
static int FluidRegions( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 1.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	int count = b2Liquid_SpawnBox( waterId, ( b2Pos ){ -2.0f, -2.0f }, ( b2Pos ){ 2.0f, 2.0f }, b2Vec2_zero );
	ENSURE( count > 1000 );

	b2BodyDef bodyDef = b2DefaultBodyDef();
	bodyDef.position = ( b2Pos ){ 0.3f, -0.2f };
	bodyDef.rotation = b2MakeRot( 0.6f );
	b2BodyId bodyId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Transform pose = { { 0.3f, -0.2f }, bodyDef.rotation };

	b2Polygon box = b2MakeOffsetBox( 0.7f, 0.4f, ( b2Vec2 ){ 0.2f, 0.1f }, b2MakeRot( 0.3f ) );
	b2ShapeId boxId = b2CreatePolygonShape( bodyId, &sensorDef, &box );
	b2Circle circle = { { -0.5f, 0.4f }, 0.55f };
	b2ShapeId circleId = b2CreateCircleShape( bodyId, &sensorDef, &circle );
	b2Capsule capsule = { { -1.0f, -0.8f }, { 0.9f, -0.5f }, 0.25f };
	b2ShapeId capsuleId = b2CreateCapsuleShape( bodyId, &sensorDef, &capsule );
	b2Segment segment = { { -1.0f, 0.0f }, { 1.0f, 0.0f } };
	b2ShapeId segmentId = b2CreateSegmentShape( bodyId, &sensorDef, &segment );

	b2Vec2 boxPoints[4];
	for ( int k = 0; k < 4; ++k )
	{
		boxPoints[k] = b2TransformPoint( pose, box.vertices[k] );
	}
	b2ShapeProxy proxies[3] = {
		b2MakeProxy( boxPoints, 4, 0.0f ),
		b2MakeOffsetProxy( &circle.center, 1, pose.p, pose.q, circle.radius ),
		b2MakeOffsetProxy( &capsule.center1, 2, pose.p, pose.q, capsule.radius ),
	};
	b2ShapeId shapes[3] = { boxId, circleId, capsuleId };
	for ( int k = 0; k < 3; ++k )
	{
		int byShape = b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeShapeRegion( shapes[k] ) ).count;
		int byProxy = b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeProxyRegion( b2Pos_zero, proxies + k ) ).count;
		ENSURE( byShape > 50 );
		// A particle exactly on an edge can fall either way between two tests that round differently
		ENSURE( abs( byShape - byProxy ) <= 1 );
	}
	ENSURE( b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeShapeRegion( segmentId ) ).count == 0 );

	// The proxy's points are relative to its origin, which may be far from them
	b2ShapeProxy local = b2MakeProxy( &circle.center, 1, circle.radius );
	b2Pos center = bodyDef.position;
	b2ShapeProxy moved = b2MakeOffsetProxy( &local.points[0], 1, b2Vec2_zero, pose.q, circle.radius );
	ENSURE( abs( b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeProxyRegion( center, &moved ) ).count -
				 b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeShapeRegion( circleId ) ).count ) <= 1 );

	// A box region against a four-point proxy of the same box, and against a count by hand
	b2Vec2 corners[4] = { { -0.61f, -0.33f }, { 0.77f, -0.33f }, { 0.77f, 0.91f }, { -0.61f, 0.91f } };
	b2ShapeProxy boxProxy = b2MakeProxy( corners, 4, 0.0f );
	int inBox = 0;
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	for ( int i = 0; i < particles.count; ++i )
	{
		b2Pos p = particles.positions[i];
		inBox += corners[0].x <= p.x && p.x <= corners[2].x && corners[0].y <= p.y && p.y <= corners[2].y ? 1 : 0;
	}
	b2FluidRegion boxRegion = b2MakeBoxRegion( ( b2Pos ){ corners[0].x, corners[0].y }, ( b2Pos ){ corners[2].x, corners[2].y } );
	ENSURE( b2Fluid_Measure( fluidId, b2_nullLiquidId, boxRegion ).count == inBox );
	ENSURE( abs( b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeProxyRegion( b2Pos_zero, &boxProxy ) ).count - inBox ) <= 1 );

	// Points on a line make the capsule between the two furthest apart
	b2Vec2 line[3] = { { -1.0f, 0.2f }, { 1.0f, 0.2f }, { 0.1f, 0.2f } };
	b2ShapeProxy lineProxy = b2MakeProxy( line, 3, 0.3f );
	b2ShapeProxy twoProxy = b2MakeProxy( line, 2, 0.3f );
	ENSURE( b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeProxyRegion( b2Pos_zero, &lineProxy ) ).count ==
			b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeProxyRegion( b2Pos_zero, &twoProxy ) ).count );

	// Every action takes the region the same way: push, blend, then remove what the proxy holds
	b2FluidRegion circleRegion = b2MakeProxyRegion( b2Pos_zero, proxies + 1 );
	int inCircle = b2Fluid_Measure( fluidId, b2_nullLiquidId, circleRegion ).count;
	ENSURE( b2Fluid_AddVelocity( fluidId, b2_nullLiquidId, circleRegion, ( b2Vec2 ){ 1.0f, 0.0f } ) == inCircle );
	ENSURE( b2Fluid_BlendVelocity( fluidId, waterId, circleRegion, b2Vec2_zero, 1.0f ) == inCircle );
	ENSURE( b2Fluid_Remove( fluidId, waterId, circleRegion, 0.0f ).count == 0 );
	ENSURE( b2Fluid_Remove( fluidId, waterId, circleRegion, -1.0f ).count == 0 );
	ENSURE( b2Fluid_Remove( fluidId, b2_nullLiquidId, circleRegion, FLT_MAX ).count == inCircle );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == count - inCircle );
	ENSURE( b2Fluid_Measure( fluidId, waterId, circleRegion ).count == 0 );

	b2DestroyWorld( worldId );
	return 0;
}

// Two drops asleep far apart: a drain that takes nothing, as a full pump's, wakes neither, and one that takes a drop does
// not wake the other in the same region
static int FluidIdleDrain( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2Pos positions[2] = { { -2.0f, 0.0f }, { 2.0f, 0.0f } };
	b2ParticleSpawnDef two = b2DefaultParticleSpawnDef();
	two.count = 2;
	two.positions = positions;
	ENSURE( b2Liquid_SpawnParticles( waterId, &two ) == 2 );
	for ( int step = 0; step < 60; ++step )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2FluidRegion everywhere = b2MakeBoxRegion( ( b2Pos ){ -5.0f, -5.0f }, ( b2Pos ){ 5.0f, 5.0f } );
	ENSURE( b2Fluid_Remove( fluidId, waterId, everywhere, 0.0f ).count == 0 );
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	ENSURE( particles.count == 2 && particles.asleep[0] != 0 && particles.asleep[1] != 0 );
	ENSURE( b2Fluid_Remove( fluidId, waterId, everywhere, 1.5f * 0.8660254f * def.particleSpacing * def.particleSpacing ).count == 1 );
	particles = b2Fluid_GetParticles( fluidId );
	ENSURE( particles.count == 1 && particles.asleep[0] != 0 );
	b2DestroyWorld( worldId );
	return 0;
}

// Liquid taken and poured by area: a capped removal among mixed sizes, an emitter that stops, and a pump made of both
static int FluidPump( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	b2FluidRegion everywhere = b2MakeBoxRegion( ( b2Pos ){ -50.0f, -50.0f }, ( b2Pos ){ 50.0f, 50.0f } );
	float fine = 0.8660254f * def.particleSpacing * def.particleSpacing;

	// Room for two fine particles, but the second in line is coarse: it stops there, and does not skip to the third
	b2Pos positions[3] = { { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 2.0f, 0.0f } };
	float sizes[3] = { def.particleSpacing, 3.0f * def.particleSpacing, def.particleSpacing };
	b2ParticleSpawnDef three = b2DefaultParticleSpawnDef();
	three.count = 3;
	three.positions = positions;
	three.sizes = sizes;
	ENSURE( b2Liquid_SpawnParticles( waterId, &three ) == 3 );
	ENSURE( b2Fluid_Remove( fluidId, waterId, everywhere, 2.5f * fine ).count == 1 );
	ENSURE( b2Fluid_Remove( fluidId, waterId, everywhere, 2.5f * fine ).count == 0 );
	// What was measured is enough to take it all
	b2FluidAmount left = b2Fluid_Measure( fluidId, waterId, everywhere );
	b2FluidAmount taken = b2Fluid_Remove( fluidId, waterId, everywhere, left.area );
	ENSURE( left.count == 2 && taken.count == 2 && taken.area == left.area && taken.mass == left.mass );

	// An emitter pours its area, short by less than a particle
	float pour = 0.3f;
	b2EmitterDef outlet = b2DefaultEmitterDef();
	outlet.point1 = ( b2Pos ){ -0.25f, 0.0f };
	outlet.point2 = ( b2Pos ){ 0.25f, 0.0f };
	outlet.velocity = ( b2Vec2 ){ 0.0f, -2.0f };
	outlet.supply = pour;
	b2EmitterId outletId = b2CreateEmitter( waterId, &outlet );
	for ( int i = 0; i < 40; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	float poured = b2Fluid_Measure( fluidId, waterId, everywhere ).area;
	outlet = b2Emitter_GetDef( outletId );
	ENSURE( 0.0f <= outlet.supply && outlet.supply < fine );
	ENSURE( fabsf( poured + outlet.supply - pour ) < 1e-4f );

	// A pump keeps the liquid between what is out and what is in its pipe, here one too small to fill every row
	for ( int i = 0; i < 120; ++i )
	{
		outlet = b2Emitter_GetDef( outletId );
		outlet.supply += b2Fluid_Remove( fluidId, waterId, everywhere, 3.5f * fine - outlet.supply ).area;
		ENSURE( outlet.supply <= 3.5f * fine );
		b2Emitter_SetDef( outletId, &outlet );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	int newest = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		newest = particles.ids[i] > newest ? particles.ids[i] : newest;
	}
	ENSURE( newest > 100 );
	outlet = b2Emitter_GetDef( outletId );
	ENSURE( fabsf( b2Fluid_Measure( fluidId, waterId, everywhere ).area + outlet.supply - pour ) < 1e-4f );

	b2DestroyWorld( worldId );
	return 0;
}

// Runs two emitters whose mouths are from (-0.25, 0) to (0.25, 0) and whose liquid leaves at (0, -2), for 30 steps
// without gravity, each with its own liquid: one fixed in the world, and one on a kinematic body moving at 3 m/s along
// x. Gives how many particles each made.
static void CountEmitted( int* fixedCount, int* ridingCount )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId fixedId = b2CreateLiquid( fluidId, &water );
	b2LiquidId ridingId = b2CreateLiquid( fluidId, &water );
	b2EmitterDef emitterDef = b2DefaultEmitterDef();
	emitterDef.point1 = ( b2Pos ){ -0.25f, 0.0f };
	emitterDef.point2 = ( b2Pos ){ 0.25f, 0.0f };
	emitterDef.velocity = ( b2Vec2 ){ 0.0f, -2.0f };
	b2CreateEmitter( fixedId, &emitterDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	bodyDef.type = b2_kinematicBody;
	bodyDef.position = ( b2Pos ){ -2.0f, 5.0f };
	bodyDef.linearVelocity = ( b2Vec2 ){ 3.0f, 0.0f };
	emitterDef.bodyId = b2CreateBody( worldId, &bodyDef );
	b2CreateEmitter( ridingId, &emitterDef );
	for ( int i = 0; i < 30; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2FluidRegion everywhere = b2MakeBoxRegion( ( b2Pos ){ -20.0f, -20.0f }, ( b2Pos ){ 20.0f, 20.0f } );
	*fixedCount = b2Fluid_Measure( fluidId, fixedId, everywhere ).count;
	*ridingCount = b2Fluid_Measure( fluidId, ridingId, everywhere ).count;
	b2DestroyWorld( worldId );
}

// An emitter on a body: its mouth and velocity in the body's frame, the body's velocity added, and gone with the body
static int FluidEmitterOnBody( void )
{
	// The rows follow the liquid's speed across the mouth, so a mouth moving along itself emits as a fixed one does
	int fixedCount, ridingCount;
	CountEmitted( &fixedCount, &ridingCount );
	ENSURE( fixedCount > 50 );
	ENSURE( ridingCount == fixedCount );

	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );

	// A sprinkler arm turned a quarter turn and spinning at 4 rad/s. Its mouth is 1 out along the arm's x and squirts
	// out along it at 2 m/s, so in the world the mouth is 1 above the hub and the liquid leaves up at 2 m/s plus the
	// arm's 4 m/s to the left there.
	b2BodyDef bodyDef = b2DefaultBodyDef();
	bodyDef.type = b2_kinematicBody;
	bodyDef.position = ( b2Pos ){ 3.0f, 2.0f };
	bodyDef.rotation = b2MakeRot( 0.5f * B2_PI );
	bodyDef.angularVelocity = 4.0f;
	b2BodyId armId = b2CreateBody( worldId, &bodyDef );
	b2EmitterDef emitterDef = b2DefaultEmitterDef();
	emitterDef.bodyId = armId;
	emitterDef.point1 = ( b2Pos ){ 1.0f, -0.1f };
	emitterDef.point2 = ( b2Pos ){ 1.0f, 0.1f };
	emitterDef.velocity = ( b2Vec2 ){ 2.0f, 0.0f };
	b2EmitterId emitterId = b2CreateEmitter( waterId, &emitterDef );
	ENSURE( b2Emitter_IsValid( emitterId ) );
	ENSURE( B2_ID_EQUALS( b2Emitter_GetDef( emitterId ).bodyId, armId ) );

	// The first rows, read on the step they come out, against where the arm was at its start. The mouth takes a few steps
	// to owe its first row.
	b2WorldTransform t = b2Body_GetTransform( armId );
	b2FluidParticles particles = { 0 };
	for ( int i = 0; i < 6 && particles.count == 0; ++i )
	{
		t = b2Body_GetTransform( armId );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		particles = b2Fluid_GetParticles( fluidId );
	}
	ENSURE( particles.count > 0 );
	b2Vec2 mouthCentre = b2ToVec2( b2TransformWorldPoint( t, ( b2Vec2 ){ 1.0f, 0.0f } ) );
	b2Vec2 arm = b2Sub( mouthCentre, ( b2Vec2 ){ 3.0f, 2.0f } );
	b2Vec2 expectedVelocity = b2Add( b2RotateVector( t.q, ( b2Vec2 ){ 2.0f, 0.0f } ), b2CrossSV( 4.0f, arm ) );
	b2Vec2 meanPosition = b2Vec2_zero, meanVelocity = b2Vec2_zero;
	for ( int i = 0; i < particles.count; ++i )
	{
		meanPosition = b2Add( meanPosition, b2ToVec2( particles.positions[i] ) );
		meanVelocity = b2Add( meanVelocity, ( b2Vec2 ){ particles.velocitiesX[i], particles.velocitiesY[i] } );
	}
	meanPosition = b2MulSV( 1.0f / (float)particles.count, meanPosition );
	meanVelocity = b2MulSV( 1.0f / (float)particles.count, meanVelocity );
	ENSURE( b2Distance( meanPosition, mouthCentre ) < 0.15f );
	ENSURE( b2Distance( meanVelocity, expectedVelocity ) < 0.5f );
	// Near a quarter turn, the liquid leaves up and to the left
	ENSURE( expectedVelocity.x < -3.0f && expectedVelocity.y > 1.0f );

	// A quarter turn later the mouth is to the hub's left, and the newest particle came out there
	for ( int i = 0; i < 22; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	particles = b2Fluid_GetParticles( fluidId );
	int newest = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		newest = particles.ids[i] > particles.ids[newest] ? i : newest;
	}
	b2Vec2 mouthNow = b2ToVec2( b2TransformWorldPoint( b2Body_GetTransform( armId ), ( b2Vec2 ){ 1.0f, 0.0f } ) );
	ENSURE( mouthNow.x < 2.3f );
	ENSURE( b2Distance( b2ToVec2( particles.positions[newest] ), mouthNow ) < 0.3f );

	// Another world's body, or one already gone, is turned away
	b2WorldId otherWorldId = b2CreateWorld( &worldDef );
	b2BodyId otherId = b2CreateBody( otherWorldId, &bodyDef );
	b2EmitterDef badDef = emitterDef;
	badDef.bodyId = otherId;
	b2SetAssertCallback( CountRejectAssert );
	b2SetLogCallback( CountRejectLog );
	int logs = rejectLogs;
	ENSURE( B2_IS_NULL( b2CreateEmitter( waterId, &badDef ) ) );
	ENSURE( rejectLogs == logs + 1 );
	b2SetAssertCallback( TestAssertFcn );
	b2SetLogCallback( TestLogFcn );
	b2DestroyWorld( otherWorldId );

	// The emitter ends with its body, at once for its id and with nothing more emitted. Another, made after it, is then
	// the only one listed, and listing changes nothing: a replay would not know of it.
	b2LiquidDef oil = b2MakeOilDef();
	b2LiquidId oilId = b2CreateLiquid( fluidId, &oil );
	b2EmitterDef closedDef = b2DefaultEmitterDef();
	b2EmitterId closedId = b2CreateEmitter( oilId, &closedDef );
	ENSURE( B2_ID_EQUALS( b2Emitter_GetLiquid( emitterId ), waterId ) );
	ENSURE( B2_ID_EQUALS( b2Emitter_GetLiquid( closedId ), oilId ) );
	b2EmitterId listed[2] = { 0 };
	ENSURE( b2Fluid_GetEmitterCount( fluidId ) == 2 );
	ENSURE( b2Fluid_GetEmitters( fluidId, NULL, 0 ) == 0 );
	ENSURE( b2Fluid_GetEmitters( fluidId, listed, 1 ) == 1 );
	ENSURE( B2_ID_EQUALS( listed[0], emitterId ) && B2_IS_NULL( listed[1] ) );
	b2DestroyBody( armId );
	uint64_t hash = b2World_GetStateHash( worldId );
	ENSURE( b2Fluid_GetEmitterCount( fluidId ) == 1 );
	ENSURE( b2Fluid_GetEmitters( fluidId, listed, 2 ) == 1 );
	ENSURE( B2_ID_EQUALS( listed[0], closedId ) && B2_IS_NULL( listed[1] ) );
	ENSURE( b2Emitter_IsValid( emitterId ) == false );
	ENSURE( b2World_GetStateHash( worldId ) == hash );
	// Its place is free for the next one at once, so a fluid with every place taken can go on
	b2EmitterId nextId = b2CreateEmitter( oilId, &closedDef );
	ENSURE( nextId.index1 == emitterId.index1 && b2Emitter_IsValid( nextId ) && b2Emitter_IsValid( emitterId ) == false );
	b2DestroyEmitter( nextId );
	int count = b2Fluid_GetParticleCount( fluidId );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == count );

	// A body destroyed between steps without anything asking is noticed by the next step
	bodyDef.angularVelocity = 0.0f;
	emitterDef.bodyId = b2CreateBody( worldId, &bodyDef );
	emitterId = b2CreateEmitter( waterId, &emitterDef );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	count = b2Fluid_GetParticleCount( fluidId );
	b2DestroyBody( emitterDef.bodyId );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Fluid_GetParticleCount( fluidId ) == count );
	ENSURE( b2Emitter_IsValid( emitterId ) == false );

	b2DestroyWorld( worldId );
	return 0;
}

// One scene built in metres or in another length unit, with every length and gravity scaled by it, and defaults left
// to scale themselves: a pool with adaptive sizes in a tank, a crate let go just above it, and a block sunk in it
typedef struct UnitsResult
{
	int count;
	float area, meanHeight, crateHeight, submerged;
	// The liquid's push up on a crate sunk to the floor, over its weight
	float sunkLift;
	bool inLiquid;
} UnitsResult;

static UnitsResult RunInUnits( float unitsPerMeter )
{
	b2SetLengthUnitsPerMeter( unitsPerMeter );
	float u = unitsPerMeter;
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = ( b2Vec2 ){ 0.0f, -10.0f * u };
	worldDef.workerCount = 1;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon floor = b2MakeOffsetBox( 3.0f * u, 0.5f * u, ( b2Vec2 ){ 0.0f, -0.5f * u }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &floor );
	for ( int side = -1; side <= 1; side += 2 )
	{
		b2Polygon wall = b2MakeOffsetBox( 0.5f * u, 2.0f * u, ( b2Vec2 ){ (float)side * 2.5f * u, 2.0f * u }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &wall );
	}
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = ( b2Pos ){ 0.8f * u, 1.4f * u };
	b2BodyId crateId = b2CreateBody( worldId, &bodyDef );
	shapeDef.density = 0.5f;
	b2Polygon crate = b2MakeBox( 0.3f * u, 0.3f * u );
	b2CreatePolygonShape( crateId, &shapeDef, &crate );
	bodyDef.position = ( b2Pos ){ -1.2f * u, 0.25f * u };
	b2BodyId sunkId = b2CreateBody( worldId, &bodyDef );
	shapeDef.density = 2.0f;
	b2Polygon block = b2MakeBox( 0.25f * u, 0.25f * u );
	b2CreatePolygonShape( sunkId, &shapeDef, &block );

	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef();
	water.tuning.adaptiveRatio = 4.0f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
	// The pool goes round the sunk block, so as not to throw it out of the liquid
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.95f * u, 0.0f }, ( b2Pos ){ -1.5f * u, 1.0f * u }, b2Vec2_zero );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -1.5f * u, 0.55f * u }, ( b2Pos ){ -0.9f * u, 1.0f * u }, b2Vec2_zero );
	b2Liquid_SpawnBox( waterId, ( b2Pos ){ -0.9f * u, 0.0f }, ( b2Pos ){ 1.95f * u, 1.0f * u }, b2Vec2_zero );
	// The bodies' readings are averaged over the last quarter second, since they vary from step to step
	UnitsResult r = { 0 };
	for ( int i = 0; i < 45; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		if ( i >= 30 )
		{
			r.sunkLift += b2Body_GetLiquidState( sunkId ).force.y / ( 15.0f * b2Body_GetMass( sunkId ) * 10.0f * u );
			r.crateHeight += (float)b2Body_GetPosition( crateId ).y / ( 15.0f * u );
			r.submerged += b2Body_GetLiquidState( crateId ).submerged / 15.0f;
		}
	}

	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	r.count = particles.count;
	double height = 0.0;
	for ( int i = 0; i < particles.count; ++i )
	{
		height += particles.positions[i].y;
	}
	r.meanHeight = (float)( height / particles.count ) / u;
	r.area = b2Fluid_Measure( fluidId, b2_nullLiquidId, b2MakeBoxRegion( ( b2Pos ){ -10.0f * u, -10.0f * u }, ( b2Pos ){ 10.0f * u, 10.0f * u } ) ).area / ( u * u );
	r.inLiquid = b2Body_GetLiquidState( crateId ).inLiquid;
	b2DestroyWorld( worldId );
	b2SetLengthUnitsPerMeter( 1.0f );
	return r;
}

// Lengths follow b2GetLengthUnitsPerMeter: the same scene in metres and in centimetres moves the same
static int FluidLengthUnits( void )
{
	UnitsResult metres = RunInUnits( 1.0f );
	UnitsResult centimetres = RunInUnits( 100.0f );
	ENSURE( b2GetLengthUnitsPerMeter() == 1.0f );
	ENSURE( metres.inLiquid && centimetres.inLiquid );
	ENSURE( fabsf( (float)( centimetres.count - metres.count ) ) < 0.05f * (float)metres.count );
	ENSURE( fabsf( centimetres.area - metres.area ) < 0.01f * metres.area );
	ENSURE( fabsf( centimetres.meanHeight - metres.meanHeight ) < 0.02f );
	ENSURE( fabsf( centimetres.crateHeight - metres.crateHeight ) < 0.03f );
	ENSURE( fabsf( centimetres.submerged - metres.submerged ) < 0.1f );
	ENSURE( fabsf( centimetres.sunkLift - metres.sunkLift ) < 0.05f );
	return 0;
}

// Shorter substeps leave as much of a particle's sliding speed over the same time, and longer ones keep the friction
static int FluidWetFriction( void )
{
	const float reference = B2F_STEP_REFERENCE, frictions[] = { 0.0f, 0.1f, 0.5f, 0.85f, 0.98f, 1.0f };
	for ( int k = 0; k < 6; ++k )
	{
		float friction = frictions[k];
		ENSURE( b2fWetFriction( friction, reference ) == friction && b2fWetFriction( friction, 2.0f * reference ) == friction );
		for ( int parts = 2; parts <= 5; ++parts )
		{
			float share = b2fWetFriction( friction, reference / (float)parts ), left = 1.0f;
			for ( int i = 0; i < parts; ++i )
			{
				left *= 1.0f - share;
			}
			ENSURE_SMALL( 1.0f - left - friction, 1e-6f );
		}
	}
	return 0;
}

// The walls' constants (fluid_wall_table.c) are the kernels integrated over a half plane, by the midpoint rule over squares
// of the quadrant beside the particle, counted twice. Every eighth row, as a row takes 160,000 squares.
static int FluidWallTable( void )
{
	enum { steps = 400 };
	// In interaction radii: the radius is two lattice spacings, and the liquid at rest fills B2F_REST_FILL of the lattice
	float cell = 1.0f / (float)steps, scale = 2.0f * cell * cell * B2F_REST_FILL / ( 0.8660254f * 0.5f * 0.5f );
	for ( int i = 0; i <= B2F_WALL_TABLE_SIZE; i += 8 )
	{
		float d = (float)i / (float)B2F_WALL_TABLE_SIZE;
		float table[4] = { 0.0f }, moments[3] = { 0.0f };
		for ( int iy = 0; iy < steps; ++iy )
		{
			float y = d + ( (float)iy + 0.5f ) * cell;
			for ( int ix = 0; ix < steps; ++ix )
			{
				float x = ( (float)ix + 0.5f ) * cell, r = sqrtf( x * x + y * y ), q = 1.0f - r;
				if ( q <= 0.0f )
				{
					break;
				}
				table[0] += q * q;
				table[1] += q * q * q;
				table[2] += q * y / r;
				table[3] += q * q * y / r;
				moments[0] += q * y;
				moments[1] += q * x * x;
				moments[2] += q * y * y;
			}
		}
		for ( int c = 0; c < 4; ++c )
		{
			ENSURE_SMALL( scale * table[c] - b2fWallTable[i][c], 1e-4f );
		}
		for ( int c = 0; c < 3; ++c )
		{
			ENSURE_SMALL( scale * moments[c] - b2fWallMoments[i][c], 1e-4f );
		}
	}
	return 0;
}

// A column of sand slumps to a heap and stays there, asleep, where a liquid would run flat; it carries a crate twice as dense as itself;
// and a world restored from a snapshot, taken while it moves, goes on the same, so the stress is in it.
static int FluidSand( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon box = b2MakeOffsetBox( 20.0f, 0.5f, (b2Vec2){ 0.0f, -0.5f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );

	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef sand = b2MakeSandDef();
	b2LiquidId sandId = b2CreateLiquid( fluidId, &sand );
	b2Liquid_SpawnBox( sandId, (b2Pos){ -1.0f, 0.04f }, (b2Pos){ 1.0f, 1.5f }, b2Vec2_zero );
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = (b2Pos){ 0.0f, 2.0f };
	b2BodyId crateId = b2CreateBody( worldId, &bodyDef );
	shapeDef.density = 2.0f * sand.density;
	box = b2MakeSquare( 0.2f );
	b2CreatePolygonShape( crateId, &shapeDef, &box );

	for ( int i = 0; i < 30; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	int size = b2World_GetSnapshot( worldId, NULL, 0 );
	uint8_t* image = malloc( (size_t)size );
	b2World_GetSnapshot( worldId, image, size );
	b2WorldId copyId = b2CreateWorldFromSnapshot( image, size, 1 );
	free( image );
	ENSURE( b2World_IsValid( copyId ) );
	for ( int i = 0; i < 30; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		b2World_Step( copyId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2HashWorldStateDeep( b2GetWorldFromId( worldId ) ) == b2HashWorldStateDeep( b2GetWorldFromId( copyId ) ) );
	b2DestroyWorld( copyId );

	for ( int i = 0; i < 900; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	float top = 0.0f;
	int asleep = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		top = b2MaxFloat( top, (float)particles.positions[i].y );
		asleep += particles.asleep[i] != 0 ? 1 : 0;
	}
	ENSURE( top > 0.6f );
	ENSURE( asleep > particles.count * 9 / 10 );
	ENSURE( b2Body_GetPosition( crateId ).y > 0.5f );

	// Read out and spawned in another world with its stresses, it stands where it stood
	b2WorldId otherId = b2CreateWorld( &worldDef );
	bodyDef = b2DefaultBodyDef();
	groundId = b2CreateBody( otherId, &bodyDef );
	box = b2MakeOffsetBox( 20.0f, 0.5f, (b2Vec2){ 0.0f, -0.5f }, b2Rot_identity );
	b2CreatePolygonShape( groundId, &shapeDef, &box );
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = b2Body_GetPosition( crateId );
	bodyDef.rotation = b2Body_GetRotation( crateId );
	b2BodyId otherCrateId = b2CreateBody( otherId, &bodyDef );
	box = b2MakeSquare( 0.2f );
	b2CreatePolygonShape( otherCrateId, &shapeDef, &box );
	b2FluidId otherFluidId = b2CreateFluid( otherId, &def );
	b2LiquidId otherSandId = b2CreateLiquid( otherFluidId, &sand );
	b2ParticleSpawnDef saved = SavedParticles( fluidId );
	ENSURE( b2Liquid_SpawnParticles( otherSandId, &saved ) == particles.count );
	for ( int i = 0; i < 60; ++i )
	{
		b2World_Step( otherId, 1.0f / 60.0f, 4 );
	}
	float slip = b2Distance( b2ToVec2( bodyDef.position ), b2ToVec2( b2Body_GetPosition( otherCrateId ) ) );
	ENSURE( slip < 0.005f );
	b2DestroyWorld( otherId );
	b2DestroyWorld( worldId );
	return 0;
}

// Three layers of liquid in one place that pass through each other, all asleep. While the first is stirred the others
// sleep on, and take no part in the substep, so they cost next to nothing. Then a drop of the second falls in, which
// wakes its own layer, and the third has still not moved.
static int FluidSleepingLayers( void )
{
	for ( int sized = 0; sized < 2; ++sized )
	{
		b2WorldDef worldDef = b2DefaultWorldDef();
		b2WorldId worldId = b2CreateWorld( &worldDef );
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon floor = b2MakeOffsetBox( 0.9f, 0.1f, ( b2Vec2 ){ 0.0f, -0.1f }, b2Rot_identity );
		b2Polygon left = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ -0.8f, 1.0f }, b2Rot_identity );
		b2Polygon right = b2MakeOffsetBox( 0.1f, 1.0f, ( b2Vec2 ){ 0.8f, 1.0f }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &floor );
		b2CreatePolygonShape( groundId, &shapeDef, &left );
		b2CreatePolygonShape( groundId, &shapeDef, &right );

		b2FluidDef def = b2DefaultFluidDef();
		def.capacity = 2000;
		b2FluidId fluidId = b2CreateFluid( worldId, &def );
		b2LiquidId liquids[3];
		for ( int l = 0; l < 3; ++l )
		{
			b2LiquidDef liquid = b2DefaultLiquidDef();
			liquid.tuning.adaptiveRatio = sized != 0 ? liquid.tuning.adaptiveRatio : 1.0f;
			liquid.categoryBits = (uint64_t)0x2 << l;
			liquid.maskBits = ~( (uint64_t)0xE & ~liquid.categoryBits );
			liquids[l] = b2CreateLiquid( fluidId, &liquid );
			b2Liquid_SpawnBox( liquids[l], ( b2Pos ){ -0.65f, 0.05f }, ( b2Pos ){ 0.65f, 0.5f }, b2Vec2_zero );
		}
		b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
		for ( int i = 0; i < 1500 && memchr( particles.asleep, 0, (size_t)particles.count ) != NULL; ++i )
		{
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
			particles = b2Fluid_GetParticles( fluidId );
		}
		ENSURE( memchr( particles.asleep, 0, (size_t)particles.count ) == NULL );

		// Where the third liquid sleeps, by id, since the particles are sorted as they move
		int third = b2Liquid_GetIndex( liquids[2] ), ids = 0;
		for ( int i = 0; i < particles.count; ++i )
		{
			ids = b2MaxInt( ids, particles.ids[i] + 1 );
		}
		b2Pos* places = calloc( (size_t)ids, sizeof( b2Pos ) );
		for ( int i = 0; i < particles.count; ++i )
		{
			places[particles.ids[i]] = particles.positions[i];
		}

		b2FluidRegion tank = b2MakeBoxRegion( ( b2Pos ){ -1.0f, 0.0f }, ( b2Pos ){ 1.0f, 2.0f } );
		const b2fFluid* f = b2fGetFluid( fluidId );
		for ( int i = 0; i < 150; ++i )
		{
			if ( i == 60 )
			{
				b2Liquid_SpawnBox( liquids[1], ( b2Pos ){ -0.2f, 1.0f }, ( b2Pos ){ 0.2f, 1.3f }, ( b2Vec2 ){ 0.0f, -2.0f } );
			}
			b2Fluid_AddVelocity( fluidId, liquids[0], tank, ( b2Vec2 ){ i / 30 % 2 == 0 ? 0.1f : -0.1f, 0.0f } );
			b2World_Step( worldId, 1.0f / 60.0f, 4 );
			particles = b2Fluid_GetParticles( fluidId );
			int awake[3] = { 0, 0, 0 }, total[3] = { 0, 0, 0 };
			for ( int k = 0; k < particles.count; ++k )
			{
				int l = particles.liquids[k];
				total[l] += 1;
				awake[l] += particles.asleep[k] == 0 ? 1 : 0;
				if ( l == third )
				{
					b2Pos p = particles.positions[k], q = places[particles.ids[k]];
					ENSURE( particles.ids[k] < ids && p.x == q.x && p.y == q.y );
				}
			}
			int second = b2Liquid_GetIndex( liquids[1] );
			ENSURE( total[third] > 50 && awake[third] == 0 );
			ENSURE( i >= 60 || ( awake[second] == 0 && f->shellCount == 0 ) );
			ENSURE( i != 100 || awake[second] > total[second] / 2 );
		}
		free( places );
		b2DestroyWorld( worldId );
	}
	return 0;
}

// What drawing needs of each particle, against the particles themselves, and the count of changes, which stands still only while
// nothing does
static int FluidDrawParticles( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef(), sand = b2MakeSandDef();
	water.cohesion = 0.0f;
	sand.porosity = 0.4f;
	b2LiquidId waterId = b2CreateLiquid( fluidId, &water ), sandId = b2CreateLiquid( fluidId, &sand );
	b2Liquid_SetSoaking( sandId, waterId, 1.0f );

	uint64_t changes = b2Fluid_GetChangeCount( fluidId );
	enum
	{
		each = 4
	};
	b2Pos positions[each] = { { -3.0f, 0.0f }, { -1.0f, 0.0f }, { 1.0f, 0.0f }, { 3.0f, 0.0f } };
	float speeds[each] = { 0.0f, 2.0f, -4.0f, 20.0f }, wetness[each] = { 0.0f, 0.25f, 0.75f, 1.0f };
	b2ParticleSpawnDef spawn = b2DefaultParticleSpawnDef();
	spawn.count = each;
	spawn.positions = positions;
	spawn.velocitiesX = speeds;
	spawn.wetness = wetness;
	ENSURE( b2Liquid_SpawnParticles( waterId, &spawn ) == each );
	for ( int i = 0; i < each; ++i )
	{
		positions[i].y = 2.0f;
	}
	ENSURE( b2Liquid_SpawnParticles( sandId, &spawn ) == each );
	ENSURE( b2Fluid_GetChangeCount( fluidId ) > changes );

	// Water that is all gone is not drawn, and the rest is as large as what is left of it. Sand keeps its size and is wet.
	b2FluidDrawDef drawDef = b2DefaultFluidDrawDef();
	drawDef.origin = (b2Pos){ 1.0f, 1.0f };
	b2FluidDrawParticle drawn[2 * each];
	ENSURE( sizeof( b2FluidDrawParticle ) == 16 );
	ENSURE( b2Fluid_GetDrawParticles( fluidId, &drawDef, drawn, 2 * each ) == 2 * each - 1 );
	int waterIndex = b2Liquid_GetIndex( waterId ), sandIndex = b2Liquid_GetIndex( sandId );
	int seen = 0;
	for ( int i = 0; i < 2 * each - 1; ++i )
	{
		b2FluidDrawParticle p = drawn[i];
		int k = (int)( ( p.position.x + 1.0f + 3.0f ) / 2.0f + 0.5f );
		ENSURE( p.liquid == ( p.position.y < 0.0f ? waterIndex : sandIndex ) );
		ENSURE( p.position.x == (float)( positions[k].x - 1.0f ) && fabsf( p.position.y ) == 1.0f );
		float left = p.liquid == waterIndex ? sqrtf( 1.0f - wetness[k] ) : 1.0f;
		ENSURE_SMALL( p.size - left * def.particleSpacing, 1e-6f );
		ENSURE( p.wetness == ( p.liquid == sandIndex ? (int)( 255.0f * wetness[k] + 0.5f ) : 0 ) );
		ENSURE( p.speed == ( k == 3 ? 255 : (int)( 255.0f * fabsf( speeds[k] ) / 8.0f ) ) );
		seen |= 1 << ( k + ( p.liquid == sandIndex ? each : 0 ) );
	}
	ENSURE( seen == 0xF7 );

	// One liquid, a view, and no more than there is room for
	drawDef.liquids = &sandId;
	drawDef.liquidCount = 1;
	ENSURE( b2Fluid_GetDrawParticles( fluidId, &drawDef, drawn, 2 * each ) == each );
	ENSURE( b2Fluid_GetDrawParticles( fluidId, &drawDef, drawn, 3 ) == 3 );
	ENSURE( b2Fluid_GetDrawParticles( fluidId, &drawDef, NULL, 0 ) == 0 );
	drawDef.view = (b2AABB){ { -2.05f, 0.0f }, { 1.0f, 2.0f } };
	ENSURE( b2Fluid_GetDrawParticles( fluidId, &drawDef, drawn, 2 * each ) == 2 );

	// Grains keep their number as they move, and neighbours' differ
	drawDef = b2DefaultFluidDrawDef();
	b2Fluid_Remove( fluidId, waterId, b2MakeBoxRegion( (b2Pos){ -9.0f, -1.0f }, (b2Pos){ 9.0f, 1.0f } ), FLT_MAX );
	b2Fluid_BlendVelocity( fluidId, b2_nullLiquidId, b2MakeBoxRegion( (b2Pos){ -9.0f, -9.0f }, (b2Pos){ 9.0f, 9.0f } ), b2Vec2_zero, 1.0f );
	uint8_t grains[each];
	for ( int step = 0; step < 2; ++step )
	{
		ENSURE( b2Fluid_GetDrawParticles( fluidId, &drawDef, drawn, 2 * each ) == each );
		for ( int i = 0; i < each; ++i )
		{
			int k = (int)( ( drawn[i].position.x + 3.0f ) / 2.0f + 0.5f );
			ENSURE( step == 0 || grains[k] == drawn[i].grain );
			grains[k] = drawn[i].grain;
		}
		changes = b2Fluid_GetChangeCount( fluidId );
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		ENSURE( b2Fluid_GetChangeCount( fluidId ) > changes );
	}
	ENSURE( grains[0] != grains[1] && grains[1] != grains[2] && grains[2] != grains[3] );

	// Asleep, nothing changes, until liquid comes, goes or wakes
	for ( int i = 0; i < 90; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	ENSURE( memchr( particles.asleep, 0, each ) == NULL );
	changes = b2Fluid_GetChangeCount( fluidId );
	b2Pos before = particles.positions[0];
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	particles = b2Fluid_GetParticles( fluidId );
	ENSURE( b2Fluid_GetChangeCount( fluidId ) == changes );
	ENSURE( particles.positions[0].x == before.x && particles.positions[0].y == before.y );

	int size = b2World_GetSnapshot( worldId, NULL, 0 );
	uint8_t* image = malloc( (size_t)size );
	b2World_GetSnapshot( worldId, image, size );
	ENSURE( b2Fluid_GetChangeCount( fluidId ) == changes );
	ENSURE( b2World_RestoreFromSnapshot( worldId, image, size ) );
	free( image );
	fluidId = b2World_GetFluid( worldId );
	ENSURE( b2Fluid_GetChangeCount( fluidId ) > changes );
	changes = b2Fluid_GetChangeCount( fluidId );
	b2Fluid_Remove( fluidId, b2_nullLiquidId, b2MakeBoxRegion( (b2Pos){ -9.0f, -9.0f }, (b2Pos){ 0.0f, 9.0f } ), FLT_MAX );
	ENSURE( b2Fluid_GetChangeCount( fluidId ) > changes );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	b2World_SetGravity( worldId, (b2Vec2){ 0.0f, -10.0f } );
	changes = b2Fluid_GetChangeCount( fluidId );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Fluid_GetChangeCount( fluidId ) > changes );

	b2DestroyWorld( worldId );
	return 0;
}

// The area inside a part's outlines, or, with triangles, that of its triangles
static double SurfaceArea( const b2FluidSurface* s, const b2FluidSurfacePart* part, bool triangles )
{
	double area = 0.0;
	if ( triangles )
	{
		for ( int i = part->firstVertex; i < part->firstVertex + part->vertexCount; i += 3 )
		{
			area += 0.5 * (double)b2Cross( b2Sub( s->vertices[i + 1], s->vertices[i] ), b2Sub( s->vertices[i + 2], s->vertices[i] ) );
		}
		return area;
	}
	for ( int k = part->firstLoop; k < part->firstLoop + part->loopCount; ++k )
	{
		const b2Vec2* points = s->points + s->loops[k].firstPoint;
		for ( int i = 1; i + 1 < s->loops[k].pointCount; ++i )
		{
			area += 0.5 * (double)b2Cross( b2Sub( points[i], points[0] ), b2Sub( points[i + 1], points[0] ) );
		}
	}
	return area;
}

// How many times a part's outlines go around a point, counter-clockwise
static int SurfaceWinding( const b2FluidSurface* s, const b2FluidSurfacePart* part, b2Vec2 p )
{
	int winding = 0;
	for ( int k = part->firstLoop; k < part->firstLoop + part->loopCount; ++k )
	{
		const b2Vec2* points = s->points + s->loops[k].firstPoint;
		int count = s->loops[k].pointCount;
		for ( int i = 0; i < count; ++i )
		{
			b2Vec2 a = points[i], b = points[i + 1 < count ? i + 1 : 0];
			if ( ( a.y <= p.y ) != ( b.y <= p.y ) )
			{
				float side = b2Cross( b2Sub( b, a ), b2Sub( p, a ) );
				winding += b.y > a.y ? ( side > 0.0f ? 1 : 0 ) : ( side < 0.0f ? -1 : 0 );
			}
		}
	}
	return winding;
}

static int SurfaceIsSound( const b2FluidSurface* s )
{
	int vertices = 0, loops = 0, points = 0;
	for ( int k = 0; k < s->partCount; ++k )
	{
		const b2FluidSurfacePart* part = s->parts + k;
		ENSURE( b2Liquid_IsValid( part->liquidId ) );
		int odd = part->vertexCount % 3;
		ENSURE( part->firstVertex == vertices && odd == 0 && part->firstLoop == loops );
		vertices += part->vertexCount;
		loops += part->loopCount;
		for ( int i = part->firstVertex; i < part->firstVertex + part->vertexCount; i += 3 )
		{
			ENSURE( b2Cross( b2Sub( s->vertices[i + 1], s->vertices[i] ), b2Sub( s->vertices[i + 2], s->vertices[i] ) ) > -1e-6f );
		}
		if ( part->vertexCount > 0 && part->loopCount > 0 )
		{
			double area = SurfaceArea( s, part, true );
			ENSURE( area > 0.0 && fabs( SurfaceArea( s, part, false ) - area ) < 1e-3 * area + 1e-6 );
		}
	}
	for ( int k = 0; k < s->loopCount; ++k )
	{
		ENSURE( s->loops[k].firstPoint == points && s->loops[k].pointCount >= 3 );
		points += s->loops[k].pointCount;
	}
	ENSURE( vertices == s->vertexCount && loops == s->loopCount && points == s->pointCount );
	return 0;
}

// The surface against the sum it is cut from, worked out here for every corner of the grid: three liquids in scattered
// particles of many sizes, over several blocks of corners. Each corner is inside the outlines of the liquid with the most
// there, once, and of no other, and the triangles cover what the outlines hold.
static int FluidSurfaceCorners( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	def.particleSpacing = 0.1f;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );

	enum
	{
		liquidCount = 3,
		each = 120
	};
	b2LiquidId liquids[liquidCount];
	b2Pos positions[liquidCount][each];
	float sizes[liquidCount][each];
	uint32_t random = 12345;
	for ( int l = 0; l < liquidCount; ++l )
	{
		b2LiquidDef liquid = b2DefaultLiquidDef();
		liquids[l] = b2CreateLiquid( fluidId, &liquid );
		for ( int i = 0; i < each; ++i )
		{
			float r[3];
			for ( int k = 0; k < 3; ++k )
			{
				random = random * 1664525u + 1013904223u;
				r[k] = (float)( random >> 8 ) / 16777216.0f;
			}
			positions[l][i] = (b2Pos){ -1.7f + 3.0f * r[0], -1.4f + 3.0f * r[1] };
			sizes[l][i] = 0.06f + 0.3f * r[2] * r[2] * r[2];
		}
		b2ParticleSpawnDef spawn = b2DefaultParticleSpawnDef();
		spawn.count = each;
		spawn.positions = positions[l];
		spawn.sizes = sizes[l];
		ENSURE( b2Liquid_SpawnParticles( liquids[l], &spawn ) == each );
	}

	b2FluidSurfaceDef surfaceDef = b2DefaultFluidSurfaceDef();
	b2FluidSurface s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( s.partCount == liquidCount && s.cellSize == 0.05f );
	ENSURE( SurfaceIsSound( &s ) == 0 );

	int inside = 0, meeting = 0;
	for ( int cy = -40; cy <= 44; ++cy )
	{
		for ( int cx = -46; cx <= 38; ++cx )
		{
			b2Vec2 corner = { (float)cx * s.cellSize, (float)cy * s.cellSize };
			float sums[liquidCount] = { 0 }, total = 0.0f;
			for ( int l = 0; l < liquidCount; ++l )
			{
				for ( int i = 0; i < each; ++i )
				{
					float dx = corner.x - (float)positions[l][i].x, dy = corner.y - (float)positions[l][i].y, reach = 1.5f * sizes[l][i];
					float w = 1.0f - ( dx * dx + dy * dy ) / ( reach * reach );
					sums[l] += w > 0.0f ? 3.0f / ( B2_PI * 2.25f ) * w * w : 0.0f;
				}
				total += sums[l];
			}
			int most = 0;
			for ( int l = 1; l < liquidCount; ++l )
			{
				most = sums[l] > sums[most] ? l : most;
			}
			bool close = fabsf( total - surfaceDef.threshold ) < 1e-3f;
			for ( int l = 0; l < liquidCount; ++l )
			{
				close = close || ( l != most && sums[most] - sums[l] < 1e-3f );
			}
			if ( close )
			{
				continue;
			}
			bool in = total > surfaceDef.threshold;
			inside += in ? 1 : 0;
			meeting += in && sums[most] < 0.9f * total ? 1 : 0;
			for ( int l = 0; l < liquidCount; ++l )
			{
				ENSURE( SurfaceWinding( &s, s.parts + l, corner ) == ( in && l == most ? 1 : 0 ) );
			}
		}
	}
	ENSURE( inside > 1000 && meeting > 300 );

	// Together they cover what one liquid of all the particles would, but for where three kinds meet in a cell
	double area = 0.0;
	for ( int l = 0; l < liquidCount; ++l )
	{
		area += SurfaceArea( &s, s.parts + l, true );
	}
	float cells = (float)inside * s.cellSize * s.cellSize;
	ENSURE( fabs( area - (double)cells ) < 0.05 * area );

	// The narrower SIMD gives the very same surface
	int vertexCount = s.vertexCount, pointCount = s.pointCount;
	b2Vec2* vertices = malloc( (size_t)vertexCount * sizeof( b2Vec2 ) );
	b2Vec2* points = malloc( (size_t)pointCount * sizeof( b2Vec2 ) );
	memcpy( vertices, s.vertices, (size_t)vertexCount * sizeof( b2Vec2 ) );
	memcpy( points, s.points, (size_t)pointCount * sizeof( b2Vec2 ) );
	b2World_EnableSSE2Fallback( worldId, true );
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( s.vertexCount == vertexCount && s.pointCount == pointCount );
	ENSURE( memcmp( vertices, s.vertices, (size_t)vertexCount * sizeof( b2Vec2 ) ) == 0 );
	ENSURE( memcmp( points, s.points, (size_t)pointCount * sizeof( b2Vec2 ) ) == 0 );

	// Only a view of it: what is inside the view is the same, and what is far from it is left out
	surfaceDef.view = (b2AABB){ { -0.5f, -0.5f }, { 0.5f, 0.5f } };
	b2FluidSurface part = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( SurfaceIsSound( &part ) == 0 );
	ENSURE( part.vertexCount < vertexCount / 2 );
	int found = 0;
	for ( int i = 0, k = 0; i < vertexCount; i += 3 )
	{
		b2Vec2 v = vertices[i];
		bool viewed = true;
		for ( int j = 0; j < 3; ++j )
		{
			viewed = viewed && fabsf( vertices[i + j].x ) < 0.5f && fabsf( vertices[i + j].y ) < 0.5f;
		}
		if ( viewed == false || i >= vertexCount )
		{
			continue;
		}
		// In the same order, but for rectangles that end elsewhere: find it from the start again if need be
		bool match = false;
		for ( int tried = 0; tried < part.vertexCount && match == false; tried += 3, k = k + 3 < part.vertexCount ? k + 3 : 0 )
		{
			match = memcmp( part.vertices + k, vertices + i, 3 * sizeof( b2Vec2 ) ) == 0;
		}
		found += match ? 1 : 0;
		ENSURE( match || fabsf( vertices[i + 1].x - v.x ) + fabsf( vertices[i + 2].x - v.x ) > 1.5f * s.cellSize );
	}
	ENSURE( found > 100 );

	free( vertices );
	free( points );
	b2DestroyWorld( worldId );
	return 0;
}

// The surface of liquid as a game has it: a drop, a ring with its hole, a pool that moves, liquid with sand in it, and
// drops far apart
static int FluidSurface( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	const float spacing = def.particleSpacing;

	// No liquid, no surface
	b2FluidSurfaceDef surfaceDef = b2DefaultFluidSurfaceDef();
	b2FluidSurface s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( s.partCount == 0 && s.vertexCount == 0 && s.loopCount == 0 && s.cellSize == 0.5f * spacing );

	// A particle on its own is about as large as its size
	b2LiquidDef liquid = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &liquid ), oilId = b2CreateLiquid( fluidId, &liquid );
	b2ParticleSpawnDef spawn = b2DefaultParticleSpawnDef();
	b2Pos one = { 0.31f, -0.17f };
	spawn.count = 1;
	spawn.positions = &one;
	b2Liquid_SpawnParticles( waterId, &spawn );
	surfaceDef.cellSize = 0.1f * spacing;
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.partCount == 1 && s.loopCount == 1 );
	for ( int i = 0; i < s.pointCount; ++i )
	{
		ENSURE_SMALL( b2Distance( s.points[i], (b2Vec2){ 0.31f, -0.17f } ) - 0.5f * spacing, 0.1f * spacing );
	}
	b2FluidRegion all = b2MakeBoxRegion( (b2Pos){ -1.0f, -1.0f }, (b2Pos){ 1.0f, 1.0f } );
	b2Fluid_Remove( fluidId, b2_nullLiquidId, all, FLT_MAX );

	// One that reaches a single corner is a diamond around it, on each side of where the grid's blocks meet too
	surfaceDef.cellSize = 0.2f;
	for ( int i = 0; i < 4; ++i )
	{
		one = (b2Pos){ i % 2 == 0 ? 0.0f : -0.2f, i / 2 == 0 ? 0.0f : -0.2f };
		b2Liquid_SpawnParticles( waterId, &spawn );
		s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
		ENSURE( SurfaceIsSound( &s ) == 0 && s.loopCount == 1 && s.pointCount == 4 );
		ENSURE( SurfaceWinding( &s, s.parts, b2ToVec2( one ) ) == 1 );
		b2Fluid_Remove( fluidId, b2_nullLiquidId, all, FLT_MAX );
	}
	surfaceDef.cellSize = 0.0f;

	// A ring goes counter-clockwise outside and clockwise around its hole, and has the area of its particles
	enum
	{
		most = 2000
	};
	b2Pos* positions = malloc( most * sizeof( b2Pos ) );
	int count = 0;
	for ( float y = -1.0f; y < 1.0f; y += spacing )
	{
		for ( float x = -1.0f; x < 1.0f; x += spacing )
		{
			float r = sqrtf( x * x + y * y );
			if ( 0.4f < r && r < 0.8f )
			{
				positions[count++] = (b2Pos){ x, y };
			}
		}
	}
	spawn.count = count;
	spawn.positions = positions;
	b2Liquid_SpawnParticles( waterId, &spawn );
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.partCount == 1 && s.loopCount == 2 );
	ENSURE( SurfaceWinding( &s, s.parts, (b2Vec2){ 0.6f, 0.0f } ) == 1 && SurfaceWinding( &s, s.parts, b2Vec2_zero ) == 0 );
	double ring = SurfaceArea( &s, s.parts, true ), particles = (double)( (float)count * spacing * spacing );
	ENSURE( fabs( ring - particles ) < 0.1 * particles );

	// The same shape from another origin, and only what was asked for
	b2FluidSurfaceDef moved = surfaceDef;
	moved.origin = (b2Pos){ 0.123f, 4.567f };
	int pointCount = s.pointCount, vertexCount = s.vertexCount;
	b2Vec2 point = s.points[5];
	s = b2Fluid_BuildSurface( fluidId, &moved );
	ENSURE( s.pointCount == pointCount && s.vertexCount == vertexCount );
	ENSURE_SMALL( s.points[5].x + 0.123f - point.x, 1e-5f );
	ENSURE_SMALL( s.points[5].y + 4.567f - point.y, 1e-5f );
	moved.triangles = false;
	s = b2Fluid_BuildSurface( fluidId, &moved );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.pointCount == pointCount && s.vertexCount == 0 );
	moved.triangles = true;
	moved.outlines = false;
	s = b2Fluid_BuildSurface( fluidId, &moved );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.pointCount == 0 && s.loopCount == 0 && s.vertexCount == vertexCount );

	// Filled with oil, the two share the edge between them, and only one is drawn if only one is asked for
	count = 0;
	for ( float y = -1.0f; y < 1.0f; y += spacing )
	{
		for ( float x = -1.0f; x < 1.0f; x += spacing )
		{
			if ( x * x + y * y <= 0.4f * 0.4f )
			{
				positions[count++] = (b2Pos){ x, y };
			}
		}
	}
	spawn.count = count;
	b2Liquid_SpawnParticles( oilId, &spawn );
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.partCount == 2 && s.parts[0].loopCount == 2 && s.parts[1].loopCount == 1 );
	ENSURE( B2_ID_EQUALS( s.parts[0].liquidId, waterId ) && B2_ID_EQUALS( s.parts[1].liquidId, oilId ) );
	b2FluidSurfaceLoop edge = s.loops[s.parts[1].firstLoop], hole = s.loops[s.parts[0].firstLoop + 1];
	hole = hole.pointCount == edge.pointCount ? hole : s.loops[s.parts[0].firstLoop];
	ENSURE( hole.pointCount == edge.pointCount );
	for ( int i = 0; i < edge.pointCount; ++i )
	{
		bool shared = false;
		for ( int k = 0; k < hole.pointCount; ++k )
		{
			b2Vec2 a = s.points[edge.firstPoint + i], b = s.points[hole.firstPoint + k];
			shared = shared || ( a.x == b.x && a.y == b.y );
		}
		ENSURE( shared );
	}
	surfaceDef.liquids = &oilId;
	surfaceDef.liquidCount = 1;
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( s.partCount == 1 && B2_ID_EQUALS( s.parts[0].liquidId, oilId ) );
	surfaceDef.liquidCount = 0;

	// A step leaves it alone. Drops far away take no more room, and one too far for floats is left out.
	count = 0;
	b2Pos drops[4] = { { 9000.0f, 0.0f }, { -9000.0f, 9000.0f }, { 0.0f, -9000.0f }, { 1.0e6f, 0.0f } };
	spawn.count = 4;
	spawn.positions = drops;
	int before = b2GetByteCount();
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	int loopCount = s.loopCount;
	b2Liquid_SpawnParticles( waterId, &spawn );
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.loopCount == loopCount + 3 );
	ENSURE( b2GetByteCount() - before < 8 << 20 );
	b2Vec2 first = s.vertices[0];
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( s.vertices[0].x == first.x && s.vertices[0].y == first.y );
	// Seen from there, it is drawn
	surfaceDef.origin = drops[3];
	surfaceDef.view = (b2AABB){ { -1.0f, -1.0f }, { 1.0f, 1.0f } };
	s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( s.partCount == 1 && s.loopCount == 1 );

	free( positions );
	b2DestroyWorld( worldId );
	return 0;
}

// Cells fitted to the particles' sizes (b2FluidSurfaceDef::cellsPerParticle)
static int FluidSurfaceCells( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	def.particleSpacing = 0.1f;
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef liquid = b2DefaultLiquidDef();
	b2LiquidId waterId = b2CreateLiquid( fluidId, &liquid ), oilId = b2CreateLiquid( fluidId, &liquid );
	const float root = sqrtf( 2.0f );

	// Without liquid, two across the finest size, as by default
	b2FluidSurfaceDef surfaceDef = b2DefaultFluidSurfaceDef();
	surfaceDef.cellsPerParticle = 2.0f;
	ENSURE_SMALL( b2Fluid_BuildSurface( fluidId, &surfaceDef ).cellSize - 0.05f, 1e-6f );

	// Water of size 0.2 with a few fine drops on the left, and oil at the finest size on the right
	enum
	{
		count = 25
	};
	b2Pos positions[count];
	float sizes[count];
	for ( int i = 0; i < count; ++i )
	{
		positions[i] = (b2Pos){ -3.0f + 0.2f * (float)( i % 5 ), 0.2f * (float)( i / 5 ) };
		sizes[i] = i % 5 == 0 ? 0.1f : 0.2f;
	}
	b2ParticleSpawnDef spawn = b2DefaultParticleSpawnDef();
	spawn.count = count;
	spawn.positions = positions;
	spawn.sizes = sizes;
	ENSURE( b2Liquid_SpawnParticles( waterId, &spawn ) == count );
	for ( int i = 0; i < count; ++i )
	{
		positions[i].x += 6.0f;
		sizes[i] = 0.1f;
	}
	ENSURE( b2Liquid_SpawnParticles( oilId, &spawn ) == count );

	// By the liquids drawn, and by the view, from any origin
	b2FluidSurfaceDef one = surfaceDef;
	one.liquidCount = 1;
	one.liquids = &waterId;
	b2FluidSurface s = b2Fluid_BuildSurface( fluidId, &one );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.partCount == 1 );
	ENSURE_SMALL( s.cellSize - 0.1f, 1e-6f );
	one.liquids = &oilId;
	ENSURE_SMALL( b2Fluid_BuildSurface( fluidId, &one ).cellSize - 0.05f, 1e-6f );
	one = surfaceDef;
	one.origin = (b2Pos){ -3.0f, 0.0f };
	one.view = (b2AABB){ { -1.0f, -1.0f }, { 1.0f, 1.0f } };
	ENSURE_SMALL( b2Fluid_BuildSurface( fluidId, &one ).cellSize - 0.1f, 1e-6f );
	one.origin = (b2Pos){ 3.0f, 0.0f };
	ENSURE_SMALL( b2Fluid_BuildSurface( fluidId, &one ).cellSize - 0.05f, 1e-6f );
	one.origin = (b2Pos){ 0.0f, 50.0f };
	s = b2Fluid_BuildSurface( fluidId, &one );
	ENSURE( s.partCount == 0 );
	ENSURE_SMALL( s.cellSize - 0.05f, 1e-6f );

	// At the finest size it is the default surface. A cell size given wins, and cells have a least size.
	one = surfaceDef;
	one.liquids = &oilId;
	one.liquidCount = 1;
	int vertexCount = b2Fluid_BuildSurface( fluidId, &one ).vertexCount;
	one.cellsPerParticle = 0.0f;
	ENSURE( vertexCount > 0 && b2Fluid_BuildSurface( fluidId, &one ).vertexCount == vertexCount );
	one.cellsPerParticle = 2.0f;
	one.cellSize = 0.07f;
	ENSURE( b2Fluid_BuildSurface( fluidId, &one ).cellSize == 0.07f );
	one.cellSize = 0.0f;
	one.cellsPerParticle = 1000.0f;
	ENSURE( b2Fluid_BuildSurface( fluidId, &one ).cellSize == 0.1f / 16.0f );

	// One particle whose size goes back and forth over the edge between two steps, which is at 0.1 * 2^(1/4) = 0.119. The
	// cell changes with it each time, but not with the last one given, until the size is well past the edge.
	b2FluidRegion all = b2MakeBoxRegion( (b2Pos){ -9.0f, -9.0f }, (b2Pos){ 9.0f, 9.0f } );
	const float tries[6] = { 0.115f, 0.123f, 0.115f, 0.135f, 0.115f, 0.105f };
	const float alone[6] = { 1.0f, root, 1.0f, root, 1.0f, 1.0f };
	const float held[6] = { 1.0f, 1.0f, 1.0f, root, root, 1.0f };
	b2FluidSurfaceDef hold = surfaceDef;
	spawn.count = 1;
	for ( int i = 0; i < 6; ++i )
	{
		b2Fluid_Remove( fluidId, b2_nullLiquidId, all, FLT_MAX );
		sizes[0] = tries[i];
		ENSURE( b2Liquid_SpawnParticles( waterId, &spawn ) == 1 );
		ENSURE_SMALL( b2Fluid_BuildSurface( fluidId, &surfaceDef ).cellSize - 0.05f * alone[i], 1e-6f );
		hold.lastCellSize = b2Fluid_BuildSurface( fluidId, &hold ).cellSize;
		ENSURE_SMALL( hold.lastCellSize - 0.05f * held[i], 1e-6f );
	}
	// A last cell from another setting does not hold it
	hold.lastCellSize = 0.056f;
	ENSURE_SMALL( b2Fluid_BuildSurface( fluidId, &hold ).cellSize - 0.05f, 1e-6f );

	b2DestroyWorld( worldId );
	return 0;
}

// Liquid that sand has partly taken in is drawn as large as what is left of it
static int FluidSurfaceSoaked( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef def = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &def );
	b2LiquidDef water = b2DefaultLiquidDef(), sand = b2MakeSandDef();
	sand.porosity = 0.4f;
	b2LiquidId sandId = b2CreateLiquid( fluidId, &sand ), waterId = b2CreateLiquid( fluidId, &water );
	b2Liquid_SetSoaking( sandId, waterId, 1.0f );
	b2Pos positions[3] = { { 0.0f, 0.0f }, { 1.0f, 0.0f }, { 2.0f, 0.0f } };
	float wetness[3] = { 0.0f, 0.5f, 0.9f };
	b2ParticleSpawnDef spawn = b2DefaultParticleSpawnDef();
	spawn.count = 3;
	spawn.positions = positions;
	spawn.wetness = wetness;
	ENSURE( b2Liquid_SpawnParticles( waterId, &spawn ) == 3 );

	b2FluidSurfaceDef surfaceDef = b2DefaultFluidSurfaceDef();
	surfaceDef.cellSize = 0.0625f * def.particleSpacing;
	b2FluidSurface s = b2Fluid_BuildSurface( fluidId, &surfaceDef );
	ENSURE( SurfaceIsSound( &s ) == 0 && s.loopCount == 3 );
	double areas[3];
	for ( int i = 0; i < 3; ++i )
	{
		b2FluidSurfacePart loop = { waterId, 0, 0, i, 1 };
		areas[(int)( s.points[s.loops[i].firstPoint].x + 0.5f )] = SurfaceArea( &s, &loop, false );
	}
	ENSURE( fabs( areas[1] / areas[0] - 0.5 ) < 0.05 && fabs( areas[2] / areas[0] - 0.1 ) < 0.03 );

	b2DestroyWorld( worldId );
	return 0;
}

// Weightless liquid with nothing round it keeps the momentum it has, none, as its pairs push both ways alike. With a
// block of one size beside one of adaptive sizes, chunks of fine particles alone come between chunks with coarse ones,
// and the pairs across them were once added to one side only.
static int FluidMixedSizes( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2FluidDef fluidDef = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &fluidDef );
	b2LiquidDef liquidDef = b2DefaultLiquidDef();
	b2LiquidId adaptiveId = b2CreateLiquid( fluidId, &liquidDef );
	liquidDef.tuning.adaptiveRatio = 1.0f;
	b2LiquidId uniformId = b2CreateLiquid( fluidId, &liquidDef );
	b2Liquid_SpawnBox( adaptiveId, (b2Pos){ 0.0f, 0.0f }, (b2Pos){ 6.0f, 4.0f }, b2Vec2_zero );
	b2Liquid_SpawnBox( uniformId, (b2Pos){ 10.0f, 0.0f }, (b2Pos){ 22.0f, 4.0f }, b2Vec2_zero );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );

	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	double x = 0.0, y = 0.0, moved = 0.0;
	for ( int i = 0; i < particles.count; ++i )
	{
		if ( particles.liquids[i] == b2Liquid_GetIndex( adaptiveId ) )
		{
			double mass = particles.sizes[i] * particles.sizes[i], vx = particles.velocitiesX[i], vy = particles.velocitiesY[i];
			x += mass * vx;
			y += mass * vy;
			moved += mass * sqrt( vx * vx + vy * vy );
		}
	}
	ENSURE( moved > 0.0 && sqrt( x * x + y * y ) < 0.001 * moved );

	b2DestroyWorld( worldId );
	return 0;
}

// How far a soft body's corners are from where its body carries them, at most, and how many of its triangles are inside out
static float MeasureSoftBodyShape( b2BodyId soft, const b2Vec2* rest, int* turned )
{
	b2Pos points[200];
	int corners[1000];
	int count = b2SoftBody_GetPoints( soft, points, 200 ), cornerCount = b2SoftBody_GetTriangles( soft, corners, 1000 );
	b2WorldTransform transform = b2Body_GetTransform( soft );
	float off = 0.0f;
	for ( int i = 0; i < count; ++i )
	{
		off = b2MaxFloat( off, b2Distance( b2InvRotateVector( transform.q, b2SubPos( points[i], transform.p ) ), rest[i] ) );
	}
	*turned = 0;
	for ( int i = 0; i < cornerCount; i += 3 )
	{
		b2Pos a = points[corners[i]];
		*turned += b2Cross( b2SubPos( points[corners[i + 1]], a ), b2SubPos( points[corners[i + 2]], a ) ) <= 0.0f ? 1 : 0;
	}
	return off;
}

// A weight swung round a hook on a firm soft strip, between two hinges. Nothing drives it, so it may only slow down.
static int FluidSoftBodySwing( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	worldDef.gravity = b2Vec2_zero;
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId hook = b2CreateBody( worldId, &bodyDef );

	b2Pos corners[] = { { -0.1f, -0.1f }, { 3.4f, -0.1f }, { 3.4f, 0.1f }, { -0.1f, 0.1f } };
	b2SoftBodyDef def = b2DefaultSoftBodyDef();
	def.points = corners;
	def.count = 4;
	def.stiffness = 0.0f;
	def.firmness = 400000.0f;
	def.density = 4.0f;
	b2BodyId strip = b2CreateSoftBody( worldId, &def );

	bodyDef.type = b2_dynamicBody;
	bodyDef.position = (b2Pos){ 3.3f, 0.0f };
	b2BodyId weight = b2CreateBody( worldId, &bodyDef );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	shapeDef.density = 6.0f;
	shapeDef.filter.maskBits = 0;
	b2Circle circle = { b2Vec2_zero, 0.4f };
	b2CreateCircleShape( weight, &shapeDef, &circle );

	b2BodyId bodies[] = { hook, strip, weight };
	for ( int i = 0; i < 2; ++i )
	{
		b2Pos pivot = { i == 0 ? 0.0f : 3.3f, 0.0f };
		b2RevoluteJointDef jointDef = b2DefaultRevoluteJointDef();
		jointDef.base.bodyIdA = bodies[i];
		jointDef.base.bodyIdB = bodies[i + 1];
		jointDef.base.localFrameA.p = b2Body_GetLocalPoint( bodies[i], pivot );
		jointDef.base.localFrameB.p = b2Body_GetLocalPoint( bodies[i + 1], pivot );
		b2CreateRevoluteJoint( worldId, &jointDef );
		b2Vec2 arm = b2SubPos( b2Body_GetPosition( bodies[i + 1] ), b2Pos_zero );
		b2Body_SetLinearVelocity( bodies[i + 1], b2CrossSV( 12.0f, arm ) );
		b2Body_SetAngularVelocity( bodies[i + 1], 12.0f );
	}

	float start = b2Length( b2Body_GetLinearVelocity( weight ) );
	for ( int i = 0; i < 600; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	float end = b2Length( b2Body_GetLinearVelocity( weight ) );
	ENSURE( 1.0f < end && end < start );
	b2DestroyWorld( worldId );
	return 0;
}

// A soft body on another, both on a platform, come to rest in their shape and sleep. Each is a body to push, and what touches
// one that sleeps or is taken from under it wakes it.
static int FluidSoftBodies( void )
{
	b2WorldDef worldDef = b2DefaultWorldDef();
	b2WorldId worldId = b2CreateWorld( &worldDef );
	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon box = b2MakeOffsetBox( 10.0f, 0.5f, (b2Vec2){ 0.0f, -0.5f }, b2Rot_identity );
	bodyDef.type = b2_kinematicBody;
	b2BodyId platform = b2CreateBody( worldId, &bodyDef );
	b2CreatePolygonShape( platform, &shapeDef, &box );

	b2BodyId softBodies[2];
	b2Vec2 rest[2][200];
	for ( int i = 0; i < 2; ++i )
	{
		float y = 0.1f + 0.8f * (float)i;
		b2Pos corners[] = { { -0.4f, y }, { 0.4f, y }, { 0.4f, y + 0.6f }, { -0.4f, y + 0.6f } };
		b2SoftBodyDef def = b2DefaultSoftBodyDef();
		def.points = corners;
		def.count = 4;
		softBodies[i] = b2CreateSoftBody( worldId, &def );
		ENSURE( b2Body_IsSoft( softBodies[i] ) && b2Body_IsSoft( platform ) == false );
		ENSURE( fabsf( b2Body_GetMass( softBodies[i] ) - 0.48f * def.density ) < 1e-3f * def.density );
		b2Pos points[200];
		int count = b2SoftBody_GetPoints( softBodies[i], points, 200 );
		ENSURE( 8 < count && count <= 200 );
		for ( int k = 0; k < count; ++k )
		{
			rest[i][k] = b2SubPos( points[k], b2Body_GetPosition( softBodies[i] ) );
		}
	}
	for ( int i = 0; i < 900 && b2Body_IsAwake( softBodies[0] ); ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Body_IsAwake( softBodies[0] ) == false && b2Body_IsAwake( softBodies[1] ) == false );
	float apart = b2SubPos( b2Body_GetPosition( softBodies[1] ), b2Body_GetPosition( softBodies[0] ) ).y;
	ENSURE( 0.55f < apart && apart < 0.61f );
	int turned;
	ENSURE( MeasureSoftBodyShape( softBodies[0], rest[0], &turned ) < 0.03f && turned == 0 );
	ENSURE( MeasureSoftBodyShape( softBodies[1], rest[1], &turned ) < 0.03f && turned == 0 );

	// A push moves it as it would a rigid body, and wakes the one it rests on
	float mass = b2Body_GetMass( softBodies[1] );
	b2Body_ApplyLinearImpulseToCenter( softBodies[1], (b2Vec2){ 0.0f, 3.0f * mass }, true );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Body_IsAwake( softBodies[0] ) && fabsf( b2Body_GetLinearVelocity( softBodies[1] ).y - 3.0f + 10.0f / 60.0f ) < 0.05f );
	for ( int i = 0; i < 1200 && b2Body_IsAwake( softBodies[0] ); ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Body_IsAwake( softBodies[0] ) == false );

	// What falls on a pile that sleeps wakes it, and so does losing what it stands on
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = b2OffsetPos( b2Body_GetPosition( softBodies[1] ), (b2Vec2){ 0.0f, 0.8f } );
	b2BodyId crate = b2CreateBody( worldId, &bodyDef );
	box = b2MakeBox( 0.2f, 0.2f );
	b2CreatePolygonShape( crate, &shapeDef, &box );
	for ( int i = 0; i < 40; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Body_IsAwake( softBodies[1] ) );
	ENSURE( b2SubPos( b2Body_GetPosition( crate ), b2Body_GetPosition( softBodies[1] ) ).y > 0.4f );
	b2DestroyBody( crate );
	for ( int i = 0; i < 1200 && b2Body_IsAwake( softBodies[0] ); ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	ENSURE( b2Body_IsAwake( softBodies[0] ) == false );
	b2DestroyBody( softBodies[0] );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( b2Body_IsAwake( softBodies[1] ) );

	// A joint pulls it to where it holds a rigid body
	b2DistanceJointDef jointDef = b2DefaultDistanceJointDef();
	jointDef.base.bodyIdA = platform;
	jointDef.base.bodyIdB = softBodies[1];
	jointDef.base.localFrameA.p = (b2Vec2){ 0.0f, 3.0f };
	jointDef.restLength = 1.0f;
	b2JointId joint = b2CreateDistanceJoint( worldId, &jointDef );
	for ( int i = 0; i < 60; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	float length = b2Length( b2SubPos( b2Body_GetPosition( softBodies[1] ), (b2Pos){ 0.0f, 3.0f } ) );
	ENSURE( fabsf( length - 1.0f ) < 0.02f );
	b2DestroyJoint( joint );

	// A hinge holds the spot it is anchored at, so a strip between two of them stretches under a weight, and lets go of nothing
	b2Pos strip[] = { { 5.9f, 4.0f }, { 6.1f, 4.0f }, { 6.1f, 6.0f }, { 5.9f, 6.0f } };
	b2SoftBodyDef stripDef = b2DefaultSoftBodyDef();
	stripDef.points = strip;
	stripDef.count = 4;
	stripDef.stiffness = 0.0f;
	b2BodyId band = b2CreateSoftBody( worldId, &stripDef );
	bodyDef = b2DefaultBodyDef();
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = (b2Pos){ 6.0f, 4.1f };
	b2BodyId weight = b2CreateBody( worldId, &bodyDef );
	b2Circle circle = { b2Vec2_zero, 0.2f };
	b2CreateCircleShape( weight, &shapeDef, &circle );
	b2JointId hinges[2];
	for ( int i = 0; i < 2; ++i )
	{
		// The soft body as either body of the joint
		b2Pos pivot = { 6.0f, i == 0 ? 5.9f : 4.1f };
		b2RevoluteJointDef hingeDef = b2DefaultRevoluteJointDef();
		hingeDef.base.bodyIdA = i == 0 ? platform : band;
		hingeDef.base.bodyIdB = i == 0 ? band : weight;
		hingeDef.base.localFrameA.p = b2Body_GetLocalPoint( hingeDef.base.bodyIdA, pivot );
		hingeDef.base.localFrameB.p = b2Body_GetLocalPoint( hingeDef.base.bodyIdB, pivot );
		hinges[i] = b2CreateRevoluteJoint( worldId, &hingeDef );
	}
	float lowest = 0.0f;
	for ( int i = 0; i < 120; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
		lowest = b2MinFloat( lowest, (float)b2Body_GetPosition( weight ).y - 4.1f );
		ENSURE( b2Joint_GetLinearSeparation( hinges[0] ) < 0.005f && b2Joint_GetLinearSeparation( hinges[1] ) < 0.005f );
	}
	ENSURE( -2.0f < lowest && lowest < -0.05f );
	b2DestroyBody( weight );
	b2DestroyBody( band );

	// It can be put elsewhere as it is
	b2Body_SetTransform( softBodies[1], (b2WorldTransform){ { 3.0f, 2.0f }, b2MakeRot( 1.0f ) } );
	ENSURE( MeasureSoftBodyShape( softBodies[1], rest[1], &turned ) < 0.05f );
	b2World_Step( worldId, 1.0f / 60.0f, 4 );
	ENSURE( MeasureSoftBodyShape( softBodies[1], rest[1], &turned ) < 0.05f && turned == 0 );
	ENSURE( b2Length( b2SubPos( b2Body_GetPosition( softBodies[1] ), (b2Pos){ 3.0f, 2.0f } ) ) < 0.1f );

	// One put in the middle of liquid is left by all of it, and not only by what its outermost triangles push out
	b2FluidDef fluidDef = b2DefaultFluidDef();
	b2FluidId fluidId = b2CreateFluid( worldId, &fluidDef );
	b2LiquidDef liquidDef = b2DefaultLiquidDef();
	b2LiquidId liquidId = b2CreateLiquid( fluidId, &liquidDef );
	b2Liquid_SpawnBox( liquidId, (b2Pos){ -8.0f, 0.1f }, (b2Pos){ -5.0f, 1.5f }, b2Vec2_zero );
	b2Pos wide[] = { { -0.7f, 3.0f }, { 0.7f, 3.0f }, { 0.7f, 4.0f }, { -0.7f, 4.0f } };
	b2SoftBodyDef wideDef = b2DefaultSoftBodyDef();
	wideDef.points = wide;
	wideDef.count = 4;
	b2BodyId wet = b2CreateSoftBody( worldId, &wideDef );
	b2Body_SetTransform( wet, (b2WorldTransform){ { -6.5f, 0.8f }, b2Rot_identity } );
	for ( int i = 0; i < 20; ++i )
	{
		b2World_Step( worldId, 1.0f / 60.0f, 4 );
	}
	b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
	b2WorldTransform place = b2Body_GetTransform( wet );
	int near = 0;
	for ( int i = 0; i < particles.count; ++i )
	{
		b2Vec2 p = b2InvRotateVector( place.q, b2SubPos( particles.positions[i], place.p ) );
		ENSURE( fabsf( p.x ) > 0.65f || fabsf( p.y ) > 0.45f );
		near += fabsf( p.x ) < 1.0f && fabsf( p.y ) < 0.8f ? 1 : 0;
	}
	ENSURE( near > 10 );
	b2DestroyWorld( worldId );
	return 0;
}

int FluidTest( void )
{
	RUN_SUBTEST( FluidLifetime );
	RUN_SUBTEST( FluidParticles );
	RUN_SUBTEST( FluidState );
	RUN_SUBTEST( FluidSpawnAndRemove );
	RUN_SUBTEST( FluidSpawnPreview );
	RUN_SUBTEST( FluidSleepInCorners );
	RUN_SUBTEST( FluidSpawnOutline );
	RUN_SUBTEST( FluidSoftBodies );
	RUN_SUBTEST( FluidSoftBodySwing );
	RUN_SUBTEST( FluidPush );
	RUN_SUBTEST( FluidFilter );
	RUN_SUBTEST( FluidFilterApart );
	RUN_SUBTEST( FluidFilterWakes );
	RUN_SUBTEST( FluidFilterSand );
	RUN_SUBTEST( FluidWakeFiled );
	RUN_SUBTEST( FluidCrowdedSprings );
	RUN_SUBTEST( FluidAdaptiveGravity );
	RUN_SUBTEST( FluidCoarsenSpawns );
	RUN_SUBTEST( FluidSpawnParticles );
	RUN_SUBTEST( FluidSpringsSwitchedOn );
	RUN_SUBTEST( FluidSpawnSprings );
	RUN_SUBTEST( FluidMemory );
	RUN_SUBTEST( FluidLateAdaptive );
	RUN_SUBTEST( FluidThinWall );
	RUN_SUBTEST( FluidFarStray );
	RUN_SUBTEST( FluidHashAcrossWorlds );
	RUN_SUBTEST( FluidInvalidDefs );
	RUN_SUBTEST( FluidRegions );
	RUN_SUBTEST( FluidIdleDrain );
	RUN_SUBTEST( FluidPump );
	RUN_SUBTEST( FluidEmitterOnBody );
	RUN_SUBTEST( FluidLengthUnits );
	RUN_SUBTEST( FluidWetFriction );
	RUN_SUBTEST( FluidWallTable );
	RUN_SUBTEST( FluidSizeSteps );
	RUN_SUBTEST( FluidMixedSizes );
	RUN_SUBTEST( FluidSearchSubSteps );
	RUN_SUBTEST( FluidSand );
	RUN_SUBTEST( FluidSleepingLayers );
	RUN_SUBTEST( FluidDrawParticles );
	RUN_SUBTEST( FluidSurface );
	RUN_SUBTEST( FluidSurfaceCorners );
	RUN_SUBTEST( FluidSurfaceCells );
	RUN_SUBTEST( FluidSurfaceSoaked );
	return 0;
}
