// SPDX-License-Identifier: MIT
#include "scene.h"

#include "box2d/math_functions.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>

static b2BodyId Track( LabScene* scene, b2BodyId body )
{
	if ( scene->bodyCount < LAB_MAX_BODIES )
	{
		scene->bodies[scene->bodyCount++] = body;
	}
	return body;
}

static b2BodyId AddBody( LabScene* scene, b2WorldId worldId, b2BodyType type, float x, float y )
{
	b2BodyDef def = b2DefaultBodyDef();
	def.type = type;
	def.position = (b2Pos){ x, y };
	return Track( scene, b2CreateBody( worldId, &def ) );
}

static void AddBox( b2BodyId body, float x, float y, float halfWidth, float halfHeight, float angle, float density )
{
	b2Polygon box = b2MakeOffsetBox( halfWidth, halfHeight, (b2Vec2){ x, y }, b2MakeRot( angle ) );
	b2ShapeDef def = b2DefaultShapeDef();
	def.density = density;
	b2CreatePolygonShape( body, &def, &box );
}

// A thick plank between two points, so that fast particles cannot cross it in one substep
static void AddPlank( b2BodyId body, b2Vec2 a, b2Vec2 b, float halfThickness )
{
	b2Vec2 c = b2MulSV( 0.5f, b2Add( a, b ) );
	b2Vec2 d = b2Sub( b, a );
	AddBox( body, c.x, c.y, 0.5f * b2Length( d ), halfThickness, b2Atan2( d.y, d.x ), 0.0f );
}

static b2BodyId AddCrate( LabScene* scene, b2WorldId worldId, float x, float y, float halfSize, float density )
{
	b2BodyId body = AddBody( scene, worldId, b2_dynamicBody, x, y );
	AddBox( body, 0.0f, 0.0f, halfSize, halfSize, 0.0f, density );
	return body;
}

// A wheel of flat blades on a hub, joined to another body at the given point
static b2BodyId AddWheel( LabScene* scene, b2WorldId worldId, b2BodyId anchorBody, b2Vec2 worldPoint, float radius, int blades,
						  float density, bool motor, float speed, float torque )
{
	b2BodyId wheel = AddBody( scene, worldId, b2_dynamicBody, worldPoint.x, worldPoint.y );
	b2Circle hub = { { 0.0f, 0.0f }, 0.2f * radius };
	b2ShapeDef def = b2DefaultShapeDef();
	def.density = density;
	b2CreateCircleShape( wheel, &def, &hub );
	for ( int i = 0; i < blades; ++i )
	{
		float angle = 2.0f * B2_PI * (float)i / (float)blades;
		float middle = 0.6f * radius;
		AddBox( wheel, middle * cosf( angle ), middle * sinf( angle ), 0.4f * radius, 0.05f * radius, angle, density );
	}

	b2RevoluteJointDef joint = b2DefaultRevoluteJointDef();
	joint.base.bodyIdA = anchorBody;
	joint.base.bodyIdB = wheel;
	joint.base.localFrameA.p = b2Body_GetLocalPoint( anchorBody, (b2Pos){ worldPoint.x, worldPoint.y } );
	joint.enableMotor = motor;
	joint.motorVelocity = speed;
	joint.maxMotorTorque = torque;
	scene->joint = b2CreateRevoluteJoint( worldId, &joint );
	return wheel;
}

// The category of the Paddle Boat's liquid, which the arm's filter leaves out
#define LAB_BOAT_LIQUID ( (uint64_t)2 )

#define LAB_WHEEL_GAP 0.8f
#define LAB_WHEEL_SINK_END 22.0f
#define LAB_WHEEL_MOUTH 1.2f

LabDef LabDefaultDef( void )
{
	return ( LabDef ){ b2DefaultFluidDef(), b2DefaultLiquidDef(), b2DefaultSoftBodyDef() };
}

// The world's fluid, with the scene's first liquid in it
static b2FluidId CreateFluid( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2FluidId fluid = b2CreateFluid( worldId, &def->fluid );
	scene->liquids[0] = b2CreateLiquid( fluid, &def->liquid );
	return fluid;
}

static b2FluidId AddLiquid( b2WorldId worldId, LabScene* scene, const LabDef* def, b2Vec2 lower, b2Vec2 upper )
{
	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2Liquid_SpawnBox( scene->liquids[0], b2ToPos( lower ), b2ToPos( upper ), b2Vec2_zero );
	return fluid;
}

// A pump's outlet: an emitter across the mouth from point1 to point2, with nothing to pour until the pump takes some
static void AddPump( LabScene* scene, b2Vec2 point1, b2Vec2 point2, b2Vec2 velocity )
{
	b2EmitterDef outlet = b2DefaultEmitterDef();
	outlet.point1 = b2ToPos( point1 );
	outlet.point2 = b2ToPos( point2 );
	outlet.velocity = velocity;
	outlet.supply = 0.0f;
	scene->emitter = b2CreateEmitter( scene->liquids[0], &outlet );
}

// All the liquid in the scene, as area at rest
static float LiquidArea( b2FluidId fluid )
{
	return b2Fluid_Measure( fluid, b2_nullLiquidId, b2MakeBoxRegion( (b2Pos){ -1e6f, -1e6f }, (b2Pos){ 1e6f, 1e6f } ) ).area;
}

// Fills the pump's pipe from the sump, so that the outlet runs at its own speed while the sump can feed it. The pipe is
// the area it holds, which has to be more than a step's flow and the coarsest particle in the sump. Returns what it took.
static b2FluidAmount Pump( LabScene* scene, b2FluidId fluid, b2AABB sump, float pipe )
{
	b2FluidRegion region = b2MakeBoxRegion( b2ToPos( sump.lowerBound ), b2ToPos( sump.upperBound ) );
	b2EmitterDef outlet = b2Emitter_GetDef( scene->emitter );
	b2FluidAmount taken = b2Fluid_Remove( fluid, b2_nullLiquidId, region, pipe - outlet.supply );
	outlet.supply += taken.area;
	b2Emitter_SetDef( scene->emitter, &outlet );
	return taken;
}

// About how high Sand Mountain's heap ends up, which the rest of the scene goes by
#define LAB_HEAP_HEIGHT 25.0f
#define LAB_HEAP_RATIO 40.0f

LabScene LabDefaultScene( LabSceneType type )
{
	LabScene s = { 0 };
	s.type = type;
	s.viewCenter = (b2Vec2){ 0.0f, 7.0f };
	s.viewHalfWidth = 13.0f;
	switch ( type )
	{
		case lab_tank:
			s.name = "Tank";
			s.tankWidth = 24.0f;
			s.tankHeight = 12.0f;
			s.liquidWidth = 10.0f;
			s.liquidHeight = 8.0f;
			s.crateCount = 5;
			s.crateHalfSize = 0.6f;
			break;

		case lab_hole:
			s.name = "Hole And Slopes";
			s.viewCenter = (b2Vec2){ 0.0f, 9.0f };
			s.viewHalfWidth = 12.0f;
			s.controlLabel = "Hole width";
			s.control = 0.8f;
			s.controlMin = 0.3f;
			s.controlMax = 3.0f;
			s.controlRebuilds = true;
			break;

		case lab_boat:
			s.name = "Paddle Boat";
			s.viewCenter = (b2Vec2){ 0.0f, 3.0f };
			s.viewHalfWidth = 32.0f;
			s.controlLabel = "Paddle speed";
			s.control = -5.0f;
			s.controlMin = -12.0f;
			s.controlMax = 12.0f;
			break;

		case lab_drum:
			s.name = "Rotating Tank";
			s.viewCenter = (b2Vec2){ 0.0f, 8.0f };
			s.viewHalfWidth = 11.0f;
			s.controlLabel = "Rotation";
			s.control = 0.5f;
			s.controlMin = -3.0f;
			s.controlMax = 3.0f;
			break;

		case lab_wheel:
			s.name = "Water Wheel";
			s.viewCenter = (b2Vec2){ 6.0f, 4.7f };
			s.viewHalfWidth = 13.0f;
			s.controlLabel = "Flow (m^2/s)";
			s.control = 5.3f;
			s.controlMin = 0.0f;
			s.controlMax = 10.0f;
			break;

		case lab_waves:
			s.name = "Wave Maker";
			s.viewCenter = (b2Vec2){ 0.0f, 3.0f };
			s.viewHalfWidth = 24.0f;
			s.controlLabel = "Piston travel";
			s.control = 3.0f;
			s.controlMin = 0.0f;
			s.controlMax = 3.0f;
			break;

		case lab_splash:
			s.name = "Splash";
			s.viewCenter = (b2Vec2){ 0.0f, 6.0f };
			s.viewHalfWidth = 12.0f;
			s.controlLabel = "Ball density";
			s.control = 0.7f;
			s.controlMin = 0.005f;
			s.controlMax = 4.0f;
			s.controlRebuilds = true;
			break;

		case lab_drain:
			s.name = "Deep Drain";
			s.viewCenter = (b2Vec2){ 0.0f, 9.0f };
			s.viewHalfWidth = 14.0f;
			s.controlLabel = "Hole width";
			s.control = 0.8f;
			s.controlMin = 0.3f;
			s.controlMax = 3.0f;
			s.controlRebuilds = true;
			break;

		case lab_pool:
			s.name = "Deep Pool";
			s.viewCenter = (b2Vec2){ 0.0f, 10.0f };
			s.viewHalfWidth = 14.0f;
			s.controlLabel = "Pool depth";
			s.control = 10.0f;
			s.controlMin = 5.0f;
			s.controlMax = 100.0f;
			s.controlRebuilds = true;
			break;

		case lab_drop:
			s.name = "Drop";
			s.viewCenter = (b2Vec2){ 0.0f, 5.0f };
			s.viewHalfWidth = 6.0f;
			s.controlLabel = "Gravity";
			s.control = 1.0f;
			s.controlMin = 0.0f;
			s.controlMax = 1.0f;
			break;

		case lab_chain:
			s.name = "Chain Bowl";
			s.viewCenter = (b2Vec2){ 0.0f, 4.0f };
			s.viewHalfWidth = 7.5f;
			break;

		case lab_layers:
			s.name = "Three Liquids";
			s.viewCenter = (b2Vec2){ 0.0f, 4.5f };
			s.viewHalfWidth = 9.0f;
			s.controlLabel = "Cohesion between";
			s.control = 0.0f;
			s.controlMin = 0.0f;
			s.controlMax = 0.3f;
			break;

		case lab_tap:
			s.name = "Dripping Tap";
			s.viewCenter = (b2Vec2){ 0.0f, 4.8f };
			s.viewHalfWidth = 5.0f;
			s.controlLabel = "Nozzle width";
			s.control = 0.4f;
			s.controlMin = 0.2f;
			s.controlMax = 0.8f;
			s.controlRebuilds = true;
			break;

		case lab_lava:
			s.name = "Lava Lamp";
			s.viewCenter = (b2Vec2){ 0.0f, 4.0f };
			s.viewHalfWidth = 4.5f;
			s.controlLabel = "Swap every (s)";
			s.control = 10.0f;
			s.controlMin = 2.0f;
			s.controlMax = 20.0f;
			break;

		case lab_space:
			s.name = "Zero-G Drops";
			s.viewCenter = (b2Vec2){ 0.0f, 0.0f };
			s.viewHalfWidth = 6.5f;
			s.controlLabel = "Drop speed";
			s.control = 0.8f;
			s.controlMin = 0.0f;
			s.controlMax = 4.0f;
			s.controlRebuilds = true;
			break;

		case lab_plunge:
			s.name = "Drop Into Pool";
			s.viewCenter = (b2Vec2){ 0.0f, 3.5f };
			s.viewHalfWidth = 4.5f;
			s.controlLabel = "Drop size";
			s.control = 1.2f;
			s.controlMin = 0.4f;
			s.controlMax = 2.0f;
			break;

		case lab_mercury:
			s.name = "Quicksilver";
			s.viewCenter = (b2Vec2){ 0.0f, 2.0f };
			s.viewHalfWidth = 3.5f;
			s.color[0] = 175.0f;
			s.color[1] = 180.0f;
			s.color[2] = 190.0f;
			break;

		case lab_slime:
			s.name = "Slime Stairs";
			s.viewCenter = (b2Vec2){ 0.0f, 2.5f };
			s.viewHalfWidth = 3.5f;
			s.color[0] = 90.0f;
			s.color[1] = 200.0f;
			s.color[2] = 70.0f;
			break;

		case lab_softBodies:
			s.name = "Soft Bodies";
			s.viewCenter = (b2Vec2){ 0.0f, 3.0f };
			s.viewHalfWidth = 4.0f;
			break;

		case lab_jelly:
			s.name = "Jelly And Dough";
			s.viewCenter = (b2Vec2){ 0.0f, 3.5f };
			s.viewHalfWidth = 4.5f;
			break;

		case lab_basin:
			s.name = "Overflowing Basin";
			s.viewCenter = (b2Vec2){ 0.75f, 2.5f };
			s.viewHalfWidth = 5.0f;
			s.controlLabel = "Tap speed";
			s.control = 2.5f;
			s.controlMin = 0.0f;
			s.controlMax = 6.0f;
			break;

		case lab_sprinkler:
			s.name = "Sprinkler";
			s.viewCenter = (b2Vec2){ 0.0f, 3.0f };
			s.viewHalfWidth = 6.0f;
			s.controlLabel = "Spin speed";
			s.control = 3.0f;
			s.controlMin = -8.0f;
			s.controlMax = 8.0f;
			break;

		case lab_tanks:
			s.name = "Far Tanks";
			s.viewCenter = (b2Vec2){ 0.0f, 6.0f };
			s.viewHalfWidth = 28.0f;
			s.controlLabel = "Gap";
			s.control = 10.0f;
			s.controlMin = 2.0f;
			s.controlMax = 2000.0f;
			s.controlRebuilds = true;
			break;

		case lab_tiles:
			s.name = "Tile Floor";
			s.viewCenter = (b2Vec2){ 0.0f, 3.5f };
			s.viewHalfWidth = 9.0f;
			s.tankWidth = 16.0f;
			s.floorTiles = 32;
			break;

		case lab_blade:
			s.name = "Spinning Blade";
			s.viewCenter = (b2Vec2){ 0.0f, 4.0f };
			s.viewHalfWidth = 7.0f;
			s.controlLabel = "Spin speed";
			s.control = 10.0f;
			s.controlMin = -15.0f;
			s.controlMax = 15.0f;
			break;

		case lab_sand:
			s.name = "Sand Pit";
			s.viewCenter = (b2Vec2){ 0.0f, 4.0f };
			s.viewHalfWidth = 9.0f;
			s.color[0] = 205.0f;
			s.color[1] = 165.0f;
			s.color[2] = 95.0f;
			s.controlLabel = "Friction angle";
			s.control = 35.0f;
			s.controlMin = 0.0f;
			s.controlMax = 60.0f;
			break;

		case lab_damp:
			s.name = "Damp Sand";
			s.viewCenter = (b2Vec2){ 0.0f, 2.2f };
			s.viewHalfWidth = 7.5f;
			s.color[0] = 175.0f;
			s.color[1] = 130.0f;
			s.color[2] = 70.0f;
			s.controlLabel = "Dampness (cohesion)";
			s.control = 0.1f;
			s.controlMin = 0.0f;
			s.controlMax = 0.15f;
			break;

		case lab_soak:
			s.name = "Soaking Sand";
			s.viewCenter = (b2Vec2){ 0.0f, 1.5f };
			s.viewHalfWidth = 5.2f;
			s.color[0] = 235.0f;
			s.color[1] = 200.0f;
			s.color[2] = 130.0f;
			s.controlLabel = "First water, m^2";
			s.control = 0.3f;
			s.controlMin = 0.0f;
			s.controlMax = 0.8f;
			s.controlRebuilds = true;
			break;

		case lab_vat:
			s.name = "Honey Tank";
			s.viewCenter = (b2Vec2){ 0.0f, 1.9f };
			s.viewHalfWidth = 4.4f;
			s.color[0] = 240.0f;
			s.color[1] = 170.0f;
			s.color[2] = 50.0f;
			s.controlLabel = "Hole width";
			s.control = 0.36f;
			s.controlMin = 0.1f;
			s.controlMax = 0.8f;
			s.controlRebuilds = true;
			// From the plate to the hole, and the honey kept in the tank
			s.tankHeight = 2.0f;
			s.liquidHeight = 0.7f;
			break;

		case lab_heap:
			s.name = "Sand Mountain";
			s.viewCenter = (b2Vec2){ 0.0f, 1.25f * LAB_HEAP_HEIGHT };
			s.viewHalfWidth = 2.6f * LAB_HEAP_HEIGHT;
			s.color[0] = 205.0f;
			s.color[1] = 165.0f;
			s.color[2] = 95.0f;
			s.controlLabel = "Friction angle";
			s.control = 35.0f;
			s.controlMin = 0.0f;
			s.controlMax = 60.0f;
			break;

		case lab_beach:
			s.name = "Sand And Water";
			s.viewCenter = (b2Vec2){ 0.0f, 3.0f };
			s.viewHalfWidth = 7.0f;
			s.color[0] = 205.0f;
			s.color[1] = 165.0f;
			s.color[2] = 95.0f;
			break;

		default:
			break;
	}
	return s;
}

// Liquids with cohesion of their own keep adhesion at 0.05, water's until 2026-11-30 (findings section 90)
void LabSceneSettings( LabSceneType type, LabDef* def )
{
	switch ( type )
	{
		case lab_boat:
			// Its own category, so that the arm can let it through (CreateBoat)
			def->liquid.categoryBits = LAB_BOAT_LIQUID;
			break;

		case lab_tap:
			// Thick enough that the stream breaks into drops. From about 0.15 the liquid holds in the nozzle like a gel.
			def->liquid.cohesion = 0.1f;
			def->liquid.adhesion = 0.05f;
			break;

		case lab_jelly:
			// Liquid 0 is the jelly: springs that keep their rest length, so it springs back. All one size, which shows
			// the springs best; the dough copies it.
			def->liquid.springStiffness = 10000.0f;
			def->liquid.plasticity = 0.0f;
			def->liquid.formSpringsAfterSpawn = false;
			def->liquid.tuning.adaptiveRatio = 1.0f;
			// Friction 0.7 for both, against water's 0.1, at which they slid across the floor like soap: two lumps of
			// dough a crate split off glided apart at 3.5 cm/s for over a minute, until a wall or the jelly stopped
			// them (findings section 57). At 1 the jelly bounced about the tank.
			def->liquid.friction = 0.7f;
			break;

		case lab_slime:
			// Thick, sticky and slow, and all one size
			def->liquid = b2MakeSlimeDef();
			def->liquid.tuning.adaptiveRatio = 1.0f;
			break;

		case lab_mercury:
			// Mercury is 13.6 times as dense as water. Higher cohesion leaves its surface in lumps, and the sunk block
			// jitters on the floor.
			def->liquid = b2MakeMercuryDef();
			break;

		case lab_plunge:
			// All one size, since each drop is laid out at the finest size
			def->liquid.tuning.adaptiveRatio = 1.0f;
			break;

		case lab_space:
			// No weight, thick, and all one size, since giving the drops a start speed lays them out at the finest size
			def->liquid.gravityScale = 0.0f;
			def->liquid.cohesion = 0.2f;
			def->liquid.adhesion = 0.05f;
			def->liquid.tuning.adaptiveRatio = 1.0f;
			break;

		case lab_drop:
			// Thicker than water, so the drop holds together and shows its tension
			def->liquid.cohesion = 0.2f;
			def->liquid.adhesion = 0.05f;
			break;

		case lab_sand:
		case lab_beach:
			def->liquid = b2MakeSandDef();
			break;

		case lab_damp:
			// The water between damp grains pulls them together, and what they press on each other with then holds a shear
			// stress with no weight on it. The pull packs them, so they spawn tighter than dry sand.
			def->liquid = b2MakeSandDef();
			def->liquid.cohesion = 0.1f;
			def->liquid.tuning.spawnSpacing = 1.05f;
			break;

		case lab_vat:
			def->liquid = b2MakeHoneyDef();
			def->fluid.particleSpacing = 0.04f;
			break;

		case lab_soak:
			// Dry at first, and damp sand's pull once it has taken water in
			def->liquid = b2MakeSandDef();
			def->liquid.porosity = 0.4f;
			def->liquid.cohesion = 0.1f;
			def->fluid.particleSpacing = 0.06f;
			break;

		case lab_heap:
			def->liquid = b2MakeSandDef();
			// Grains grow with depth several times as fast as the default liquid's, so a few thousand do for some 200,000 of
			// the finest. With 40 reached at 40 m rather than 53 thin slides ran down the finished heap for minutes, and at
			// twice that the grains jammed in the hopper's mouth.
			def->liquid.tuning.adaptiveRatio = LAB_HEAP_RATIO;
			def->fluid.adaptiveDepth = 53.0f;
			break;

		default:
			break;
	}
}

// The tank's floor, from -halfWidth to halfWidth with its top at 0: one box, a row of boxes, a chain or plain segments
static void AddFloor( LabScene* scene, b2BodyId body, float halfWidth, float halfHeight )
{
	int n = scene->floorTiles < 0 ? -scene->floorTiles : scene->floorTiles;
	n = n < LAB_MAX_SEAMS ? n : LAB_MAX_SEAMS;
	scene->seamCount = 0;
	if ( n == 0 )
	{
		AddBox( body, 0.0f, -halfHeight, halfWidth, halfHeight, 0.0f, 0.0f );
		return;
	}

	static const float widths[] = { 2.0f, 1.0f, 0.5f, 1.5f };
	float total = 0.0f;
	for ( int i = 0; i < n; ++i )
	{
		total += scene->floorMixed ? widths[i % 4] : 1.0f;
	}

	b2Vec2 points[LAB_MAX_SEAMS + 1];
	float x = -halfWidth;
	points[0] = (b2Vec2){ x, 0.0f };
	for ( int i = 0; i < n; ++i )
	{
		float width = 2.0f * halfWidth * ( scene->floorMixed ? widths[i % 4] : 1.0f ) / total;
		float next = i == n - 1 ? halfWidth : x + width;
		if ( scene->floorTiles > 0 )
		{
			AddBox( body, 0.5f * ( x + next ), -halfHeight, 0.5f * ( next - x ), halfHeight, 0.0f, 0.0f );
		}
		if ( i > 0 )
		{
			scene->seamX[scene->seamCount++] = x;
		}
		x = next;
		points[i + 1] = (b2Vec2){ x, 0.0f };
	}

	if ( scene->floorTiles < 0 && scene->floorSegments )
	{
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		for ( int i = 0; i < n; ++i )
		{
			b2Segment segment = { points[i], points[i + 1] };
			b2CreateSegmentShape( body, &shapeDef, &segment );
		}
	}
	else if ( scene->floorTiles < 0 )
	{
		// Chains collide on their right side, so the points run from right to left
		for ( int i = 0; i < ( n + 1 ) / 2; ++i )
		{
			b2Vec2 swap = points[i];
			points[i] = points[n - i];
			points[n - i] = swap;
		}
		b2ChainDef chain = b2DefaultChainDef();
		chain.points = points;
		chain.pointCount = n + 1;
		chain.ghost1 = (b2Vec2){ halfWidth + 1.0f, 0.0f };
		chain.ghost2 = (b2Vec2){ -halfWidth - 1.0f, 0.0f };
		b2CreateChain( body, &chain );
	}
}

static b2FluidId CreateTank( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	static const float densities[] = { 0.5f, 0.25f, 0.75f, 0.1f, 2.0f };
	for ( int i = 0; i < scene->crateCount; ++i )
	{
		AddCrate( scene, worldId, 2.0f + 2.0f * (float)( i % 5 ), 2.0f + 2.5f * (float)( i / 5 ), scene->crateHalfSize, densities[i % 5] );
	}

	b2BodyId tank = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 0.5f * scene->tankWidth, h = scene->tankHeight, t = 1.0f;
	AddFloor( scene, tank, w + 2.0f * t, t );
	AddBox( tank, -w - t, 0.5f * h, t, 0.5f * h + 2.0f * t, 0.0f, 0.0f );
	AddBox( tank, w + t, 0.5f * h, t, 0.5f * h + 2.0f * t, 0.0f, 0.0f );

	float margin = def->fluid.particleSpacing;
	return AddLiquid( worldId, scene, def, (b2Vec2){ -w + margin, margin }, (b2Vec2){ -w + scene->liquidWidth, scene->liquidHeight } );
}

// A reservoir drains through a hole onto two slopes and into a basin. A slot in the basin floor
// feeds a sump, and the sump is pumped back to the top of the reservoir.
static b2FluidId CreateHole( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );

	float half = 0.5f * scene->control;
	AddBox( ground, -3.0f - 0.5f * half, 14.0f, 3.0f - 0.5f * half, 0.25f, 0.0f, 0.0f );
	AddBox( ground, 3.0f + 0.5f * half, 14.0f, 3.0f - 0.5f * half, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -6.3f, 17.0f, 0.3f, 3.25f, 0.0f, 0.0f );
	AddBox( ground, 6.3f, 17.0f, 0.3f, 3.25f, 0.0f, 0.0f );

	// Each slope runs into a wall at its high end, so nothing can get past behind it
	AddPlank( ground, (b2Vec2){ -9.8f, 12.0f }, (b2Vec2){ 6.0f, 9.8f }, 0.2f );
	AddPlank( ground, (b2Vec2){ 9.8f, 9.0f }, (b2Vec2){ -6.0f, 6.0f }, 0.2f );
	AddPlank( ground, (b2Vec2){ -9.8f, 5.0f }, (b2Vec2){ 5.0f, 3.0f }, 0.2f );

	// Basin, with a slot in the floor at the right
	AddBox( ground, -2.0f, -0.5f, 8.0f, 0.5f, 0.0f, 0.0f );
	AddBox( ground, 9.5f, -0.5f, 2.5f, 0.5f, 0.0f, 0.0f );
	AddBox( ground, -10.5f, 7.0f, 0.5f, 8.0f, 0.0f, 0.0f );
	AddBox( ground, 10.5f, 7.0f, 0.5f, 8.0f, 0.0f, 0.0f );

	// Sump under the slot
	AddBox( ground, 6.5f, -3.5f, 2.5f, 0.3f, 0.0f, 0.0f );
	AddBox( ground, 3.8f, -2.0f, 0.3f, 1.5f, 0.0f, 0.0f );
	AddBox( ground, 9.2f, -2.0f, 0.3f, 1.5f, 0.0f, 0.0f );

	AddCrate( scene, worldId, -4.0f, 2.0f, 0.6f, 0.4f );
	AddCrate( scene, worldId, 0.0f, 2.0f, 0.6f, 0.7f );

	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -5.9f, 14.4f }, (b2Vec2){ 5.9f, 19.5f } );
	// A narrow outlet at the left of the reservoir's top
	AddPump( scene, (b2Vec2){ -5.8f, 19.5f }, (b2Vec2){ -4.3f, 19.5f }, (b2Vec2){ 0.0f, -4.0f } );
	return fluid;
}

static b2FluidId CreateBoat( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -1.0f, 32.0f, 1.0f, 0.0f, 0.0f );
	AddBox( ground, -31.0f, 4.0f, 1.0f, 5.0f, 0.0f, 0.0f );
	AddBox( ground, 31.0f, 4.0f, 1.0f, 5.0f, 0.0f, 0.0f );

	float deck = 3.9f;
	b2BodyId hull = AddBody( scene, worldId, b2_dynamicBody, -18.0f, deck );
	b2Vec2 points[] = { { -3.0f, -0.7f }, { 3.0f, -0.7f }, { 4.2f, 0.4f }, { -3.2f, 0.4f } };
	b2Hull shapeHull = b2ComputeHull( points, 4 );
	b2Polygon polygon = b2MakePolygon( &shapeHull, 0.0f );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	shapeDef.density = 0.1f;
	b2CreatePolygonShape( hull, &shapeDef, &polygon );
	AddBox( hull, 0.0f, 0.9f, 1.4f, 0.5f, 0.0f, 0.05f );

	// The arm that holds the wheel lets the liquid through, since the blades sweep through the arm and would crush what is
	// between them
	b2Polygon arm = b2MakeOffsetBox( 0.9f, 0.1f, (b2Vec2){ -4.0f, 0.25f }, b2Rot_identity );
	shapeDef.filter.maskBits &= ~LAB_BOAT_LIQUID;
	b2CreatePolygonShape( hull, &shapeDef, &arm );

	// The blade tips must clear the stern. Joined bodies do not collide, so overlapping blades would crush
	// water against the hull, and that jams the motor.
	scene->driven = AddWheel( scene, worldId, hull, (b2Vec2){ -18.0f - 4.9f, deck + 0.25f }, 1.3f, 8, 0.2f, true, scene->control, 120.0f );
	return AddLiquid( worldId, scene, def, (b2Vec2){ -29.9f, 0.05f }, (b2Vec2){ 29.9f, 3.1f } );
}

static b2FluidId CreateDrum( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	float half = 5.0f, wall = 0.6f;
	b2BodyId drum = AddBody( scene, worldId, b2_kinematicBody, 0.0f, 8.0f );
	AddBox( drum, 0.0f, -half - wall, half + 2.0f * wall, wall, 0.0f, 0.0f );
	AddBox( drum, 0.0f, half + wall, half + 2.0f * wall, wall, 0.0f, 0.0f );
	AddBox( drum, -half - wall, 0.0f, wall, half, 0.0f, 0.0f );
	AddBox( drum, half + wall, 0.0f, wall, half, 0.0f, 0.0f );
	b2Body_SetAngularVelocity( drum, scene->control );
	scene->driven = drum;

	AddCrate( scene, worldId, -2.0f, 10.5f, 0.6f, 0.4f );
	AddCrate( scene, worldId, 2.0f, 10.5f, 0.6f, 2.0f );

	b2ShapeDef shapeDef = b2DefaultShapeDef();
	shapeDef.density = 0.6f;
	b2Capsule capsule = { { -0.7f, 0.0f }, { 0.7f, 0.0f }, 0.35f };
	b2CreateCapsuleShape( AddBody( scene, worldId, b2_dynamicBody, 0.0f, 12.3f ), &shapeDef, &capsule );

	shapeDef.density = 0.9f;
	b2Vec2 corners[6];
	for ( int i = 0; i < 6; ++i )
	{
		corners[i] = (b2Vec2){ 0.6f * cosf( B2_PI * (float)i / 3.0f ), 0.6f * sinf( B2_PI * (float)i / 3.0f ) };
	}
	b2Hull hexagonHull = b2ComputeHull( corners, 6 );
	b2Polygon hexagon = b2MakePolygon( &hexagonHull, 0.0f );
	b2CreatePolygonShape( AddBody( scene, worldId, b2_dynamicBody, 3.8f, 10.5f ), &shapeDef, &hexagon );
	return AddLiquid( worldId, scene, def, (b2Vec2){ -4.9f, 3.1f }, (b2Vec2){ 4.9f, 7.5f } );
}

// A free wheel turned only by water, in a closed room so that splash stays in. The room drains through
// a gap under its right wall, where the head of water pushes out a jet, and a wide sink below catches
// the jet and feeds the stream at a steady rate.
static b2FluidId CreateWheel( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float gap = LAB_WHEEL_GAP;
	AddBox( ground, 0.0f, -0.3f, 10.1f, 0.3f, 0.0f, 0.0f );
	AddBox( ground, -9.8f, 5.0f, 0.3f, 11.8f, 0.0f, 0.0f );
	AddBox( ground, 9.8f, 0.5f * ( gap + 16.8f ), 0.3f, 0.5f * ( 16.8f - gap ), 0.0f, 0.0f );
	AddBox( ground, 0.0f, 16.5f, 10.1f, 0.3f, 0.0f, 0.0f );

	// Sink, under the room and out past the jet
	AddBox( ground, 0.5f * ( LAB_WHEEL_SINK_END - 10.1f ), -7.1f, 0.5f * ( LAB_WHEEL_SINK_END + 10.1f ), 0.3f, 0.0f, 0.0f );
	AddBox( ground, LAB_WHEEL_SINK_END - 0.3f, -0.7f, 0.3f, 6.7f, 0.0f, 0.0f );

	scene->driven = AddWheel( scene, worldId, ground, (b2Vec2){ 0.0f, 7.5f }, 3.2f, 10, 0.3f, true, 0.0f, 1.0f );

	// A shallow layer over the whole sink, since a deep one would surge over the far wall
	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -9.4f, -6.7f }, (b2Vec2){ LAB_WHEEL_SINK_END - 0.7f, -4.2f } );
	AddPump( scene, (b2Vec2){ 1.6f - 0.5f * LAB_WHEEL_MOUTH, 13.3f }, (b2Vec2){ 1.6f + 0.5f * LAB_WHEEL_MOUTH, 13.3f }, b2Vec2_zero );
	return fluid;
}

static b2FluidId CreateWaves( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -1.0f, 25.0f, 1.0f, 0.0f, 0.0f );
	AddBox( ground, 24.0f, 4.0f, 1.0f, 5.0f, 0.0f, 0.0f );
	AddBox( ground, -24.0f, 4.0f, 1.0f, 5.0f, 0.0f, 0.0f );

	// A solid beach. Water starts on top of it, never inside it.
	float toe = 6.0f, slope = 4.0f / 17.0f, depth = 2.5f;
	b2Vec2 points[] = { { toe, 0.0f }, { 23.0f, 0.0f }, { 23.0f, 4.0f } };
	b2Hull hull = b2ComputeHull( points, 3 );
	b2Polygon beach = b2MakePolygon( &hull, 0.0f );
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2CreatePolygonShape( ground, &shapeDef, &beach );

	float start = -19.0f;
	scene->driven = AddBody( scene, worldId, b2_kinematicBody, start, 3.0f );
	AddBox( scene->driven, 0.0f, 0.0f, 0.5f, 3.0f, 0.0f, 0.0f );

	AddCrate( scene, worldId, -6.0f, 4.0f, 0.5f, 0.3f );
	AddCrate( scene, worldId, 0.0f, 4.0f, 0.5f, 0.5f );
	AddCrate( scene, worldId, 4.0f, 4.0f, 0.5f, 0.7f );

	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ start + 0.7f, 0.05f }, (b2Vec2){ toe, depth } );
	float column = 0.5f;
	for ( float x = toe + 2.0f * def->fluid.particleSpacing; x + column < toe + depth / slope; x += column + def->fluid.particleSpacing )
	{
		float bottom = slope * ( x + column - toe ) + 2.0f * def->fluid.particleSpacing;
		if ( bottom < depth )
		{
			b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ x, bottom }, (b2Pos){ x + column, depth }, b2Vec2_zero );
		}
	}
	return fluid;
}

static b2FluidId CreateSplash( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -1.0f, 12.0f, 1.0f, 0.0f, 0.0f );
	AddBox( ground, -11.0f, 6.0f, 1.0f, 7.0f, 0.0f, 0.0f );
	AddBox( ground, 11.0f, 6.0f, 1.0f, 7.0f, 0.0f, 0.0f );

	scene->driven = AddBody( scene, worldId, b2_dynamicBody, 4.0f, 10.0f );
	b2Circle ball = { { 0.0f, 0.0f }, 0.9f };
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	shapeDef.density = scene->control;
	b2CreateCircleShape( scene->driven, &shapeDef, &ball );

	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -9.9f, 0.05f }, (b2Vec2){ 9.9f, 3.0f } );
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -5.5f, 8.5f }, (b2Pos){ -2.5f, 11.5f }, b2Vec2_zero );
	return fluid;
}

// A deep pool over a small hole, with the sump pumped back to the surface so that it keeps flowing.
static b2FluidId CreateDrain( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float half = 0.5f * scene->control, width = 6.0f;
	float outer = width + 0.6f;
	AddBox( ground, -0.5f * ( outer + half ), -0.25f, 0.5f * ( outer - half ), 0.25f, 0.0f, 0.0f );
	AddBox( ground, 0.5f * ( outer + half ), -0.25f, 0.5f * ( outer - half ), 0.25f, 0.0f, 0.0f );
	AddBox( ground, -width - 0.3f, 8.0f, 0.3f, 9.0f, 0.0f, 0.0f );
	AddBox( ground, width + 0.3f, 8.0f, 0.3f, 9.0f, 0.0f, 0.0f );

	// Sump, under the floor
	AddBox( ground, 0.0f, -4.3f, 4.3f, 0.3f, 0.0f, 0.0f );
	AddBox( ground, -4.0f, -2.5f, 0.3f, 2.0f, 0.0f, 0.0f );
	AddBox( ground, 4.0f, -2.5f, 0.3f, 2.0f, 0.0f, 0.0f );

	AddCrate( scene, worldId, -3.0f, 13.5f, 0.6f, 0.4f );
	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -5.9f, 0.05f }, (b2Vec2){ 5.9f, 12.0f } );
	// A narrow outlet at the left, above the highest the surface gets, since liquid put down onto liquid shoots
	// particles out over the walls
	AddPump( scene, (b2Vec2){ -5.8f, 15.5f }, (b2Vec2){ -4.3f, 15.5f }, (b2Vec2){ 0.0f, -5.0f } );
	return fluid;
}

// A still pool and nothing else, to see how deep it can get before it stops being still
static b2FluidId CreatePool( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float width = 5.0f, depth = scene->control, wall = 0.5f * depth + 2.0f;
	AddBox( ground, 0.0f, -0.5f, width + 1.0f, 0.5f, 0.0f, 0.0f );
	AddBox( ground, -width - 0.5f, wall, 0.5f, wall, 0.0f, 0.0f );
	AddBox( ground, width + 0.5f, wall, 0.5f, wall, 0.0f, 0.0f );
	float s = def->fluid.particleSpacing;
	if ( scene->poolShape <= 1 )
	{
		return AddLiquid( worldId, scene, def, (b2Vec2){ -width + s, s }, (b2Vec2){ width - s, depth } );
	}

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2LiquidId liquid = scene->liquids[0];
	float radius = 0.5f * ( depth - s );
	radius = radius < width - s ? radius : width - s;
	b2Pos center = { 0.0f, s + radius };
	if ( scene->poolShape == 2 )
	{
		b2Liquid_SpawnCircle( liquid, center, radius, b2Vec2_zero );
		return fluid;
	}

	b2Vec2 corners[6];
	for ( int k = 0; k < 6; ++k )
	{
		float angle = 1.0471976f * (float)k;
		corners[k] = (b2Vec2){ radius * cosf( angle ), radius * sinf( angle ) };
	}
	b2Hull hull = b2ComputeHull( corners, 6 );
	b2Polygon hexagon = b2MakePolygon( &hull, 0.0f );
	b2Liquid_SpawnPolygon( liquid, center, b2Rot_identity, &hexagon, b2Vec2_zero );
	return fluid;
}

// A square of thick liquid over a low tray. Tension rounds it as it falls. The Gravity slider scales the world's
// gravity, down to none, where it floats.
static b2FluidId CreateDrop( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.5f, 9.5f, 0.5f, 0.0f, 0.0f );
	AddBox( ground, -9.0f, 5.0f, 0.5f, 5.0f, 0.0f, 0.0f );
	AddBox( ground, 9.0f, 5.0f, 0.5f, 5.0f, 0.0f, 0.0f );
	return AddLiquid( worldId, scene, def, (b2Vec2){ -2.0f, 5.5f }, (b2Vec2){ 2.0f, 9.5f } );
}

// Three liquids stacked the wrong way up: light oil at the bottom, water, then heavy syrup on top. They turn over,
// and a crate between oil and water in density comes to rest where they meet. Water is liquid 0 and takes the
// fluid's settings; the others change density, damping and cohesion.
static b2FluidId CreateLayers( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId tank = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 4.0f, layer = 1.6f, t = 0.5f, s = def->fluid.particleSpacing;
	AddBox( tank, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( tank, -w - t, 4.0f, t, 4.0f + t, 0.0f, 0.0f );
	AddBox( tank, w + t, 4.0f, t, 4.0f + t, 0.0f, 0.0f );
	AddCrate( scene, worldId, 1.5f, 7.0f, 0.4f, 0.8f );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2LiquidDef oil = def->liquid, syrup = def->liquid;
	oil.density = 0.6f * def->liquid.density;
	syrup.density = 1.6f * def->liquid.density;
	oil.cohesion = 0.1f;
	syrup.cohesion = 0.1f;
	oil.adhesion = syrup.adhesion = 0.05f;
	oil.tuning.spawnSpacing = b2MakeOilDef().tuning.spawnSpacing;
	syrup.damping = 4.0f;
	b2LiquidId light = b2CreateLiquid( fluid, &oil );
	scene->liquids[1] = light;
	b2LiquidId heavy = b2CreateLiquid( fluid, &syrup );
	scene->liquids[2] = heavy;
	b2Liquid_SpawnBox( light, (b2Pos){ -w + s, s }, (b2Pos){ w - s, layer }, b2Vec2_zero );
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -w + s, layer + s }, (b2Pos){ w - s, 2.0f * layer }, b2Vec2_zero );
	b2Liquid_SpawnBox( heavy, (b2Pos){ -w + s, 2.0f * layer + s }, (b2Pos){ w - s, 3.0f * layer }, b2Vec2_zero );
	return fluid;
}

// A bowl made of one static chain loop. Its left half has segments shorter than the interaction radius and its
// right half long ones, so the two show how the liquid meets the joints between segments. Chains collide on their
// right side, so the loop runs clockwise to hold the liquid in.
#define LAB_CHAIN_RADIUS 5.0f
#define LAB_CHAIN_FINE 60
#define LAB_CHAIN_COARSE 6

static b2FluidId CreateChain( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, LAB_CHAIN_RADIUS );
	b2Vec2 points[LAB_CHAIN_FINE + LAB_CHAIN_COARSE + 4];
	int count = 0;

	// Clockwise: down the left wall, along the bowl from left to right, up the right wall, back across the top
	float r = LAB_CHAIN_RADIUS, top = 3.0f;
	points[count++] = (b2Vec2){ -r, top };
	for ( int i = 0; i <= LAB_CHAIN_FINE; ++i )
	{
		float a = B2_PI + 0.5f * B2_PI * (float)i / (float)LAB_CHAIN_FINE;
		points[count++] = (b2Vec2){ r * cosf( a ), r * sinf( a ) };
	}
	for ( int i = 1; i <= LAB_CHAIN_COARSE; ++i )
	{
		float a = 1.5f * B2_PI + 0.5f * B2_PI * (float)i / (float)LAB_CHAIN_COARSE;
		points[count++] = (b2Vec2){ r * cosf( a ), r * sinf( a ) };
	}
	points[count++] = (b2Vec2){ r, top };

	// The loop's points go anticlockwise above, so reverse them
	for ( int i = 0; i < count / 2; ++i )
	{
		b2Vec2 t = points[i];
		points[i] = points[count - 1 - i];
		points[count - 1 - i] = t;
	}

	b2ChainDef chain = b2DefaultChainDef();
	chain.points = points;
	chain.pointCount = count;
	chain.isLoop = true;
	b2CreateChain( ground, &chain );

	AddCrate( scene, worldId, 1.5f, 6.0f, 0.4f, 0.5f );
	return AddLiquid( worldId, scene, def, (b2Vec2){ -3.0f, 1.5f }, (b2Vec2){ 3.0f, 3.5f } );
}

// A small tank drains through a nozzle into a basin. With a thick liquid it hangs from the nozzle until a drop
// breaks off. Whatever the basin gains over its first fill goes back into the tank.
#define LAB_TAP_BASIN 1.2f

static float BasinArea( b2FluidId fluid )
{
	return b2Fluid_Measure( fluid, b2_nullLiquidId, b2MakeBoxRegion( (b2Pos){ -4.5f, -1.0f }, (b2Pos){ 4.5f, LAB_TAP_BASIN + 1.0f } ) ).area;
}

static b2FluidId CreateTap( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );

	// Basin
	AddBox( ground, 0.0f, -0.25f, 4.5f, 0.25f, 0.0f, 0.0f );
	// Walls up past the tank, since drops landing throw the odd droplet as high as 7 m
	AddBox( ground, -4.25f, 4.75f, 0.25f, 5.0f, 0.0f, 0.0f );
	AddBox( ground, 4.25f, 4.75f, 0.25f, 5.0f, 0.0f, 0.0f );

	// Tank, with the nozzle a short tube under a hole in its floor
	float half = 0.5f * scene->control, floor = 7.0f, wall = 0.1f;
	AddBox( ground, -1.0f - 0.5f * half, floor, 1.0f - 0.5f * half, 0.1f, 0.0f, 0.0f );
	AddBox( ground, 1.0f + 0.5f * half, floor, 1.0f - 0.5f * half, 0.1f, 0.0f, 0.0f );
	AddBox( ground, -2.1f, floor + 1.2f, 0.1f, 1.3f, 0.0f, 0.0f );
	AddBox( ground, 2.1f, floor + 1.2f, 0.1f, 1.3f, 0.0f, 0.0f );
	AddBox( ground, -half - wall, floor - 0.35f, wall, 0.3f, 0.0f, 0.0f );
	AddBox( ground, half + wall, floor - 0.35f, wall, 0.3f, 0.0f, 0.0f );

	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -3.9f, 0.05f }, (b2Vec2){ 3.9f, LAB_TAP_BASIN } );
	scene->keep = BasinArea( fluid );
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -1.9f, floor + 0.15f }, (b2Pos){ 1.9f, floor + 1.5f }, b2Vec2_zero );
	// Beside the hole, since a steady stream over it would fall straight through and leave the tank to run dry
	AddPump( scene, (b2Vec2){ -1.75f, 8.7f }, (b2Vec2){ -0.91f, 8.7f }, (b2Vec2){ 0.0f, -1.0f } );
	return fluid;
}

// A closed glass of water with a light, thick liquid at the bottom and a heavy one at the top. They swap densities
// every so often, so blobs keep rising and sinking past each other, as wax does in a lava lamp. At 4 substeps, water's
// default cohesion and the moves scaled by the substep, the waxes swap at every turn, and the wax on the floor shakes
// at about 1 m/s (peaks 2.4) after each turn (findings 91).
#define LAB_LAVA_LIGHT 0.4f
#define LAB_LAVA_HEAVY 1.6f
#define LAB_LAVA_RAMP 2.0f

static b2FluidId CreateLava( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 1.5f, h = 8.0f, t = 0.3f, s = def->fluid.particleSpacing;
	AddBox( ground, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, 0.0f, h + t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, -w - t, 0.5f * h, t, 0.5f * h, 0.0f, 0.0f );
	AddBox( ground, w + t, 0.5f * h, t, 0.5f * h, 0.0f, 0.0f );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2LiquidDef wax = def->liquid;
	wax.cohesion = 0.15f;
	wax.damping = 2.0f;
	wax.density = LAB_LAVA_LIGHT * def->liquid.density;
	b2LiquidId rising = b2CreateLiquid( fluid, &wax );
	scene->liquids[1] = rising;
	scene->second = wax;
	wax.density = LAB_LAVA_HEAVY * def->liquid.density;
	b2LiquidId sinking = b2CreateLiquid( fluid, &wax );
	scene->liquids[2] = sinking;
	scene->keep = def->liquid.density;

	b2Liquid_SpawnBox( rising, (b2Pos){ -w + s, s }, (b2Pos){ w - s, 0.8f }, b2Vec2_zero );
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -w + s, 0.8f + s }, (b2Pos){ w - s, h - 1.2f }, b2Vec2_zero );
	b2Liquid_SpawnBox( sinking, (b2Pos){ -w + s, h - 1.2f + s }, (b2Pos){ w - s, h - 0.4f }, b2Vec2_zero );
	return fluid;
}

// Four drops of thick liquid with no weight round up, meet a little off centre, and merge into one spinning blob. Fast
// enough, they bounce apart instead.
#define LAB_SPACE_DROPS 4
#define LAB_SPACE_HALF 0.6f

static b2Vec2 SpaceDrop( int i )
{
	float a = 0.25f * B2_PI + 0.5f * B2_PI * (float)i;
	return (b2Vec2){ 3.5f * cosf( a ), 3.5f * sinf( a ) };
}

static b2FluidId CreateSpace( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 9.0f, h = 6.0f, t = 0.3f;
	AddBox( ground, 0.0f, -h - t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, 0.0f, h + t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, -w - t, 0.0f, t, h, 0.0f, 0.0f );
	AddBox( ground, w + t, 0.0f, t, h, 0.0f, 0.0f );

	// Each drop starts towards the middle, turned a little so that they pass off centre
	b2FluidId fluid = CreateFluid( worldId, scene, def );
	for ( int i = 0; i < LAB_SPACE_DROPS; ++i )
	{
		b2Vec2 c = SpaceDrop( i );
		b2Vec2 v = b2RotateVector( b2MakeRot( 0.15f ), b2MulSV( -scene->control / 3.5f, c ) );
		b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ c.x - LAB_SPACE_HALF, c.y - LAB_SPACE_HALF },
						   (b2Pos){ c.x + LAB_SPACE_HALF, c.y + LAB_SPACE_HALF }, v );
	}
	return fluid;
}

// A pool with a square of liquid falling into it, and every few seconds another square taken from its floor and
// dropped back in from above, to watch how it splashes at different cohesions
#define LAB_PLUNGE_EVERY 6.0f

static b2FluidId CreatePlunge( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 5.0f, t = 0.3f;
	AddBox( ground, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, -w - t, 3.5f, t, 3.5f, 0.0f, 0.0f );
	AddBox( ground, w + t, 3.5f, t, 3.5f, 0.0f, 0.0f );
	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -w + def->fluid.particleSpacing, def->fluid.particleSpacing }, (b2Vec2){ w - def->fluid.particleSpacing, 1.8f } );

	// The first drop starts in the air, and later ones come from the pool
	float half = 0.5f * scene->control;
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -half, 5.0f }, (b2Pos){ half, 5.0f + scene->control }, b2Vec2_zero );
	return fluid;
}

// A tray of mercury with metal blocks dropped in: steel, brass and lead float on it, gold sinks
static b2FluidId CreateMercury( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 4.5f, t = 0.25f;
	AddBox( ground, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, -w - t, 1.5f, t, 1.5f, 0.0f, 0.0f );
	AddBox( ground, w + t, 1.5f, t, 1.5f, 0.0f, 0.0f );

	// Densities relative to water, as the liquid's is
	static const float metals[] = { 7.8f, 8.5f, 11.3f, 19.3f };
	for ( int i = 0; i < 4; ++i )
	{
		AddCrate( scene, worldId, -3.0f + 2.0f * (float)i, 3.0f + 0.4f * (float)i, 0.3f, metals[i] * def->liquid.density / 13.6f );
	}

	float s = def->fluid.particleSpacing;
	return AddLiquid( worldId, scene, def, (b2Vec2){ -w + s, s }, (b2Vec2){ w - s, 1.0f } );
}

// A blob of slime oozes down a staircase made of one chain shape
#define LAB_SLIME_STEPS 7

static b2FluidId CreateSlime( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	// The room is one chain loop: down the left wall, a landing at the top, steps 0.8 m deep and 0.5 m high down to the
	// floor, up the right wall and back across the top. Chains collide on their right side, so it is reversed below to
	// run clockwise. The landing slopes down 7.5° to its lip, so the slime always starts off it the same way and how far
	// it gets depends on its settings: level, it slid off when its first frames happened to tip it, from 8.75 to
	// 10.65 s to the floor over eight starts (box2d-fluids findings section 106).
	b2Vec2 points[2 * LAB_SLIME_STEPS + 8];
	int count = 0;
	float x = -4.5f, top = 4.0f;
	points[count++] = (b2Vec2){ -6.0f, 7.0f };
	points[count++] = (b2Vec2){ -6.0f, top };
	points[count++] = (b2Vec2){ x, top - 1.5f * tanf( 7.5f * B2_PI / 180.0f ) };
	for ( int i = 1; i <= LAB_SLIME_STEPS; ++i )
	{
		float y = top - 0.5f * (float)i;
		points[count++] = (b2Vec2){ x, y };
		x += 0.8f;
		points[count++] = (b2Vec2){ x, y };
	}
	points[count++] = (b2Vec2){ x, 0.0f };
	points[count++] = (b2Vec2){ 6.0f, 0.0f };
	points[count++] = (b2Vec2){ 6.0f, 7.0f };

	for ( int i = 0; i < count / 2; ++i )
	{
		b2Vec2 t = points[i];
		points[i] = points[count - 1 - i];
		points[count - 1 - i] = t;
	}

	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	b2ChainDef chain = b2DefaultChainDef();
	chain.points = points;
	chain.pointCount = count;
	chain.isLoop = true;
	b2CreateChain( ground, &chain );

	// The blob on the landing at the top of the stairs, a particle spacing clear of the wall and the landing
	b2FluidId fluid = CreateFluid( worldId, scene, def );
	float s = def->fluid.particleSpacing;
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -6.0f + s, 4.0f + s }, (b2Pos){ -4.6f, 5.2f }, b2Vec2_zero );
	return fluid;
}

// Two blocks with springs, after Clavet et al. 2005: jelly on the left, whose springs keep their rest length, and dough
// on the right, whose springs give way past a 10% stretch. A crate lands on each a second later.
static b2FluidId CreateJelly( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.25f, 8.25f, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -8.0f, 4.0f, 0.25f, 4.0f, 0.0f, 0.0f );
	AddBox( ground, 8.0f, 4.0f, 0.25f, 4.0f, 0.0f, 0.0f );

	AddCrate( scene, worldId, -3.5f, 8.0f, 0.5f, 2.0f );
	AddCrate( scene, worldId, 3.5f, 8.0f, 0.5f, 2.0f );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2LiquidDef dough = def->liquid;
	dough.springStiffness = 10000.0f;
	dough.plasticity = 1.0f;
	dough.yieldRatio = 0.1f;
	dough.formSpringsAfterSpawn = true;
	b2LiquidId doughLiquid = b2CreateLiquid( fluid, &dough );
	scene->liquids[1] = doughLiquid;

	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -4.5f, 2.0f }, (b2Pos){ -2.5f, 4.0f }, b2Vec2_zero );
	b2Liquid_SpawnBox( doughLiquid, (b2Pos){ 2.5f, 2.0f }, (b2Pos){ 4.5f, 4.0f }, b2Vec2_zero );
	return fluid;
}

// A star, a plus, a disc, a square and a C, the corners of each round its centre. Returns how many.
static int SoftBodyOutline( int kind, b2Vec2 center, float radius, float angle, b2Pos points[24] )
{
	int count = kind == 0 ? 10 : ( kind == 1 ? 12 : ( kind == 3 ? 4 : 24 ) );
	for ( int i = 0; i < count; ++i )
	{
		float turn = angle + 2.0f * B2_PI * (float)i / (float)count, r = radius;
		if ( kind == 0 )
		{
			r *= i % 2 == 0 ? 1.0f : 0.5f;
		}
		else if ( kind == 4 )
		{
			// Three quarters of a ring, round its outside and back along its inside
			turn = angle + 0.25f * B2_PI + 1.5f * B2_PI * (float)( i < 12 ? i : 23 - i ) / 11.0f;
			r *= i < 12 ? 1.0f : 0.45f;
		}
		b2CosSin d = b2ComputeCosSin( b2UnwindAngle( turn ) );
		b2Vec2 p = { r * d.cosine, r * d.sine };
		if ( kind == 1 )
		{
			// Each arm's two corners at its end, and the corner between it and the next
			static const b2Vec2 arm[3] = { { 1.0f, -0.33f }, { 1.0f, 0.33f }, { 0.33f, 0.33f } };
			b2Rot quarter = b2MakeRot( b2UnwindAngle( angle + 0.5f * B2_PI * (float)( i / 3 ) ) );
			p = b2RotateVector( quarter, b2MulSV( radius, arm[i % 3] ) );
		}
		points[i] = b2ToPos( b2Add( center, p ) );
	}
	return count;
}

// Soft bodies: a star, a plus, a disc, a square and a C dropped in water on the left, and the same on a dry floor on the
// right, with a crate after them. The wall between is low enough to drag them over.
static b2FluidId CreateSoftBodies( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.25f, 5.5f, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -5.25f, 4.0f, 0.25f, 4.0f, 0.0f, 0.0f );
	AddBox( ground, 0.0f, 1.75f, 0.25f, 1.75f, 0.0f, 0.0f );
	AddBox( ground, 5.25f, 4.0f, 0.25f, 4.0f, 0.0f, 0.0f );
	AddCrate( scene, worldId, 2.625f, 8.5f, 0.5f, 2.0f );

	float margin = 0.5f * def->fluid.particleSpacing;
	b2FluidId fluid =
		AddLiquid( worldId, scene, def, (b2Vec2){ -5.0f + margin, margin }, (b2Vec2){ -0.25f - margin, 1.8f } );

	for ( int i = 0; i < LAB_SOFT_BODY_COUNT; ++i )
	{
		// The C comes last and high, over the middle of the bin, mouth down, so that it can land on the crate
		int kind = i % 5;
		float x = ( i < 5 ? -2.625f : 2.625f ) + ( kind == 4 ? 0.0f : ( kind % 2 == 0 ? -1.1f : 1.1f ) );
		float y = kind < 2 ? 3.2f : ( kind < 4 ? 5.4f : 10.5f ), angle = kind < 4 ? 0.4f * (float)kind : -0.5f * B2_PI;
		b2Pos points[24];
		b2SoftBodyDef soft = def->soft;
		soft.count = SoftBodyOutline( kind, (b2Vec2){ x, y }, 0.8f, angle, points );
		soft.points = points;
		scene->softBodies[i] = b2CreateSoftBody( worldId, &soft );
	}
	return fluid;
}

// A tank of thick honey with a hole in its floor, kept full by a tap. The honey hangs together from the tank down to the
// plate, however slowly it runs, and folds where it lands. A thread straight from a tap as thin as this one does not: up
// to 3 m/s its rows fall out of each other's reach.
#define LAB_VAT_HALF 0.6f
#define LAB_VAT_SLOPE 0.4f
#define LAB_VAT_TAP 0.12f

static b2FluidRegion VatRegion( const LabScene* scene )
{
	float floor = scene->tankHeight;
	return b2MakeBoxRegion( (b2Pos){ -LAB_VAT_HALF, floor }, (b2Pos){ LAB_VAT_HALF, floor + LAB_VAT_SLOPE + 1.5f } );
}

static b2FluidId CreateVat( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -1.6f, 4.0f, 0.1f, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.1f, 0.9f, 0.1f, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.85f, 0.15f, 0.65f, 0.0f, 0.0f );
	float r = 0.05f, floor = scene->tankHeight, hole = 0.5f * scene->control, top = floor + LAB_VAT_SLOPE + r;
	for ( int i = -1; i <= 1; i += 2 )
	{
		float side = (float)i;
		AddPlank( ground, (b2Vec2){ side * ( hole + r ), floor + r }, (b2Vec2){ side * ( LAB_VAT_HALF + r ), top }, r );
		AddPlank( ground, (b2Vec2){ side * ( LAB_VAT_HALF + r ), top }, (b2Vec2){ side * ( LAB_VAT_HALF + r ), top + 1.2f }, r );
	}
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Polygon drain = b2MakeOffsetBox( 4.0f, 0.3f, (b2Vec2){ 0.0f, -1.2f }, b2Rot_identity );
	scene->drain = b2CreatePolygonShape( ground, &sensorDef, &drain );
	scene->drained = 0.0f;

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	float s = 0.5f * def->fluid.particleSpacing, low = floor + LAB_VAT_SLOPE + 2.0f * r;
	b2Vec2 corners[4] = { { -hole, floor + 2.0f * r + s }, { hole, floor + 2.0f * r + s }, { LAB_VAT_HALF - s, low }, { -LAB_VAT_HALF + s, low } };
	b2Hull hull = b2ComputeHull( corners, 4 );
	b2Polygon funnel = b2MakePolygon( &hull, 0.0f );
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -LAB_VAT_HALF + s, low + s }, (b2Pos){ LAB_VAT_HALF - s, low + scene->liquidHeight }, b2Vec2_zero );
	b2Liquid_SpawnPolygon( scene->liquids[0], b2Pos_zero, b2Rot_identity, &funnel, b2Vec2_zero );
	scene->keep = b2Fluid_Measure( fluid, scene->liquids[0], VatRegion( scene ) ).area;

	b2EmitterDef tap = b2DefaultEmitterDef();
	tap.point1 = (b2Pos){ -0.5f * LAB_VAT_TAP, top + 1.5f };
	tap.point2 = (b2Pos){ 0.5f * LAB_VAT_TAP, top + 1.5f };
	scene->emitter = b2CreateEmitter( scene->liquids[0], &tap );
	return fluid;
}

// Sand. On the left a hopper runs out onto the floor and leaves a pile. On the right four crates, half, one, two and four
// times as dense as the sand, drop on a bed of it, and a blade ploughs to and fro through its far end. The slider is the
// sand's friction angle in degrees: at 0 it is a liquid.
#define LAB_SAND_WALL -2.5f

static b2FluidId CreateSand( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.25f, 8.25f, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -8.0f, 4.0f, 0.25f, 4.0f, 0.0f, 0.0f );
	AddBox( ground, 8.0f, 4.0f, 0.25f, 4.0f, 0.0f, 0.0f );
	AddBox( ground, LAB_SAND_WALL, 1.0f, 0.15f, 1.0f, 0.0f, 0.0f );
	// Wide enough to run: at 0.35 m the grains arched over the mouth and stayed there
	AddPlank( ground, (b2Vec2){ -7.75f, 6.5f }, (b2Vec2){ -5.4f, 4.4f }, 0.1f );
	AddPlank( ground, (b2Vec2){ -2.55f, 6.5f }, (b2Vec2){ -4.9f, 4.4f }, 0.1f );
	AddBox( ground, -2.45f, 7.2f, 0.1f, 0.8f, 0.0f, 0.0f );

	float density = def->liquid.density;
	AddCrate( scene, worldId, -1.4f, 3.0f, 0.35f, 0.5f * density );
	AddCrate( scene, worldId, 0.0f, 3.4f, 0.35f, density );
	AddCrate( scene, worldId, 1.4f, 3.8f, 0.35f, 2.0f * density );
	AddCrate( scene, worldId, 2.8f, 4.2f, 0.35f, 4.0f * density );

	scene->driven = AddBody( scene, worldId, b2_kinematicBody, 7.2f, 2.0f );
	AddBox( scene->driven, 0.0f, 0.0f, 0.08f, 0.9f, 0.0f, 0.0f );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	float s = 0.5f * def->fluid.particleSpacing;
	b2Vec2 hopper[4] = { { -7.2f, 6.3f }, { -5.35f, 4.65f }, { -4.95f, 4.65f }, { -3.1f, 6.3f } };
	b2Hull hull = b2ComputeHull( hopper, 4 );
	b2Polygon fill = b2MakePolygon( &hull, 0.0f );
	b2Liquid_SpawnPolygon( scene->liquids[0], b2Pos_zero, b2Rot_identity, &fill, b2Vec2_zero );
	b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ LAB_SAND_WALL + 0.15f + s, s }, (b2Pos){ 7.75f - s, 1.8f }, b2Vec2_zero );
	return fluid;
}

// The sand in Sand Mountain's hopper, settled: for each particle its position in tenths of a millimetre, its size and
// its shear stress in millionths. Written by LAB_SCENE=27 LAB_SUBSTEPS=8 LAB_WORKERS=6 LAB_SAVE=<path> fluid_headless 3600.
static const int s_hopper[][5] = {
#include "sand_mountain.inl"
};

static bool SpawnSavedHopper( b2LiquidId sand )
{
	int count = (int)( sizeof( s_hopper ) / sizeof( s_hopper[0] ) );
	size_t bytes = (size_t)count * ( sizeof( b2Pos ) + sizeof( b2Vec2 ) + sizeof( float ) );
	b2Pos* positions = malloc( bytes );
	b2Vec2* stresses = (b2Vec2*)( positions + count );
	float* sizes = (float*)( stresses + count );
	for ( int i = 0; i < count; ++i )
	{
		const int* p = s_hopper[i];
		positions[i] = b2ToPos( (b2Vec2){ 1e-4f * (float)p[0], 1e-4f * (float)p[1] } );
		sizes[i] = 1e-6f * (float)p[2];
		stresses[i] = (b2Vec2){ 1e-6f * (float)p[3], 1e-6f * (float)p[4] };
	}
	b2ParticleSpawnDef def = b2DefaultParticleSpawnDef();
	def.count = count;
	def.positions = positions;
	def.sizes = sizes;
	def.shearStresses = stresses;
	int added = b2Liquid_SpawnParticles( sand, &def );
	free( positions );
	return added == count;
}

// Sand Pit's heap many times over: a hopper the size of a hill runs out onto the floor. Most of the sand lies deep, where
// the grains are coarse.
static b2FluidId CreateHeap( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	float mouth = 0.1f * LAB_HEAP_HEIGHT, bottom = 1.2f * LAB_HEAP_HEIGHT, side = 1.3f * LAB_HEAP_HEIGHT;
	float half = 2.6f * LAB_HEAP_HEIGHT, wall = 0.25f * LAB_HEAP_HEIGHT;
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.5f, half, 0.5f, 0.0f, 0.0f );
	AddBox( ground, -half, wall, 0.5f, wall, 0.0f, 0.0f );
	AddBox( ground, half, wall, 0.5f, wall, 0.0f, 0.0f );
	AddPlank( ground, (b2Vec2){ -mouth - side, bottom + side }, (b2Vec2){ -mouth, bottom }, 0.5f );
	AddPlank( ground, (b2Vec2){ mouth + side, bottom + side }, (b2Vec2){ mouth, bottom }, 0.5f );

	// The hopper starts full of settled sand, saved from a run with its mouth plugged, so it is still until it runs out.
	// Poured in as it starts, the sand was still settling, and heaving, as it ran. At another spacing than the saved
	// sand's, or with the hopper plugged to save it, it is filled afresh.
	b2FluidId fluid = CreateFluid( worldId, scene, def );
	if ( scene->plugged == false && def->fluid.particleSpacing == b2DefaultFluidDef().particleSpacing &&
		 def->liquid.tuning.adaptiveRatio >= LAB_HEAP_RATIO && SpawnSavedHopper( scene->liquids[0] ) )
	{
		return fluid;
	}
	if ( scene->plugged )
	{
		AddBox( ground, 0.0f, bottom - 0.2f, mouth + 0.5f, 0.5f, 0.0f, 0.0f );
	}

	// Clear of the planks, which are 0.5 m thick to each side of their lines
	float gap = 0.8f;
	b2Vec2 hopper[4] = { { -mouth + gap, bottom + gap }, { mouth - gap, bottom + gap }, { mouth + side - 3.0f * gap, bottom + side - gap },
						 { -mouth - side + 3.0f * gap, bottom + side - gap } };
	b2Hull hull = b2ComputeHull( hopper, 4 );
	b2Polygon fill = b2MakePolygon( &hull, 0.0f );
	b2Liquid_SpawnPolygon( scene->liquids[0], b2Pos_zero, b2Rot_identity, &fill, b2Vec2_zero );
	return fluid;
}

// Damp sand. On the left a castle: two towers on a block with a tunnel through it, which a heavy ball is thrown at after a
// while. On the right a press stamps a bed in three places in turn, and the dents stay. The slider is the pull between
// the grains: at 0 the sand is dry.
#define LAB_DAMP_THROW 10.0f

static b2Vec2 DampPress( float t )
{
	// 5 s a stamp: across, down, a rest there, and up
	int stamp = (int)( t / 5.0f );
	float s = t - 5.0f * stamp, x[4] = { 2.3f, 3.8f, 5.3f, 6.1f };
	float at = x[b2MinInt( stamp, 3 )], from = stamp > 0 ? x[b2MinInt( stamp - 1, 3 )] : at;
	float across = b2ClampFloat( s, 0.0f, 1.0f ), depth = stamp > 2 ? 0.0f : b2ClampFloat( s - 1.5f, 0.0f, 1.0f ) - b2ClampFloat( s - 3.0f, 0.0f, 1.0f );
	return (b2Vec2){ from + ( at - from ) * across, 2.1f - 1.15f * depth };
}

static b2FluidId CreateDamp( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.25f, 7.25f, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -7.0f, 2.5f, 0.25f, 2.5f, 0.0f, 0.0f );
	AddBox( ground, 7.0f, 2.5f, 0.25f, 2.5f, 0.0f, 0.0f );
	AddBox( ground, 1.0f, 0.5f, 0.15f, 0.5f, 0.0f, 0.0f );

	b2Vec2 at = DampPress( 0.0f );
	scene->driven = AddBody( scene, worldId, b2_kinematicBody, at.x, at.y );
	AddBox( scene->driven, 0.0f, 0.0f, 0.4f, 0.4f, 0.0f, 0.0f );

	// Held up until it is thrown. The last body, as LabStepScene takes it.
	b2BodyId ball = AddBody( scene, worldId, b2_dynamicBody, -6.2f, 2.1f );
	b2Circle circle = { { 0.0f, 0.0f }, 0.35f };
	b2ShapeDef shape = b2DefaultShapeDef();
	shape.density = 3.0f * def->liquid.density;
	b2CreateCircleShape( ball, &shape, &circle );
	b2Body_SetGravityScale( ball, 0.0f );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	float s = 0.5f * def->fluid.particleSpacing;
	b2LiquidId sand = scene->liquids[0];
	b2Liquid_SpawnBox( sand, (b2Pos){ -5.0f, s }, (b2Pos){ -2.85f, 0.6f - s }, b2Vec2_zero );
	b2Liquid_SpawnBox( sand, (b2Pos){ -2.35f, s }, (b2Pos){ -0.2f, 0.6f - s }, b2Vec2_zero );
	b2Liquid_SpawnBox( sand, (b2Pos){ -5.0f, 0.6f + s }, (b2Pos){ -0.2f, 1.4f - s }, b2Vec2_zero );
	b2Liquid_SpawnBox( sand, (b2Pos){ -4.5f, 1.4f + s }, (b2Pos){ -3.5f, 2.1f }, b2Vec2_zero );
	b2Liquid_SpawnBox( sand, (b2Pos){ -1.7f, 1.4f + s }, (b2Pos){ -0.7f, 2.1f }, b2Vec2_zero );
	b2Liquid_SpawnBox( sand, (b2Pos){ 1.15f + s, s }, (b2Pos){ 6.75f - s, 1.1f }, b2Vec2_zero );
	return fluid;
}

// Dry sand that takes water in. Two moulds hold the same dry sand, and a tap over the right one wets it. Then the moulds
// drop into the floor: the dry sand runs out into a heap and the damp sand stands. After a while the tap opens again and
// soaks it, and it slumps. The water runs on to the heap and wets that from its foot.
#define LAB_SOAK_FIRST 1.0f
#define LAB_SOAK_OPEN 8.0f
#define LAB_SOAK_AGAIN 13.0f

static b2FluidId CreateSoak( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -1.0f, 5.0f, 1.0f, 0.0f, 0.0f );
	AddBox( ground, -4.75f, 0.75f, 0.25f, 0.75f, 0.0f, 0.0f );
	AddBox( ground, 4.75f, 0.75f, 0.25f, 0.75f, 0.0f, 0.0f );

	scene->driven = AddBody( scene, worldId, b2_kinematicBody, 0.0f, 0.0f );
	float x[2] = { -2.0f, 2.0f };
	for ( int i = 0; i < 2; ++i )
	{
		AddBox( scene->driven, x[i] - 0.7f, 0.85f, 0.05f, 0.85f, 0.0f, 0.0f );
		AddBox( scene->driven, x[i] + 0.7f, 0.85f, 0.05f, 0.85f, 0.0f, 0.0f );
	}

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2LiquidDef water = b2DefaultLiquidDef();
	scene->liquids[1] = b2CreateLiquid( fluid, &water );
	b2Liquid_SetSoaking( scene->liquids[0], scene->liquids[1], 1.0f );
	float s = 0.5f * def->fluid.particleSpacing;
	for ( int i = 0; i < 2; ++i )
	{
		b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ x[i] - 0.65f + s, s }, (b2Pos){ x[i] + 0.65f - s, 1.35f }, b2Vec2_zero );
	}

	b2EmitterDef tap = b2DefaultEmitterDef();
	tap.bodyId = ground;
	tap.point1 = (b2Pos){ 1.85f, 2.6f };
	tap.point2 = (b2Pos){ 2.15f, 2.6f };
	tap.velocity = (b2Vec2){ 0.0f, -1.0f };
	tap.supply = 0.0f;
	scene->emitter = b2CreateEmitter( scene->liquids[1], &tap );
	return fluid;
}

// A beach: a slope of sand with water let go against it from the other side, and a crate that floats and one that sinks
static b2FluidId CreateBeach( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.0f, -0.25f, 6.25f, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -6.0f, 3.5f, 0.25f, 3.5f, 0.0f, 0.0f );
	AddBox( ground, 6.0f, 3.5f, 0.25f, 3.5f, 0.0f, 0.0f );
	AddCrate( scene, worldId, 4.0f, 4.0f, 0.35f, 0.4f );
	AddCrate( scene, worldId, -4.0f, 3.2f, 0.35f, 2.0f );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2LiquidDef water = b2DefaultLiquidDef();
	scene->liquids[1] = b2CreateLiquid( fluid, &water );
	float s = 0.5f * def->fluid.particleSpacing;
	b2Vec2 beach[4] = { { -5.75f + s, s }, { 2.5f, s }, { -3.0f, 2.4f }, { -5.75f + s, 2.4f } };
	b2Hull hull = b2ComputeHull( beach, 4 );
	b2Polygon fill = b2MakePolygon( &hull, 0.0f );
	b2Liquid_SpawnPolygon( scene->liquids[0], b2Pos_zero, b2Rot_identity, &fill, b2Vec2_zero );
	b2Liquid_SpawnBox( scene->liquids[1], (b2Pos){ 3.0f, s }, (b2Pos){ 5.75f - s, 3.0f }, b2Vec2_zero );
	return fluid;
}

// A tap, which is an emitter, fills a basin, and a ball of liquid thrown in from the side lands in it. The basin
// overflows into a pit whose floor is a sensor that the scene empties each step, so the liquid comes and goes with
// no recycling. A fan across the falling stream, a sensor the scene pushes the liquid in each step, bends it toward
// the low wall.
#define LAB_BASIN_MOUTH 0.6f
// The fan's push, in m/s^2
#define LAB_BASIN_FAN 5.0f

static b2FluidId CreateBasin( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	AddBox( ground, 0.75f, -0.25f, 3.75f, 0.25f, 0.0f, 0.0f );
	AddBox( ground, -2.75f, 3.5f, 0.25f, 3.75f, 0.0f, 0.0f );
	AddBox( ground, 4.25f, 3.5f, 0.25f, 3.75f, 0.0f, 0.0f );

	// The basin is the top of a solid step on the left, with a low wall on its right that it spills over
	AddBox( ground, -0.65f, 0.5f, 1.85f, 0.5f, 0.0f, 0.0f );
	AddBox( ground, 1.1f, 1.5f, 0.1f, 0.5f, 0.0f, 0.0f );

	// The drain: a sensor over the floor of the pit
	b2ShapeDef sensorDef = b2DefaultShapeDef();
	sensorDef.isSensor = true;
	b2Polygon drain = b2MakeOffsetBox( 1.4f, 0.3f, (b2Vec2){ 2.6f, 0.3f }, b2Rot_identity );
	scene->drain = b2CreatePolygonShape( ground, &sensorDef, &drain );
	scene->drained = 0.0f;
	b2Polygon fan = b2MakeOffsetBox( 0.5f, 0.5f, (b2Vec2){ -0.5f, 3.5f }, b2Rot_identity );
	scene->fan = b2CreatePolygonShape( ground, &sensorDef, &fan );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	b2EmitterDef tap = b2DefaultEmitterDef();
	tap.point1 = (b2Pos){ -0.5f - 0.5f * LAB_BASIN_MOUTH, 4.8f };
	tap.point2 = (b2Pos){ -0.5f + 0.5f * LAB_BASIN_MOUTH, 4.8f };
	tap.velocity = (b2Vec2){ 0.0f, -scene->control };
	scene->emitter = b2CreateEmitter( scene->liquids[0], &tap );

	b2Liquid_SpawnCircle( scene->liquids[0], (b2Pos){ -1.8f, 3.6f }, 0.45f, (b2Vec2){ 2.0f, 0.0f } );
	return fluid;
}

// A sprinkler over a pool: a kinematic arm spinning at the control's rate with an emitter riding each end, squirting
// out along the arm. The liquid leaves with the arm's speed at the mouth as well, so the jets curl. The pool's floor
// takes away what the jets add, so the scene keeps its liquid.
#define LAB_SPRINKLER_HALF 5.0f

static void AddNozzle( LabScene* scene, b2BodyId arm, float side )
{
	b2EmitterDef nozzle = b2DefaultEmitterDef();
	nozzle.bodyId = arm;
	nozzle.point1 = (b2Pos){ side * 0.95f, -0.1f };
	nozzle.point2 = (b2Pos){ side * 0.95f, 0.1f };
	nozzle.velocity = (b2Vec2){ side * 3.0f, 0.0f };
	scene->emitter = b2CreateEmitter( scene->liquids[0], &nozzle );
}

// A tank built as a tile map builds one: a floor of square tiles half a metre across, a step one tile high at the
// right, and three crates, of 0.5, 0.9 and 1.2 times the liquid's density, dropped into a dam break. The liquid
// should cross the seams between tiles as it crosses one box.
static b2FluidId CreateTiles( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	AddCrate( scene, worldId, -6.5f, 6.5f, 0.4f, 0.5f );
	AddCrate( scene, worldId, -5.0f, 6.5f, 0.4f, 0.9f );
	AddCrate( scene, worldId, -3.5f, 6.5f, 0.4f, 1.2f );

	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float half = 0.5f * scene->tankWidth, tile = 0.5f;
	AddFloor( scene, ground, half, 0.5f * tile );
	for ( int i = 0; i < 6; ++i )
	{
		AddBox( ground, half - ( (float)i + 0.5f ) * tile, 0.5f * tile, 0.5f * tile, 0.5f * tile, 0.0f, 0.0f );
	}
	AddBox( ground, -half - 0.5f, 4.0f, 0.5f, 4.5f, 0.0f, 0.0f );
	AddBox( ground, half + 0.5f, 4.0f, 0.5f, 4.5f, 0.0f, 0.0f );

	float margin = def->fluid.particleSpacing;
	return AddLiquid( worldId, scene, def, (b2Vec2){ -half + margin, margin }, (b2Vec2){ -2.5f, 5.0f } );
}

static b2FluidId CreateSprinkler( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId ground = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = LAB_SPRINKLER_HALF, t = 0.3f;
	AddBox( ground, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( ground, -w - t, 4.0f, t, 4.0f, 0.0f, 0.0f );
	AddBox( ground, w + t, 4.0f, t, 4.0f, 0.0f, 0.0f );
	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -w + def->fluid.particleSpacing, def->fluid.particleSpacing }, (b2Vec2){ w - def->fluid.particleSpacing, 0.6f } );

	b2BodyId arm = AddBody( scene, worldId, b2_kinematicBody, 0.0f, 2.2f );
	b2Capsule capsule = { { -0.8f, 0.0f }, { 0.8f, 0.0f }, 0.08f };
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2CreateCapsuleShape( arm, &shapeDef, &capsule );
	b2Body_SetAngularVelocity( arm, scene->control );
	scene->driven = arm;
	AddNozzle( scene, arm, 1.0f );
	AddNozzle( scene, arm, -1.0f );
	return fluid;
}

// A blade 5 m long and 4 cm thick, a kinematic body, spun at the control's rate through water in a closed room. At 10
// rad/s its tips move at 25 m/s, faster than the liquid may move by itself, so it shows whether a thin shape that fast
// sweeps the liquid ahead of it or lets it through.
static b2FluidId CreateBlade( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	b2BodyId room = AddBody( scene, worldId, b2_staticBody, 0.0f, 0.0f );
	float w = 5.0f, h = 8.0f, t = 0.5f;
	AddBox( room, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( room, 0.0f, h + t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( room, -w - t, 0.5f * h, t, 0.5f * h, 0.0f, 0.0f );
	AddBox( room, w + t, 0.5f * h, t, 0.5f * h, 0.0f, 0.0f );
	float margin = def->fluid.particleSpacing;
	b2FluidId fluid = AddLiquid( worldId, scene, def, (b2Vec2){ -w + margin, margin }, (b2Vec2){ w - margin, 4.0f } );

	b2BodyId blade = AddBody( scene, worldId, b2_kinematicBody, 0.0f, 3.0f );
	AddBox( blade, 0.0f, 0.0f, 2.5f, 0.02f, 0.0f, 0.0f );
	b2Body_SetAngularVelocity( blade, scene->control );
	scene->driven = blade;
	return fluid;
}

// An open tank of the given inside width and wall height, its floor's top at (x, y)
static b2BodyId AddOpenTank( LabScene* scene, b2WorldId worldId, float x, float y, float width, float height )
{
	b2BodyId tank = AddBody( scene, worldId, b2_staticBody, x, y );
	float w = 0.5f * width, t = 0.5f;
	AddBox( tank, 0.0f, -t, w + 2.0f * t, t, 0.0f, 0.0f );
	AddBox( tank, -w - t, 0.5f * height, t, 0.5f * height, 0.0f, 0.0f );
	AddBox( tank, w + t, 0.5f * height, t, 0.5f * height, 0.0f, 0.0f );
	return tank;
}

// A pool of every ready-made liquid, each in a tank of its own, the control's gap apart and at different heights, none
// below the first, which the leak check would remove liquid under. The others settle and fall asleep, while a paddle
// stirs the water for good and the slime keeps moving by itself: it settles only in pools up to about a metre deep. For
// liquids of one size in a fluid with ones of adaptive sizes, asleep liquid beside awake liquid, and a grid over pools
// far apart (directions D8).
static b2FluidId CreateTanks( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	// Water is liquid 0 and takes the scene's settings
	b2LiquidDef liquids[LAB_MAX_LIQUIDS] = { def->liquid,	   b2MakeHoneyDef(), b2MakeJellyDef(), b2MakeMercuryDef(),
											 b2MakeSlimeDef(), b2MakeOilDef(),	 b2MakeDoughDef(), b2MakeSandDef() };
	// Above the first, in gaps
	static const float rises[LAB_MAX_LIQUIDS] = { 0.0f, 0.6f, 0.3f, 1.0f, 0.0f, 0.8f, 0.3f, 0.6f };
	float width = 2.0f, depth = 2.0f, wall = 3.0f;
	float gap = scene->control, left = -0.5f * ( LAB_MAX_LIQUIDS * width + ( LAB_MAX_LIQUIDS - 1 ) * gap );

	b2FluidId fluid = CreateFluid( worldId, scene, def );
	float margin = 0.5f * def->fluid.particleSpacing;
	for ( int i = 0; i < LAB_MAX_LIQUIDS; ++i )
	{
		float x = left + 0.5f * width + (float)i * ( width + gap ), y = rises[i] * gap;
		AddOpenTank( scene, worldId, x, y, width, wall );
		if ( i > 0 )
		{
			scene->liquids[i] = b2CreateLiquid( fluid, liquids + i );
		}
		b2Liquid_SpawnBox( scene->liquids[i], b2ToPos( (b2Vec2){ x - 0.5f * width + margin, y + margin } ),
						   b2ToPos( (b2Vec2){ x + 0.5f * width - margin, y + depth } ), b2Vec2_zero );
		if ( i == 0 )
		{
			// Two crossed blades, turning for good
			b2BodyId paddle = AddBody( scene, worldId, b2_kinematicBody, x, y + 0.5f * depth );
			AddBox( paddle, 0.0f, 0.0f, 0.6f, 0.08f, 0.0f, 0.0f );
			AddBox( paddle, 0.0f, 0.0f, 0.08f, 0.6f, 0.0f, 0.0f );
			b2Body_SetAngularVelocity( paddle, 2.0f );
			scene->driven = paddle;
		}
	}
	return fluid;
}

b2FluidId LabCreateScene( b2WorldId worldId, LabScene* scene, const LabDef* def )
{
	scene->bodyCount = 0;
	scene->time = 0.0f;
	scene->joint = b2_nullJointId;
	scene->driven = b2_nullBodyId;
	b2FluidId fluid;
	switch ( scene->type )
	{
		case lab_hole:
			fluid = CreateHole( worldId, scene, def );
			break;
		case lab_boat:
			fluid = CreateBoat( worldId, scene, def );
			break;
		case lab_drum:
			fluid = CreateDrum( worldId, scene, def );
			break;
		case lab_wheel:
			fluid = CreateWheel( worldId, scene, def );
			break;
		case lab_waves:
			fluid = CreateWaves( worldId, scene, def );
			break;
		case lab_splash:
			fluid = CreateSplash( worldId, scene, def );
			break;
		case lab_drain:
			fluid = CreateDrain( worldId, scene, def );
			break;
		case lab_pool:
			fluid = CreatePool( worldId, scene, def );
			break;
		case lab_drop:
			fluid = CreateDrop( worldId, scene, def );
			break;
		case lab_layers:
			fluid = CreateLayers( worldId, scene, def );
			break;
		case lab_chain:
			fluid = CreateChain( worldId, scene, def );
			break;
		case lab_tap:
			fluid = CreateTap( worldId, scene, def );
			break;
		case lab_lava:
			fluid = CreateLava( worldId, scene, def );
			break;
		case lab_space:
			fluid = CreateSpace( worldId, scene, def );
			break;
		case lab_plunge:
			fluid = CreatePlunge( worldId, scene, def );
			break;
		case lab_mercury:
			fluid = CreateMercury( worldId, scene, def );
			break;
		case lab_slime:
			fluid = CreateSlime( worldId, scene, def );
			break;
		case lab_jelly:
			fluid = CreateJelly( worldId, scene, def );
			break;
		case lab_softBodies:
			fluid = CreateSoftBodies( worldId, scene, def );
			break;
		case lab_basin:
			fluid = CreateBasin( worldId, scene, def );
			break;
		case lab_sprinkler:
			fluid = CreateSprinkler( worldId, scene, def );
			break;
		case lab_tiles:
			fluid = CreateTiles( worldId, scene, def );
			break;
		case lab_blade:
			fluid = CreateBlade( worldId, scene, def );
			break;
		case lab_vat:
			fluid = CreateVat( worldId, scene, def );
			break;
		case lab_damp:
			fluid = CreateDamp( worldId, scene, def );
			break;
		case lab_soak:
			fluid = CreateSoak( worldId, scene, def );
			break;
		case lab_sand:
			fluid = CreateSand( worldId, scene, def );
			break;
		case lab_heap:
			fluid = CreateHeap( worldId, scene, def );
			break;

		case lab_beach:
			fluid = CreateBeach( worldId, scene, def );
			break;
		case lab_tanks:
			fluid = CreateTanks( worldId, scene, def );
			break;
		default:
			fluid = CreateTank( worldId, scene, def );
			break;
	}
	scene->startArea = LiquidArea( fluid );
	return fluid;
}

// Sand's friction angle from the scene's slider, in degrees
static void SetSandAngle( LabScene* scene )
{
	b2LiquidDef sand = b2Liquid_GetDef( scene->liquids[0] );
	float angle = scene->control * B2_PI / 180.0f;
	if ( sand.frictionAngle != angle )
	{
		sand.frictionAngle = angle;
		b2Liquid_SetDef( scene->liquids[0], &sand );
	}
}

void LabStepScene( LabScene* scene, b2FluidId fluid, float timeStep )
{
	float t = scene->time;
	scene->time += timeStep;
	switch ( scene->type )
	{
		case lab_hole:
		{
			// Only the bottom of the sump, so the liquid is seen falling through the slot first
			Pump( scene, fluid, (b2AABB){ { 3.8f, -3.4f }, { 9.2f, -2.4f } }, 0.5f );
		}
		break;

		case lab_drain:
		{
			b2FluidAmount moved = Pump( scene, fluid, (b2AABB){ { -3.8f, -4.1f }, { 3.8f, -0.8f } }, 0.5f );
			scene->pumped += moved.area;
			scene->stall = moved.count > 0 ? 0 : scene->stall + 1;
			scene->longestStall = scene->stall > scene->longestStall && t > 5.0f ? scene->stall : scene->longestStall;
		}
		break;

		case lab_boat:
			b2RevoluteJoint_SetMotorVelocity( scene->joint, scene->control );
			break;

		case lab_drum:
		case lab_blade:
			b2Body_SetAngularVelocity( scene->driven, scene->control );
			break;

		case lab_wheel:
		{
			b2EmitterDef outlet = b2Emitter_GetDef( scene->emitter );
			outlet.velocity = (b2Vec2){ 0.0f, -scene->control / LAB_WHEEL_MOUTH };
			b2Emitter_SetDef( scene->emitter, &outlet );
			Pump( scene, fluid, (b2AABB){ { -9.5f, -6.8f }, { LAB_WHEEL_SINK_END - 0.6f, -4.0f } }, 0.5f );
		}
		break;

		case lab_waves:
		{
			float omega = 2.0f * B2_PI / 3.5f;
			b2Body_SetLinearVelocity( scene->driven, (b2Vec2){ scene->control * omega * cosf( omega * t ), 0.0f } );
		}
		break;

		case lab_sand:
		{
			b2Body_SetLinearVelocity( scene->driven, (b2Vec2){ -0.9f * sinf( 0.8f * t ), 0.0f } );
			SetSandAngle( scene );
		}
		break;

		case lab_vat:
		{
			// The further the tank is below what it started with, the faster the tap
			b2EmitterDef tap = b2Emitter_GetDef( scene->emitter );
			float missing = scene->keep - b2Fluid_Measure( fluid, scene->liquids[0], VatRegion( scene ) ).area;
			tap.velocity = (b2Vec2){ 0.0f, -b2ClampFloat( 60.0f * missing, 0.0f, 5.0f ) };
			b2Emitter_SetDef( scene->emitter, &tap );
			scene->drained += b2Fluid_Remove( fluid, b2_nullLiquidId, b2MakeShapeRegion( scene->drain ), FLT_MAX ).area;
		}
		break;

		case lab_damp:
		{
			b2LiquidDef sand = b2Liquid_GetDef( scene->liquids[0] );
			if ( sand.cohesion != scene->control )
			{
				sand.cohesion = scene->control;
				b2Liquid_SetDef( scene->liquids[0], &sand );
			}
			b2Vec2 from = DampPress( t ), to = DampPress( scene->time );
			b2Body_SetLinearVelocity( scene->driven, b2MulSV( 1.0f / timeStep, b2Sub( to, from ) ) );
			if ( t < LAB_DAMP_THROW && scene->time >= LAB_DAMP_THROW )
			{
				b2BodyId ball = scene->bodies[scene->bodyCount - 1];
				b2Body_SetGravityScale( ball, 1.0f );
				b2Body_SetLinearVelocity( ball, (b2Vec2){ 9.0f, 0.0f } );
			}
		}
		break;

		case lab_soak:
		{
			b2EmitterDef tap = b2Emitter_GetDef( scene->emitter );
			bool first = t < LAB_SOAK_FIRST && scene->time >= LAB_SOAK_FIRST, again = t < LAB_SOAK_AGAIN && scene->time >= LAB_SOAK_AGAIN;
			if ( first || again )
			{
				tap.supply = first ? scene->control : 2.5f;
				b2Emitter_SetDef( scene->emitter, &tap );
			}
			// Down into the floor in a second
			bool opening = LAB_SOAK_OPEN <= t && t < LAB_SOAK_OPEN + 1.0f;
			b2Body_SetLinearVelocity( scene->driven, (b2Vec2){ 0.0f, opening ? -1.8f : 0.0f } );
		}
		break;

		case lab_heap:
			SetSandAngle( scene );
			break;

		case lab_layers:
			for ( int a = 0; a < 3; ++a )
			{
				b2Liquid_SetCohesionBetween( scene->liquids[a], scene->liquids[( a + 1 ) % 3], scene->control );
			}
			break;

		case lab_tap:
		{
			// What the basin holds over what it started with is pumped back into the tank from its floor
			if ( BasinArea( fluid ) > scene->keep )
			{
				Pump( scene, fluid, (b2AABB){ { -4.0f, 0.0f }, { 4.0f, 0.3f } }, 0.1f );
			}
		}
		break;

		case lab_lava:
		{
			// Liquid 1 starts light and liquid 2 heavy, and they trade every period, moving there over LAB_LAVA_RAMP
			// seconds. A light liquid on the floor under a heavier one still shakes once it is light enough; the ramp
			// only puts that off.
			bool swapped = (int)( t / scene->control ) % 2 == 1;
			float light = LAB_LAVA_LIGHT * scene->keep, heavy = LAB_LAVA_HEAVY * scene->keep;
			float target = swapped ? heavy : light, now = scene->second.density;
			if ( now != target )
			{
				float step = ( heavy - light ) * timeStep / LAB_LAVA_RAMP;
				now = target > now ? b2MinFloat( now + step, target ) : b2MaxFloat( now - step, target );
				scene->second.density = now;
				b2Liquid_SetDef( scene->liquids[1], &scene->second );
				b2LiquidDef other = scene->second;
				other.density = light + heavy - now;
				b2Liquid_SetDef( scene->liquids[2], &other );
			}
		}
		break;

		case lab_plunge:
			if ( fmodf( t, LAB_PLUNGE_EVERY ) < timeStep && t > 1.0f )
			{
				// A square drop, and as much taken off the floor of the pool as the scene then holds over what it started
				// with, a strip across it about a fifth of the drop's height
				float half = 0.5f * scene->control;
				b2Liquid_SpawnBox( scene->liquids[0], (b2Pos){ -half, 5.0f }, (b2Pos){ half, 5.0f + scene->control }, b2Vec2_zero );
				float over = LiquidArea( fluid ) - scene->startArea, width = 9.8f;
				if ( over > 0.0f )
				{
					b2Fluid_Remove( fluid, scene->liquids[0], b2MakeBoxRegion( (b2Pos){ -0.5f * width, 0.0f }, (b2Pos){ 0.5f * width, over / width } ), FLT_MAX );
				}
			}
			break;

		case lab_drop:
			b2World_SetGravity( b2Body_GetWorld( scene->bodies[0] ), (b2Vec2){ 0.0f, -10.0f * scene->control } );
			break;

		case lab_basin:
		{
			b2EmitterDef tap = b2Emitter_GetDef( scene->emitter );
			tap.velocity = (b2Vec2){ 0.0f, -scene->control };
			b2Emitter_SetDef( scene->emitter, &tap );
			scene->drained += b2Fluid_Remove( fluid, b2_nullLiquidId, b2MakeShapeRegion( scene->drain ), FLT_MAX ).area;
			b2Fluid_AddVelocity( fluid, b2_nullLiquidId, b2MakeShapeRegion( scene->fan ), (b2Vec2){ LAB_BASIN_FAN * timeStep, 0.0f } );
		}
		break;

		case lab_sprinkler:
		{
			b2Body_SetAngularVelocity( scene->driven, scene->control );
			float over = LiquidArea( fluid ) - scene->startArea, width = 2.0f * LAB_SPRINKLER_HALF;
			if ( over > 0.0f )
			{
				b2Fluid_Remove( fluid, scene->liquids[0], b2MakeBoxRegion( (b2Pos){ -0.5f * width, 0.0f }, (b2Pos){ 0.5f * width, over / width } ), FLT_MAX );
			}
		}
		break;

		case lab_splash:
			if ( fmodf( t, 7.0f ) < timeStep && t > 1.0f )
			{
				b2Body_SetTransform( scene->driven, (b2WorldTransform){ { 4.0f, 10.0f }, b2Rot_identity } );
				b2Body_SetLinearVelocity( scene->driven, b2Vec2_zero );
				b2Body_SetAngularVelocity( scene->driven, 0.0f );
			}
			break;

		default:
			break;
	}

	// Anything that gets out of a scene is taken away and counted, so that a leak shows up as a number
	scene->leaked += b2Fluid_Remove( fluid, b2_nullLiquidId, b2MakeBoxRegion( (b2Pos){ -1e6f, -1e6f }, (b2Pos){ 1e6f, -30.0f } ), FLT_MAX ).count;
}
