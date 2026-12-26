// SPDX-License-Identifier: MIT
// The landing page's demos: a world a canvas, stepped on one thread. main.js calls these and draws what they give.
#include "scene.h"

#include "box2d/box2d.h"

#include <emscripten/emscripten.h>
#include <stdlib.h>

#define MAX_DEMOS 2
#define MAX_SHAPE_FLOATS 65536

// The pool at the top of the page, after the library's own scenes
#define LETTERS_SCENE -1

// The scenes main.js lists, in its order. build.sh writes scenes.inc from that list, by name, so a scene that is renamed or
// removed stops the build rather than leaving the page to show another in its place.
#define SCENE( name ) { #name, lab_##name },
static const struct
{
	const char* key;
	LabSceneType type;
} shownScenes[] = {
#include "scenes.inc"
};
#define SHOWN_COUNT ( (int)( sizeof( shownScenes ) / sizeof( shownScenes[0] ) ) )

enum PointerMode
{
	pointer_none,
	pointer_drag,
	pointer_pour,
	pointer_stir,
};

typedef struct Demo
{
	bool open;
	b2WorldId world;
	b2FluidId fluid;
	b2LiquidId liquid;
	bool hasScene;
	LabScene scene;
	// A bit for each liquid that is sand, by its index
	unsigned sand;
	b2AABB view;

	// Pouring stops at this many particles, so that a page left pouring does not slow down
	int pourLimit;

	int pointerMode;
	b2Vec2 pointer;
	b2Vec2 lastPointer;
	b2BodyId pointerBody;
	b2JointId pointerJoint;
	b2EmitterId pointerEmitter;
} Demo;

static Demo demos[MAX_DEMOS];

// Six floats a particle: x, y, size, liquid, speed, shade
static float* particleData;
static int particleRoom;

static float shapeData[MAX_SHAPE_FLOATS];
static int shapeFloats;

EMSCRIPTEN_KEEPALIVE void demo_close( int slot )
{
	Demo* demo = demos + slot;
	if ( demo->open )
	{
		b2DestroyWorld( demo->world );
	}
	*demo = (Demo){ 0 };
}

static void AddWall( b2BodyId ground, float x, float y, float halfWidth, float halfHeight )
{
	b2ShapeDef shapeDef = b2DefaultShapeDef();
	b2Polygon box = b2MakeOffsetBox( halfWidth, halfHeight, (b2Vec2){ x, y }, b2Rot_identity );
	b2CreatePolygonShape( ground, &shapeDef, &box );
}

// A pool as wide as the page, with a crate for each letter let go just over the water
static void OpenLetters( Demo* demo, float aspect, int letterCount )
{
	float width = b2MaxFloat( 9.0f, 6.4f * aspect );
	float height = width / aspect;
	float depth = b2MinFloat( 0.34f * height, 5.5f );
	demo->view = (b2AABB){ { -0.5f * width, 0.0f }, { 0.5f * width, height } };

	b2BodyDef bodyDef = b2DefaultBodyDef();
	b2BodyId ground = b2CreateBody( demo->world, &bodyDef );
	AddWall( ground, 0.0f, -1.0f, width, 1.0f );
	AddWall( ground, 0.0f, height + 2.0f, width, 1.0f );
	AddWall( ground, -0.5f * width - 1.0f, 0.5f * height, 1.0f, height );
	AddWall( ground, 0.5f * width + 1.0f, 0.5f * height, 1.0f, height );

	b2FluidDef fluidDef = b2DefaultFluidDef();
	fluidDef.particleSpacing = 0.1f;
	demo->fluid = b2CreateFluid( demo->world, &fluidDef );
	b2LiquidDef water = b2DefaultLiquidDef();
	demo->liquid = b2CreateLiquid( demo->fluid, &water );
	b2Liquid_SpawnBox( demo->liquid, demo->view.lowerBound, (b2Vec2){ 0.5f * width, depth }, b2Vec2_zero );

	float pitch = b2MinFloat( 1.3f, 0.96f * width / (float)letterCount );
	float half = 0.41f * pitch;
	b2Polygon crate = b2MakeSquare( half );
	for ( int i = 0; i < letterCount; ++i )
	{
		bodyDef = b2DefaultBodyDef();
		bodyDef.type = b2_dynamicBody;
		bodyDef.position = (b2Pos){ ( (float)i - 0.5f * (float)( letterCount - 1 ) ) * pitch, depth + 1.3f * half + 0.12f * (float)( ( 3 * i ) % 4 ) };
		bodyDef.angularDamping = 0.5f;
		b2BodyId body = b2CreateBody( demo->world, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		// Light enough that a square floats flat, not on its corner, so the letters read
		shapeDef.density = 0.2f;
		shapeDef.userData = (void*)(intptr_t)( i + 1 );
		b2CreatePolygonShape( body, &shapeDef, &crate );
	}
}

// The name main.js has for a scene, or null past the last
EMSCRIPTEN_KEEPALIVE const char* demo_scene_key( int scene )
{
	return 0 <= scene && scene < SHOWN_COUNT ? shownScenes[scene].key : NULL;
}

// The name the samples show it by
EMSCRIPTEN_KEEPALIVE const char* demo_scene_name( int scene )
{
	return LabDefaultScene( shownScenes[scene].type ).name;
}

// scene is an index in shownScenes, or LETTERS_SCENE. aspect is the canvas's width over its height. control below -1e6
// keeps the scene's own.
EMSCRIPTEN_KEEPALIVE void demo_open( int slot, int scene, float aspect, int letterCount, float control )
{
	demo_close( slot );
	Demo* demo = demos + slot;
	b2WorldDef worldDef = b2DefaultWorldDef();
	demo->world = b2CreateWorld( &worldDef );
	if ( scene == LETTERS_SCENE )
	{
		OpenLetters( demo, aspect, letterCount );
	}
	else
	{
		demo->hasScene = true;
		LabSceneType type = shownScenes[scene].type;
		demo->scene = LabDefaultScene( type );
		if ( control > -1e6f )
		{
			demo->scene.control = control;
		}
		LabDef def = LabDefaultDef();
		LabSceneSettings( type, &def );
		demo->fluid = LabCreateScene( demo->world, &demo->scene, &def );
		demo->liquid = demo->scene.liquids[0];
		for ( int i = 0; i < 3; ++i )
		{
			b2LiquidId liquid = demo->scene.liquids[i];
			if ( b2Liquid_IsValid( liquid ) && b2Liquid_GetDef( liquid ).frictionAngle > 0.0f )
			{
				demo->sand |= 1u << b2Liquid_GetIndex( liquid );
			}
			else if ( b2Liquid_IsValid( liquid ) && demo->sand == 1u )
			{
				// Beside sand, pour what wets it
				demo->liquid = liquid;
			}
		}
	}
	demo->pourLimit = b2Fluid_GetParticleCount( demo->fluid ) + 1500;
	demo->open = true;
}

// Show this much of the world at least, with whatever more the canvas's shape has room for over it and at its sides
EMSCRIPTEN_KEEPALIVE void demo_set_view( int slot, float x1, float y1, float x2, float y2, float aspect )
{
	float height = b2MaxFloat( y2 - y1, ( x2 - x1 ) / aspect );
	float center = 0.5f * ( x1 + x2 ), half = 0.5f * height * aspect;
	demos[slot].view = (b2AABB){ { center - half, y1 }, { center + half, y1 + height } };
}

static bool FindBody( b2ShapeId shapeId, void* context )
{
	Demo* demo = context;
	b2BodyId body = b2Shape_GetBody( shapeId );
	if ( b2Body_GetType( body ) == b2_dynamicBody && b2Shape_TestPoint( shapeId, demo->pointer ) )
	{
		demo->pointerBody = body;
		return false;
	}
	return true;
}

// Let go of whatever the pointer holds
EMSCRIPTEN_KEEPALIVE void demo_pointer_up( int slot )
{
	Demo* demo = demos + slot;
	if ( demo->open == false )
	{
		return;
	}
	if ( b2Joint_IsValid( demo->pointerJoint ) )
	{
		b2DestroyJoint( demo->pointerJoint );
	}
	if ( demo->pointerMode == pointer_drag && b2Body_IsValid( demo->pointerBody ) )
	{
		b2DestroyBody( demo->pointerBody );
	}
	if ( b2Emitter_IsValid( demo->pointerEmitter ) )
	{
		b2DestroyEmitter( demo->pointerEmitter );
	}
	demo->pointerMode = pointer_none;
	demo->pointerBody = b2_nullBodyId;
}

// Press on a body to drag it, in the liquid to stir it, and in the air to pour. Returns the PointerMode.
EMSCRIPTEN_KEEPALIVE int demo_pointer_down( int slot, float x, float y )
{
	Demo* demo = demos + slot;
	if ( demo->open == false )
	{
		return pointer_none;
	}
	demo_pointer_up( slot );
	demo->pointer = demo->lastPointer = (b2Vec2){ x, y };

	b2AABB box = { { -0.001f, -0.001f }, { 0.001f, 0.001f } };
	b2World_OverlapAABB( demo->world, demo->pointer, box, b2DefaultQueryFilter(), FindBody, demo );
	if ( b2Body_IsValid( demo->pointerBody ) )
	{
		// As the samples drag bodies: a motor joint to a body that follows the pointer
		b2BodyId held = demo->pointerBody;
		b2BodyDef bodyDef = b2DefaultBodyDef();
		bodyDef.type = b2_kinematicBody;
		bodyDef.position = demo->pointer;
		bodyDef.enableSleep = false;
		demo->pointerBody = b2CreateBody( demo->world, &bodyDef );

		b2MassData mass = b2Body_GetMassData( held );
		float weight = mass.mass * b2MaxFloat( 10.0f, b2Length( b2World_GetGravity( demo->world ) ) );
		b2MotorJointDef jointDef = b2DefaultMotorJointDef();
		jointDef.base.bodyIdA = demo->pointerBody;
		jointDef.base.bodyIdB = held;
		jointDef.base.localFrameB.p = b2Body_GetLocalPoint( held, demo->pointer );
		jointDef.linearHertz = 7.5f;
		jointDef.linearDampingRatio = 1.0f;
		jointDef.maxSpringForce = 100.0f * weight;
		if ( mass.mass > 0.0f )
		{
			jointDef.maxVelocityTorque = 0.25f * weight * sqrtf( mass.rotationalInertia / mass.mass );
		}
		demo->pointerJoint = b2CreateMotorJoint( demo->world, &jointDef );
		demo->pointerMode = pointer_drag;
		return demo->pointerMode;
	}

	b2FluidRegion near = b2MakeBoxRegion( (b2Vec2){ x - 0.25f, y - 0.25f }, (b2Vec2){ x + 0.25f, y + 0.25f } );
	if ( b2Fluid_Measure( demo->fluid, b2_nullLiquidId, near ).count > 0 )
	{
		demo->pointerMode = pointer_stir;
		return demo->pointerMode;
	}

	b2EmitterDef emitterDef = b2DefaultEmitterDef();
	emitterDef.point1 = (b2Vec2){ x - 0.15f, y };
	emitterDef.point2 = (b2Vec2){ x + 0.15f, y };
	emitterDef.velocity = (b2Vec2){ 0.0f, -4.0f };
	demo->pointerEmitter = b2CreateEmitter( demo->liquid, &emitterDef );
	demo->pointerMode = pointer_pour;
	return demo->pointerMode;
}

EMSCRIPTEN_KEEPALIVE void demo_pointer_move( int slot, float x, float y )
{
	demos[slot].pointer = (b2Vec2){ x, y };
}

static void StepPointer( Demo* demo, float timeStep )
{
	b2Vec2 p = demo->pointer;
	if ( demo->pointerMode == pointer_drag )
	{
		b2Body_SetTargetTransform( demo->pointerBody, (b2Transform){ p, b2Rot_identity }, timeStep, true );
	}
	else if ( demo->pointerMode == pointer_pour && b2Emitter_IsValid( demo->pointerEmitter ) )
	{
		b2EmitterDef def = b2Emitter_GetDef( demo->pointerEmitter );
		def.point1 = (b2Vec2){ p.x - 0.15f, p.y };
		def.point2 = (b2Vec2){ p.x + 0.15f, p.y };
		// Into liquid that has risen to the pointer, or that the pointer has gone down into, an emitter would burst
		b2FluidRegion under = b2MakeBoxRegion( (b2Vec2){ p.x - 0.2f, p.y + 0.05f }, (b2Vec2){ p.x + 0.2f, p.y + 0.3f } );
		def.enabled = b2Fluid_GetParticleCount( demo->fluid ) < demo->pourLimit &&
					  b2Fluid_Measure( demo->fluid, b2_nullLiquidId, under ).count == 0;
		b2Emitter_SetDef( demo->pointerEmitter, &def );
	}
	else if ( demo->pointerMode == pointer_stir )
	{
		b2Vec2 velocity = b2MulSV( 1.0f / timeStep, b2Sub( p, demo->lastPointer ) );
		float speed = b2Length( velocity );
		if ( speed > 0.1f )
		{
			velocity = b2MulSV( b2MinFloat( 1.0f, 8.0f / speed ), velocity );
			b2ShapeProxy circle = b2MakeProxy( &b2Vec2_zero, 1, 0.45f );
			b2Fluid_BlendVelocity( demo->fluid, b2_nullLiquidId, b2MakeProxyRegion( p, &circle ), velocity, 0.5f );
		}
	}
	demo->lastPointer = p;
}

// Steps 1/60 s and returns the milliseconds it took
EMSCRIPTEN_KEEPALIVE float demo_step( int slot )
{
	Demo* demo = demos + slot;
	if ( demo->open == false )
	{
		return 0.0f;
	}
	const float timeStep = 1.0f / 60.0f;
	double start = emscripten_get_now();
	int subSteps = 4;
	if ( demo->hasScene )
	{
		LabStepScene( &demo->scene, demo->fluid, timeStep );
		subSteps = demo->scene.subSteps > 0 ? demo->scene.subSteps : subSteps;
	}
	StepPointer( demo, timeStep );
	b2World_Step( demo->world, timeStep, subSteps );
	return (float)( emscripten_get_now() - start );
}

// Each grain of sand a little lighter or darker than the next, and darker the wetter it is, as the samples have it
static float GrainShade( int id, float wetness )
{
	float vary = (float)( ( (uint32_t)id * 2654435761u ) >> 24 ) / 255.0f;
	return ( 0.8f + 0.28f * vary ) * ( 1.0f - 0.4f * b2MinFloat( wetness / 0.4f, 1.0f ) - 0.15f * b2MaxFloat( ( wetness - 0.4f ) / 0.6f, 0.0f ) );
}

// How many particles there are, with demo_particle_data filled for them
EMSCRIPTEN_KEEPALIVE int demo_particles( int slot )
{
	Demo* demo = demos + slot;
	if ( demo->open == false )
	{
		return 0;
	}
	b2FluidParticles particles = b2Fluid_GetParticles( demo->fluid );
	if ( particles.count > particleRoom )
	{
		particleRoom = 2 * particles.count;
		particleData = realloc( particleData, 6 * sizeof( float ) * (size_t)particleRoom );
	}
	float* out = particleData;
	for ( int i = 0; i < particles.count; ++i, out += 6 )
	{
		out[0] = particles.positions[i].x;
		out[1] = particles.positions[i].y;
		out[2] = particles.sizes[i];
		out[3] = (float)particles.liquids[i];
		bool sand = ( demo->sand >> particles.liquids[i] & 1u ) != 0;
		// Water whitens with speed, and sand does not
		out[4] = sand ? 0.0f : b2Length( (b2Vec2){ particles.velocitiesX[i], particles.velocitiesY[i] } );
		out[5] = sand ? GrainShade( particles.ids[i], particles.wetness != NULL ? particles.wetness[i] : 0.0f ) : 1.0f;
	}
	return particles.count;
}

EMSCRIPTEN_KEEPALIVE float* demo_particle_data( void )
{
	return particleData;
}

static bool AddShape( b2ShapeId shapeId, void* context )
{
	(void)context;
	if ( b2Shape_IsSensor( shapeId ) )
	{
		return true;
	}

	b2BodyId body = b2Shape_GetBody( shapeId );
	b2Vec2 points[B2_MAX_POLYGON_VERTICES];
	int count = 0;
	float radius = 0.0f;
	bool closed = false;
	switch ( b2Shape_GetType( shapeId ) )
	{
		case b2_circleShape:
		{
			b2Circle circle = b2Shape_GetCircle( shapeId );
			points[count++] = circle.center;
			radius = circle.radius;
		}
		break;
		case b2_capsuleShape:
		{
			b2Capsule capsule = b2Shape_GetCapsule( shapeId );
			points[count++] = capsule.center1;
			points[count++] = capsule.center2;
			radius = capsule.radius;
		}
		break;
		case b2_segmentShape:
		{
			b2Segment segment = b2Shape_GetSegment( shapeId );
			points[count++] = segment.point1;
			points[count++] = segment.point2;
		}
		break;
		case b2_chainSegmentShape:
		{
			b2Segment segment = b2Shape_GetChainSegment( shapeId ).segment;
			points[count++] = segment.point1;
			points[count++] = segment.point2;
		}
		break;
		case b2_polygonShape:
		{
			b2Polygon polygon = b2Shape_GetPolygon( shapeId );
			for ( int i = 0; i < polygon.count; ++i )
			{
				points[count++] = polygon.vertices[i];
			}
			radius = polygon.radius;
			closed = true;
		}
		break;
		default:
			break;
	}

	if ( count == 0 || shapeFloats + 5 + 2 * count > MAX_SHAPE_FLOATS )
	{
		return true;
	}

	float* out = shapeData + shapeFloats;
	*out++ = (float)b2Body_GetType( body );
	*out++ = (float)(intptr_t)b2Shape_GetUserData( shapeId );
	*out++ = closed ? 1.0f : 0.0f;
	*out++ = radius;
	*out++ = (float)count;
	for ( int i = 0; i < count; ++i )
	{
		b2Pos p = b2Body_GetWorldPoint( body, points[i] );
		*out++ = p.x;
		*out++ = p.y;
	}
	shapeFloats = (int)( out - shapeData );
	return true;
}

// Every shape in view, as floats: body type, letter (from 1, or 0), closed, radius, point count, then the points.
// Returns how many floats there are in demo_shape_data.
EMSCRIPTEN_KEEPALIVE int demo_shapes( int slot )
{
	Demo* demo = demos + slot;
	shapeFloats = 0;
	if ( demo->open )
	{
		b2World_OverlapAABB( demo->world, b2Pos_zero, demo->view, b2DefaultQueryFilter(), AddShape, NULL );
	}
	return shapeFloats;
}

EMSCRIPTEN_KEEPALIVE float* demo_shape_data( void )
{
	return shapeData;
}

// The part of the world the canvas shows: lower x, lower y, upper x, upper y
EMSCRIPTEN_KEEPALIVE float* demo_view( int slot )
{
	return &demos[slot].view.lowerBound.x;
}

// The scene's own slider
EMSCRIPTEN_KEEPALIVE const char* demo_control_label( int slot )
{
	return demos[slot].scene.controlLabel;
}

EMSCRIPTEN_KEEPALIVE float demo_control( int slot, int which )
{
	const LabScene* scene = &demos[slot].scene;
	return which == 0 ? scene->control : which == 1 ? scene->controlMin : scene->controlMax;
}

// Whether a change to the slider shows only once the scene is made again
EMSCRIPTEN_KEEPALIVE bool demo_control_rebuilds( int slot )
{
	return demos[slot].scene.controlRebuilds;
}

EMSCRIPTEN_KEEPALIVE void demo_set_control( int slot, float value )
{
	demos[slot].scene.control = value;
}
