// SPDX-License-Identifier: MIT
#pragma once

#include "box2d/soft_body.h"
#include "box2d/fluidfun.h"

#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

// Shared by the sample and the headless runner, so that both run the same scenes.
typedef enum LabSceneType
{
	lab_tank,
	lab_hole,
	lab_boat,
	lab_drum,
	lab_wheel,
	lab_waves,
	lab_splash,
	lab_drain,
	lab_pool,
	lab_drop,
	lab_layers,
	lab_chain,
	lab_tap,
	lab_lava,
	lab_space,
	lab_plunge,
	lab_mercury,
	lab_slime,
	lab_jelly,
	lab_basin,
	lab_sprinkler,
	lab_tiles,
	lab_blade,
	lab_sand,
	lab_beach,
	lab_damp,
	lab_soak,
	lab_vat,
	lab_heap,
	lab_tanks,
	lab_softBodies,
	lab_sceneCount
} LabSceneType;

#define LAB_MAX_BODIES 64
#define LAB_SOFT_BODY_COUNT 10
#define LAB_MAX_SEAMS 256
#define LAB_MAX_LIQUIDS 8

// What a scene is made from: the fluid's settings and those of its first liquid, which the other liquids of a scene
// start from
typedef struct LabDef
{
	b2FluidDef fluid;
	b2LiquidDef liquid;
	b2SoftBodyDef soft;
} LabDef;

typedef struct LabScene
{
	LabSceneType type;
	const char* name;

	// The part of the world to look at
	b2Vec2 viewCenter;
	float viewHalfWidth;

	// Tank settings
	float tankWidth;
	float tankHeight;
	float liquidWidth;
	float liquidHeight;

	// How the Deep Pool spawns its liquid: 0 a box, 2 a circle and 3 a hexagon, each as wide as the pool or as deep as
	// the control. 1 is a box too; it was the same box as a polygon while boxes spawned graded in rings.
	int poolShape;
	int crateCount;
	float crateHalfSize;

	// The tank's floor: 0 for one box, more for that many boxes side by side, as a tile map lays them, and below 0 for
	// a chain of that many segments, or as many plain segments with floorSegments set. With floorMixed set the tiles
	// come in four widths in turn. The seams between them, for probes.
	int floorTiles;
	bool floorMixed;
	bool floorSegments;
	float seamX[LAB_MAX_SEAMS];
	int seamCount;

	// Colour of liquid 0 in the sample, red, green and blue from 0 to 255, or all zero for the usual blue
	float color[3];

	// Substeps a scene asks for, or 0 for the usual 4. The sample sets it on opening the scene, and the headless runner
	// uses it unless LAB_SUBSTEPS says otherwise.
	int subSteps;

	// One setting a scene can be driven by, or a null label if it has none
	const char* controlLabel;
	float control, controlMin, controlMax;
	// The setting is built into the scene, so a change shows only once the scene is made again
	bool controlRebuilds;

	// Every moving or drawn body, for tests and frame dumps. Crates come first in tank scenes.
	b2BodyId bodies[LAB_MAX_BODIES];
	int bodyCount;
	// The bodies of Soft Bodies, the wet ones first
	b2BodyId softBodies[LAB_SOFT_BODY_COUNT];
	b2BodyId driven;
	b2JointId joint;
	float time;
	int leaked;
	// By the Deep Drain's pump, as area
	float pumped;
	int stall, longestStall;

	// The scene's liquids: its first, then any it adds
	b2LiquidId liquids[LAB_MAX_LIQUIDS];

	// A second liquid's settings, for scenes whose slider changes it
	b2LiquidDef second;

	// Liquid a scene keeps where it put it, such as a basin's water, as area at rest, so that it can move the rest back
	float keep;

	// Sand Mountain with its hopper plugged and filled afresh, to settle and be saved (sand_mountain.inl)
	bool plugged;

	// All the liquid the scene started with, as area at rest, for scenes that add liquid and take as much away
	float startArea;

	// A scene's emitter, or a pump's outlet, and a sensor it empties each step with the area it removed so far
	b2EmitterId emitter;
	b2ShapeId drain;
	float drained;

	// A sensor the scene blows the liquid along in each step, as a fan would
	b2ShapeId fan;
} LabScene;

LabScene LabDefaultScene( LabSceneType type );

/// Changes the settings a scene starts from, for scenes that show a liquid other than water. Call it on
/// LabDefaultDef before creating the scene.
void LabSceneSettings( LabSceneType type, LabDef* def );
LabDef LabDefaultDef( void );
b2FluidId LabCreateScene( b2WorldId worldId, LabScene* scene, const LabDef* def );

/// Call once per frame before b2World_Step. Drives whatever the scene moves.
void LabStepScene( LabScene* scene, b2FluidId fluid, float timeStep );

#ifdef __cplusplus
}
#endif
