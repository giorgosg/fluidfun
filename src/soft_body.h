// SPDX-License-Identifier: MIT
// Soft bodies, elastic bodies made of triangles (box2d/soft_body.h). The hooks that the world, the solver, snapshots
// and recordings call. None does anything in a world without soft bodies.
#pragma once

#include "box2d/id.h"
#include "box2d/types.h"

#include <stdbool.h>
#include <stdint.h>

typedef struct b2JointSim b2JointSim;
typedef struct b2World b2World;
typedef struct b2RecBuffer b2RecBuffer;
typedef struct b2SubStepContext b2SubStepContext;

// Before the step, with the world unlocked: wakes what a soft body reaches or rests on, and gathers the shapes each may
// touch
void b2PrepareSoftBodies( b2World* world, float timeStep );
// In the solver, after Box2D has moved its bodies in a sub-step
void b2SoftBodySubStep( b2SubStepContext* context, b2World* world, int subStepIndex, int subStepCount, float h );
// After the step: lets soft bodies and what they touch fall asleep together
void b2FinishSoftBodies( b2World* world, float timeStep );

void b2ExplodeSoftBodies( b2World* world, const b2Explosion* explosion );
// The soft body's own memory, for a body about to be destroyed
void b2RemoveSoftBody( b2World* world, int bodyIndex );
// Takes the soft body where its body was put
void b2MoveSoftBody( b2World* world, int bodyIndex );
void b2FreeSoftBodies( b2World* world );
// Whether a hinge holds a spot of a soft body, which the soft body solver then does
bool b2HoldsSoftSpot( b2World* world, const b2JointSim* joint );
// Where a point fixed in a body's frame is. In a soft body that is a spot of it, which moves as the soft body bends.
b2Pos b2GetSoftSpot( b2World* world, int bodyIndex, b2Vec2 localPoint );
// How many corners the outline has, and with points, where they are in the body's frame, counter-clockwise
int b2GetSoftBodyOutline( b2World* world, int bodyIndex, b2Vec2* points );

bool b2HasSoftBodies( const b2World* world );
void b2SerializeSoftBodies( const b2World* world, b2RecBuffer* buf );
bool b2DeserializeSoftBodies( b2World* world, const uint8_t* data, int size, int* cursor );
uint64_t b2HashSoftBodies( const b2World* world, uint64_t hash );
