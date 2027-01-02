// SPDX-License-Identifier: MIT
#pragma once

#include "box2d/types.h"

#include <stdbool.h>
#include <stdint.h>

// A soft body's triangles as they are made. The first ringCount points go round the outline, counter-clockwise, and
// every line between two of them that follow each other is an edge of just one triangle. Corners are three to a
// triangle, counter-clockwise. Exits has a bit for each of a triangle's edges that leads out of the mesh, edge i from
// corner i to the next: its edges on the outline, or for a triangle without any, those to triangles fewer away from one
// that has.
typedef struct b2SoftBodyMesh
{
	b2Vec2* points;
	int* corners;
	uint8_t* exits;
	int pointCount, ringCount, triangleCount;
	int pointCapacity, cornerCapacity;
} b2SoftBodyMesh;

// False if the outline cannot be cut into triangles of about this size. Free the mesh only if it is made.
bool b2MakeSoftBodyMesh( b2SoftBodyMesh* mesh, const b2Vec2* outline, int count, float triangleSize );
void b2FreeSoftBodyMesh( b2SoftBodyMesh* mesh );
