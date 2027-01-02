// SPDX-License-Identifier: MIT

#pragma once

#include "base.h"
#include "id.h"
#include "math_functions.h"
#include "types.h"

/**
 * @defgroup soft_body Soft Bodies
 * @brief Elastic solids that come back to the shape they were made in.
 *
 * A soft body is a dynamic body that bends. It is made from an outline, which is cut into triangles, and the triangles
 * collide with Box2D's shapes, with other soft bodies and with liquid. Its body follows it: joints, forces, impulses,
 * gravity scale, sleep, queries, filters and friction are the body's own, through Box2D's usual calls, and
 * `b2DestroyBody` destroys it.
 * @{
 */

/// What to make a soft body of. Use b2DefaultSoftBodyDef().
/// @ingroup soft_body
typedef struct b2SoftBodyDef
{
	/// The outline's corners in order, either way round, in world space. Its lines must not cross (b2IsValidOutline).
	const b2Pos* points;

	/// How many corners, from 3
	int count;

	/// The velocity it starts with. Usually in meters per second.
	b2Vec2 linearVelocity;

	/// Usually in kg/m^2
	float density;

	/// The Coulomb friction coefficient, mixed with that of what it touches as Box2D mixes two shapes'
	float friction;

	/// How hard the whole soft body is pulled back to its shape, in 1/s^2. At 0 it bends freely.
	float stiffness;

	/// How hard each triangle is pulled back to its own shape and area, in 1/s^2. At 0 nothing holds the soft body
	/// together but its stiffness.
	float firmness;

	/// How fast its wobble dies out, in 1/s. It does not slow the soft body's motion as a whole.
	float damping;

	/// The length of a triangle's edge, usually in meters. Smaller triangles bend finer and cost more.
	float triangleSize;

	/// What it collides with
	b2Filter filter;

	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2SoftBodyDef;

/// Use this to initialize your soft body definition
/// @ingroup soft_body
B2_API b2SoftBodyDef b2DefaultSoftBodyDef( void );

/// Make a soft body. Its body starts at the soft body's center of mass, unrotated. Returns a null id if the outline is
/// not valid or cannot be cut into triangles of this size.
B2_API b2BodyId b2CreateSoftBody( b2WorldId worldId, const b2SoftBodyDef* def );

/// Whether a body is a soft body's. The functions below need one that is.
B2_API bool b2Body_IsSoft( b2BodyId bodyId );

/// Change how elastic a soft body is, see b2SoftBodyDef. Wakes it.
B2_API void b2SoftBody_SetElasticity( b2BodyId bodyId, float stiffness, float firmness, float damping );

/// The outline as it is now, counter-clockwise, which bends with the soft body. Returns how many points it has, which
/// stays the same while the soft body lives, and writes at most capacity of them.
B2_API int b2SoftBody_GetOutline( b2BodyId bodyId, b2Pos* points, int capacity );

/// Every corner of the soft body's triangles as it is now, those of the outline first. Returns how many there are, and
/// writes at most capacity of them. Their order stays the same while the soft body lives, so what they were right after
/// b2CreateSoftBody can serve as texture coordinates.
B2_API int b2SoftBody_GetPoints( b2BodyId bodyId, b2Pos* points, int capacity );

/// The soft body's triangles, as three indices each into b2SoftBody_GetPoints, counter-clockwise. Returns how many
/// indices there are, and writes at most capacity of them.
B2_API int b2SoftBody_GetTriangles( b2BodyId bodyId, int* indices, int capacity );

/** @} */
