// SPDX-License-Identifier: MIT
// Soft bodies: elastic bodies made of triangles, see box2d/soft_body.h.
//
// A soft body is a mesh of triangles whose corners carry its mass and move on their own. Its Box2D body follows the
// place where the whole shape lies over the corners best, and the body's shapes are the triangles as they are now, so
// that queries, sensors, debug drawing and liquid meet the soft body as it is bent. Box2D makes no contacts for those
// shapes (b2_isSoftBody): a contact between rigid bodies cannot bend one.
//
// In each sub-step, once Box2D has moved its bodies:
// - What the body's velocity gained from outside, from gravity, joints, forces, impulses and liquid, goes to the
//   corners as a rigid change of velocity. What a joint moved the body to close its gap moves them too.
// - The corners are pulled back to the shape: each triangle to its own shape and area, then all of them to the whole
//   shape, by shape matching (Mueller, Heidelberger, Teschner and Gross 2005, sections 3.3 and 3.4, with the goals
//   worked out from where the corners are about to be).
// - Each triangle meets the shapes near it through Box2D's own manifolds, and the corners of one soft body's outline
//   meet the other's outline. Sequential impulses with friction keep them apart, spread over a triangle's corners by
//   where the contact lies in it.
// - A hinge holds a spot of a soft body, which these impulses see to as well. Every other joint holds its body.
// - The body is set to the corners' place and mean motion.
#include "box2d/soft_body.h"

#include "aabb.h"
#include "body.h"
#include "broad_phase.h"
#include "contact.h"
#include "fluid.h"
#include "island.h"
#include "joint.h"
#include "physics_world.h"
#include "recording.h"
#include "shape.h"
#include "soft_body.h"
#include "soft_body_mesh.h"
#include "solver.h"
#include "solver_set.h"

#include "box2d/box2d.h"
#include "box2d/fluidfun.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define B2_SOFT_ITERATIONS 8

// The farthest anything may go between two looks for contacts, and how many looks a sub-step takes at most
#define B2_SOFT_MAX_TRAVEL ( 0.05f * b2_lengthUnitsPerMeter )
#define B2_SOFT_MAX_LOOKS 8

// Looks a second at least. A look pulls each triangle once, so with fewer of them a soft body is softer, and a thin tip
// under a pile gives way.
#define B2_SOFT_LOOK_RATE 240.0f

// How much stiffer a triangle is in its area than in its shape: rubber bulges rather than shrinks
#define B2_SOFT_AREA_STIFFNESS 20.0f

// How much of an overlap one look takes out, and how fast at most
#define B2_SOFT_OVERLAP_SHARE 0.2f
#define B2_SOFT_OVERLAP_SPEED ( 4.0f * b2_lengthUnitsPerMeter )

// A triangle below this share of its own area is pressed flat or turned inside out
#define B2_SOFT_FLAT_SHARE 0.06f

// What of a soft body goes into a snapshot as it is
typedef struct b2SoftBodyState
{
	int bodyId;
	int pointCount, ringCount, triangleCount;
	float stiffness, firmness, damping;
	float mass;
	// The corners are about this point, which follows the soft body in steps
	b2Pos origin;
	// The place of the whole shape about the origin
	b2Vec2 center;
	b2Rot rotation;
	// What the body was left with: any other velocity, transform or mass came from outside
	b2Vec2 linearVelocity;
	float angularVelocity;
	b2Pos bodyPosition;
	b2Rot bodyRotation;
} b2SoftBodyState;

// A triangle as it is during a look, about the soft body's origin
typedef struct b2SoftBodyTriangle
{
	b2AABB box;
	// False if it is pressed so flat that it has no shape, or inside out
	bool solid;
} b2SoftBodyTriangle;

// The ways out at a corner of the outline: those between the normals of the lines on either side of it, as the axis
// between the two and the least that such a way has along it
typedef struct b2SoftBodyCone
{
	b2Vec2 axis;
	float least;
} b2SoftBodyCone;

typedef struct b2SoftBodyContact
{
	// A triangle of soft body A against one of soft body B, or against a body
	struct b2SoftBody* softA;
	struct b2SoftBody* softB;
	const int* cornersA;
	const int* cornersB;
	float weightsA[3], weightsB[3];
	// Null for what does not move
	b2BodyState* state;
	float invMass, invInertia;
	b2Vec2 anchor;
	// From the look's start to the end of the sub-step
	float travel;
	// From A to B
	b2Vec2 normal;
	float separation, normalMass, tangentMass, friction, tangentSpeed;
	float normalImpulse, tangentImpulse;
	// Which triangle, which shape and which of their manifold's points
	int triangle, shapeId, pointId;
} b2SoftBodyContact;

// A hinge at a spot of a soft body, which is a point in one of its triangles. The other side is a spot too, or a body.
typedef struct b2SoftBodyHinge
{
	struct b2SoftBody* softA;
	struct b2SoftBody* softB;
	const int* cornersA;
	const int* cornersB;
	float weightsA[3], weightsB[3];
	b2JointSim* joint;
	// Null for what does not move
	b2BodyState* state;
	const b2BodySim* sim;
	float invMass, invInertia;
	b2Vec2 localAnchor;
	// For a look, with the time from its start to the end of the sub-step
	float travel;
	b2Vec2 anchor, bias, impulse;
	b2Mat22 mass;
	// The joint's impulse is on its body B, and this one is on side B
	float sign;
} b2SoftBodyHinge;

// What held a contact in the last look, per second, for it to start from in the next
typedef struct b2SoftBodyForce
{
	int triangle, shapeId, pointId;
	float normal, tangent;
} b2SoftBodyForce;

// A shape that a soft body touched in the last step it was awake
typedef struct b2SoftBodyTouch
{
	int shapeId;
	int generation;
} b2SoftBodyTouch;

b2DeclareArray( b2SoftBodyContact );
b2DeclareArray( b2SoftBodyHinge );
b2DeclareArray( b2SoftBodyForce );
b2DeclareArray( b2SoftBodyTouch );

typedef struct b2SoftBody
{
	b2SoftBodyState state;

	// One block, which a snapshot keeps as it is (LayOutSoftBody)
	void* memory;
	size_t byteCount;
	b2Vec2* points;
	b2Vec2* velocities;
	// The corners' places in the whole shape, about its center of mass
	b2Vec2* rest;
	float* invMass;
	int* corners;
	int* shapeIds;
	int* shapeGenerations;
	// Which of a triangle's edges lead out of the soft body, a bit each (b2SoftBodyMesh)
	uint8_t* exits;

	b2Array( b2SoftBodyTouch ) touches;
	// In the order of the contacts they were from
	b2Array( b2SoftBodyForce ) forces;

	// For the step
	b2SoftBodyTriangle* triangles;
	b2SoftBodyCone* cones;
	b2Vec2* goals;
	b2Array( int ) nearShapes;
	b2Array( b2SoftBodyContact ) contacts;
	b2AABB box;
	float speed;
	// Where the next contact's force is looked for first
	int nextForce;
} b2SoftBody;

// The islands that soft bodies join, by their root
typedef struct b2SoftBodyGroup
{
	int parent;
	float sleepTime;
	bool joined, splits;
} b2SoftBodyGroup;

b2DeclareArray( b2SoftBody );
b2DeclareArray( b2SoftBodyGroup );

typedef struct b2SoftBodyWorld
{
	b2Array( b2SoftBody ) bodies;
	// The soft bodies awake in this step, in order
	b2Array( int ) awake;
	// The hinges that hold spots of them in this step
	b2Array( b2SoftBodyHinge ) hinges;
	// For each island, in b2FinishSoftBodies
	b2Array( b2SoftBodyGroup ) groups;
} b2SoftBodyWorld;

b2SoftBodyDef b2DefaultSoftBodyDef( void )
{
	b2SoftBodyDef def = { 0 };
	def.density = 0.7f / ( b2_lengthUnitsPerMeter * b2_lengthUnitsPerMeter );
	def.friction = 0.7f;
	def.stiffness = 10000.0f;
	def.firmness = 20000.0f;
	def.damping = 20.0f;
	def.triangleSize = 0.2f * b2_lengthUnitsPerMeter;
	def.filter = b2DefaultFilter();
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

static float Area( b2Vec2 a, b2Vec2 b, b2Vec2 c )
{
	return 0.5f * b2Cross( b2Sub( b, a ), b2Sub( c, a ) );
}

static float RestArea( const b2SoftBody* soft, const int* k )
{
	return Area( soft->rest[k[0]], soft->rest[k[1]], soft->rest[k[2]] );
}

static b2Polygon MakeTriangle( b2Vec2 a, b2Vec2 b, b2Vec2 c )
{
	b2Polygon triangle = { 0 };
	triangle.vertices[0] = a;
	triangle.vertices[1] = b;
	triangle.vertices[2] = c;
	triangle.count = 3;
	for ( int i = 0; i < 3; ++i )
	{
		b2Vec2 edge = b2Sub( triangle.vertices[( i + 1 ) % 3], triangle.vertices[i] );
		triangle.normals[i] = b2Normalize( b2RightPerp( edge ) );
	}
	triangle.centroid = b2MulSV( 1.0f / 3.0f, b2Add( a, b2Add( b, c ) ) );
	return triangle;
}

// Points the arrays into the soft body's block, whose size follows from the counts. Everything in it is aligned to four
// bytes.
static size_t LayOutSoftBody( b2SoftBody* soft, void* memory )
{
	size_t points = (size_t)soft->state.pointCount, triangles = (size_t)soft->state.triangleCount;
	char* at = memory;
	size_t size = 0;
#define B2_SOFT_ARRAY( field, count )                                                                                  \
	soft->field = memory != NULL ? (void*)( at + size ) : NULL;                                                        \
	size += ( count ) * sizeof( *soft->field );
	B2_SOFT_ARRAY( points, points )
	B2_SOFT_ARRAY( velocities, points )
	B2_SOFT_ARRAY( rest, points )
	B2_SOFT_ARRAY( invMass, points )
	B2_SOFT_ARRAY( corners, 3 * triangles )
	B2_SOFT_ARRAY( shapeIds, triangles )
	B2_SOFT_ARRAY( shapeGenerations, triangles )
	B2_SOFT_ARRAY( exits, triangles )
#undef B2_SOFT_ARRAY
	return size;
}

static void AllocateSoftBody( b2SoftBody* soft )
{
	soft->byteCount = LayOutSoftBody( soft, NULL );
	soft->memory = b2AllocZero( soft->byteCount );
	LayOutSoftBody( soft, soft->memory );
	soft->triangles = b2Alloc( (size_t)soft->state.triangleCount * sizeof( b2SoftBodyTriangle ) );
	soft->cones = b2Alloc( (size_t)soft->state.ringCount * sizeof( b2SoftBodyCone ) );
	soft->goals = b2Alloc( (size_t)soft->state.pointCount * sizeof( b2Vec2 ) );
}

static void FreeSoftBody( b2SoftBody* soft )
{
	b2Free( soft->memory, soft->byteCount );
	b2Free( soft->triangles, (size_t)soft->state.triangleCount * sizeof( b2SoftBodyTriangle ) );
	b2Free( soft->cones, (size_t)soft->state.ringCount * sizeof( b2SoftBodyCone ) );
	b2Free( soft->goals, (size_t)soft->state.pointCount * sizeof( b2Vec2 ) );
	b2Array_Destroy( soft->touches );
	b2Array_Destroy( soft->forces );
	b2Array_Destroy( soft->nearShapes );
	b2Array_Destroy( soft->contacts );
}

static int FindSoftBody( const b2World* world, int bodyIndex )
{
	int count = world->softBodies != NULL ? world->softBodies->bodies.count : 0;
	for ( int i = 0; i < count; ++i )
	{
		if ( world->softBodies->bodies.data[i].state.bodyId == bodyIndex )
		{
			return i;
		}
	}
	return B2_NULL_INDEX;
}

static b2SoftBody* GetSoftBody( b2World* world, b2BodyId bodyId )
{
	b2Body* body = b2GetBodyFullId( world, bodyId );
	int index = ( body->flags & b2_isSoftBody ) != 0 ? FindSoftBody( world, body->id ) : B2_NULL_INDEX;
	B2_ASSERT( index != B2_NULL_INDEX );
	return index != B2_NULL_INDEX ? world->softBodies->bodies.data + index : NULL;
}

// A triangle's shape, or null if it was destroyed, which leaves the triangle passing through everything
static b2Shape* TriangleShape( b2World* world, const b2SoftBody* soft, int triangle )
{
	b2Shape* shape = world->shapes.data + soft->shapeIds[triangle];
	return shape->id == soft->shapeIds[triangle] && shape->generation == soft->shapeGenerations[triangle] ? shape
																										  : NULL;
}

static b2Vec2 CenterOf( const b2SoftBody* soft, const b2Vec2* points )
{
	b2Vec2 sum = b2Vec2_zero;
	float mass = 0.0f;
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		float m = 1.0f / soft->invMass[i];
		sum = b2MulAdd( sum, m, points[i] );
		mass += m;
	}
	return b2MulSV( 1.0f / mass, sum );
}

// Where the whole shape lies over the corners best. In two dimensions the rotation is an angle.
static void FitShape( b2SoftBody* soft, const b2Vec2* points )
{
	b2Vec2 center = CenterOf( soft, points );
	float cosine = 0.0f, sine = 0.0f;
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		float m = 1.0f / soft->invMass[i];
		b2Vec2 r = b2Sub( points[i], center );
		cosine += m * b2Dot( soft->rest[i], r );
		sine += m * b2Cross( soft->rest[i], r );
	}
	soft->state.center = center;
	soft->state.rotation = b2NormalizeRot( (b2Rot){ cosine, sine } );
}

// The motion of a rigid body with the corners' momentum and angular momentum about a point, their center of mass
static void GetRigidMotion( const b2SoftBody* soft, b2Vec2 center, b2Vec2* linearVelocity, float* angularVelocity )
{
	b2Vec2 momentum = b2Vec2_zero;
	float mass = 0.0f, spin = 0.0f, inertia = 0.0f;
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		float m = 1.0f / soft->invMass[i];
		b2Vec2 r = b2Sub( soft->points[i], center );
		momentum = b2MulAdd( momentum, m, soft->velocities[i] );
		mass += m;
		spin += m * b2Cross( r, soft->velocities[i] );
		inertia += m * b2Dot( r, r );
	}
	*linearVelocity = b2MulSV( 1.0f / mass, momentum );
	*angularVelocity = spin / inertia;
}

static void AddRigidMotion( b2SoftBody* soft, b2Vec2 linearVelocity, float angularVelocity )
{
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		b2Vec2 r = b2Sub( soft->points[i], soft->state.center );
		soft->velocities[i] = b2Add( soft->velocities[i], b2Add( linearVelocity, b2CrossSV( angularVelocity, r ) ) );
	}
}

// The mass of each triangle goes to its corners in equal parts
static void SetCornerMasses( b2SoftBody* soft, float density )
{
	memset( soft->invMass, 0, (size_t)soft->state.pointCount * sizeof( float ) );
	soft->state.mass = 0.0f;
	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		const int* k = soft->corners + 3 * t;
		float m = density * Area( soft->points[k[0]], soft->points[k[1]], soft->points[k[2]] );
		soft->state.mass += m;
		for ( int e = 0; e < 3; ++e )
		{
			soft->invMass[k[e]] += m / 3.0f;
		}
	}
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		soft->invMass[i] = 1.0f / soft->invMass[i];
	}
}

b2BodyId b2CreateSoftBody( b2WorldId worldId, const b2SoftBodyDef* def )
{
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( def->points != NULL && b2IsValidOutline( def->points, def->count ), b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidVec2( def->linearVelocity ), b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->density ) && def->density > 0.0f, b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->friction ) && def->friction >= 0.0f, b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->stiffness ) && def->stiffness >= 0.0f, b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->firmness ) && def->firmness >= 0.0f, b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->damping ) && def->damping >= 0.0f, b2_nullBodyId );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->triangleSize ) && def->triangleSize > B2_LINEAR_SLOP, b2_nullBodyId );

	b2World* world = b2GetWorldFromId( worldId );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return b2_nullBodyId;
	}

	b2Pos origin = def->points[0];
	size_t outlineBytes = (size_t)def->count * sizeof( b2Vec2 );
	b2Vec2* outline = b2Alloc( outlineBytes );
	for ( int i = 0; i < def->count; ++i )
	{
		outline[i] = b2SubPos( def->points[i], origin );
	}
	b2SoftBodyMesh mesh;
	bool made = b2MakeSoftBodyMesh( &mesh, outline, def->count, def->triangleSize );
	b2Free( outline, outlineBytes );
	if ( made == false )
	{
		b2Log( "b2CreateSoftBody: the outline cannot be cut into triangles of this size\n" );
		return b2_nullBodyId;
	}

	b2SoftBody soft;
	memset( &soft, 0, sizeof( soft ) );
	soft.state.pointCount = mesh.pointCount;
	soft.state.ringCount = mesh.ringCount;
	soft.state.triangleCount = mesh.triangleCount;
	soft.state.stiffness = def->stiffness;
	soft.state.firmness = def->firmness;
	soft.state.damping = def->damping;
	AllocateSoftBody( &soft );
	memcpy( soft.points, mesh.points, (size_t)mesh.pointCount * sizeof( b2Vec2 ) );
	memcpy( soft.corners, mesh.corners, 3 * (size_t)mesh.triangleCount * sizeof( int ) );
	memcpy( soft.exits, mesh.exits, (size_t)mesh.triangleCount );
	b2FreeSoftBodyMesh( &mesh );

	SetCornerMasses( &soft, def->density );
	b2Vec2 center = CenterOf( &soft, soft.points );
	float inertia = 0.0f;
	for ( int i = 0; i < soft.state.pointCount; ++i )
	{
		soft.rest[i] = b2Sub( soft.points[i], center );
		soft.points[i] = soft.rest[i];
		soft.velocities[i] = def->linearVelocity;
		inertia += b2Dot( soft.rest[i], soft.rest[i] ) / soft.invMass[i];
	}
	soft.state.origin = b2OffsetPos( origin, center );
	soft.state.rotation = b2Rot_identity;
	soft.state.linearVelocity = def->linearVelocity;
	soft.state.bodyPosition = soft.state.origin;
	soft.state.bodyRotation = b2Rot_identity;

	// The body and its shapes are part of this call in a recording, not calls of their own
	b2Recording* recording = world->recording;
	world->recording = NULL;
	b2BodyDef bodyDef = b2DefaultBodyDef();
	bodyDef.type = b2_dynamicBody;
	bodyDef.position = soft.state.origin;
	bodyDef.linearVelocity = def->linearVelocity;
	b2BodyId bodyId = b2CreateBody( worldId, &bodyDef );
	soft.state.bodyId = bodyId.index1 - 1;
	b2Body* body = b2GetBodyFullId( world, bodyId );
	body->flags |= b2_isSoftBody;
	b2GetBodySim( world, body )->flags |= b2_isSoftBody;
	b2GetBodyState( world, body )->flags |= b2_isSoftBody;

	b2ShapeDef shapeDef = b2DefaultShapeDef();
	shapeDef.updateBodyMass = false;
	shapeDef.density = def->density;
	shapeDef.material.friction = def->friction;
	shapeDef.filter = def->filter;
	for ( int t = 0; t < soft.state.triangleCount; ++t )
	{
		const int* k = soft.corners + 3 * t;
		b2Polygon polygon = MakeTriangle( soft.rest[k[0]], soft.rest[k[1]], soft.rest[k[2]] );
		b2ShapeId shapeId = b2CreatePolygonShape( bodyId, &shapeDef, &polygon );
		soft.shapeIds[t] = shapeId.index1 - 1;
		soft.shapeGenerations[t] = shapeId.generation;
	}
	b2Body_SetMassData( bodyId, (b2MassData){ .mass = soft.state.mass, .rotationalInertia = inertia } );
	world->recording = recording;

	if ( world->softBodies == NULL )
	{
		world->softBodies = b2AllocZero( sizeof( b2SoftBodyWorld ) );
	}
	b2Array_Push( world->softBodies->bodies, soft );

	B2_REC_CREATE( world, CreateSoftBody, bodyId, worldId, def->linearVelocity, def->density, def->friction,
				   def->stiffness, def->firmness, def->damping, def->triangleSize, def->filter,
				   { def->count, def->points } );
	return bodyId;
}

// Whether the shape a soft body touched is still there, and its body
static b2Body* GetTouchedBody( b2World* world, const b2SoftBodyTouch* touch )
{
	const b2Shape* shape = world->shapes.data + touch->shapeId;
	if ( shape->id != touch->shapeId || shape->generation != touch->generation )
	{
		return NULL;
	}
	b2Body* body = world->bodies.data + shape->bodyId;
	return body->setIndex != b2_disabledSet ? body : NULL;
}

// Only one of two soft bodies that touch keeps the touch, so when it goes it wakes the other
static void ForgetTouches( b2World* world, b2SoftBody* soft )
{
	for ( int i = 0; i < soft->touches.count; ++i )
	{
		b2Body* other = GetTouchedBody( world, soft->touches.data + i );
		if ( other != NULL )
		{
			b2WakeBody( world, other );
		}
	}
	b2Array_Clear( soft->touches );
}

void b2RemoveSoftBody( b2World* world, int bodyIndex )
{
	int index = FindSoftBody( world, bodyIndex );
	if ( index == B2_NULL_INDEX )
	{
		return;
	}
	b2SoftBodyWorld* softBodies = world->softBodies;
	ForgetTouches( world, softBodies->bodies.data + index );
	FreeSoftBody( softBodies->bodies.data + index );
	// The rest keep their order, which their contacts are solved in
	softBodies->bodies.count -= 1;
	memmove( softBodies->bodies.data + index, softBodies->bodies.data + index + 1,
			 (size_t)( softBodies->bodies.count - index ) * sizeof( b2SoftBody ) );
}

void b2FreeSoftBodies( b2World* world )
{
	b2SoftBodyWorld* softBodies = world->softBodies;
	if ( softBodies == NULL )
	{
		return;
	}
	for ( int i = 0; i < softBodies->bodies.count; ++i )
	{
		FreeSoftBody( softBodies->bodies.data + i );
	}
	b2Array_Destroy( softBodies->bodies );
	b2Array_Destroy( softBodies->awake );
	b2Array_Destroy( softBodies->hinges );
	b2Array_Destroy( softBodies->groups );
	b2Free( softBodies, sizeof( b2SoftBodyWorld ) );
	world->softBodies = NULL;
}

bool b2Body_IsSoft( b2BodyId bodyId )
{
	b2World* world = b2GetWorld( bodyId.world0 );
	return ( b2GetBodyFullId( world, bodyId )->flags & b2_isSoftBody ) != 0;
}

void b2SoftBody_SetElasticity( b2BodyId bodyId, float stiffness, float firmness, float damping )
{
	B2_CHECK_INPUT( b2IsValidFloat( stiffness ) && stiffness >= 0.0f );
	B2_CHECK_INPUT( b2IsValidFloat( firmness ) && firmness >= 0.0f );
	B2_CHECK_INPUT( b2IsValidFloat( damping ) && damping >= 0.0f );
	b2World* world = b2GetWorldLocked( bodyId.world0 );
	b2SoftBody* soft = world != NULL ? GetSoftBody( world, bodyId ) : NULL;
	if ( soft == NULL )
	{
		return;
	}
	B2_REC( world, SoftBodySetElasticity, bodyId, stiffness, firmness, damping );
	soft->state.stiffness = stiffness;
	soft->state.firmness = firmness;
	soft->state.damping = damping;
	b2WakeBody( world, b2GetBodyFullId( world, bodyId ) );
}

int b2SoftBody_GetPoints( b2BodyId bodyId, b2Pos* points, int capacity )
{
	const b2SoftBody* soft = GetSoftBody( b2GetWorld( bodyId.world0 ), bodyId );
	if ( soft == NULL )
	{
		return 0;
	}
	for ( int i = 0; i < b2MinInt( soft->state.pointCount, capacity ); ++i )
	{
		points[i] = b2OffsetPos( soft->state.origin, soft->points[i] );
	}
	return soft->state.pointCount;
}

int b2SoftBody_GetOutline( b2BodyId bodyId, b2Pos* points, int capacity )
{
	const b2SoftBody* soft = GetSoftBody( b2GetWorld( bodyId.world0 ), bodyId );
	if ( soft == NULL )
	{
		return 0;
	}
	b2SoftBody_GetPoints( bodyId, points, b2MinInt( soft->state.ringCount, capacity ) );
	return soft->state.ringCount;
}

int b2SoftBody_GetTriangles( b2BodyId bodyId, int* indices, int capacity )
{
	const b2SoftBody* soft = GetSoftBody( b2GetWorld( bodyId.world0 ), bodyId );
	if ( soft == NULL )
	{
		return 0;
	}
	int count = 3 * soft->state.triangleCount;
	if ( capacity > 0 )
	{
		memcpy( indices, soft->corners, (size_t)b2MinInt( count, capacity ) * sizeof( int ) );
	}
	return count;
}

int b2GetSoftBodyOutline( b2World* world, int bodyIndex, b2Vec2* points )
{
	const b2SoftBody* soft = world->softBodies->bodies.data + FindSoftBody( world, bodyIndex );
	if ( points != NULL )
	{
		b2WorldTransform transform = b2GetBodyTransform( world, bodyIndex );
		b2Vec2 offset = b2SubPos( soft->state.origin, transform.p );
		for ( int i = 0; i < soft->state.ringCount; ++i )
		{
			points[i] = b2InvRotateVector( transform.q, b2Add( offset, soft->points[i] ) );
		}
	}
	return soft->state.ringCount;
}

static float GetBodySpeed( const b2BodySim* sim, const b2BodyState* state )
{
	return b2Length( state->linearVelocity ) + b2AbsFloat( state->angularVelocity ) * sim->maxExtent;
}

static b2AABB Grow( b2AABB box, float margin )
{
	b2Vec2 m = { margin, margin };
	return (b2AABB){ b2Sub( box.lowerBound, m ), b2Add( box.upperBound, m ) };
}

static b2AABB BoxAbout( b2AABB box, b2Pos origin )
{
	return (b2AABB){
		b2SubPos( b2ToPos( box.lowerBound ), origin ),
		b2SubPos( b2ToPos( box.upperBound ), origin ),
	};
}

static b2AABB TriangleBox( const b2SoftBody* soft, int triangle )
{
	const int* k = soft->corners + 3 * triangle;
	b2Vec2 a = soft->points[k[0]], b = soft->points[k[1]], c = soft->points[k[2]];
	return (b2AABB){ b2Min( a, b2Min( b, c ) ), b2Max( a, b2Max( b, c ) ) };
}

static void MeasureSoftBody( b2SoftBody* soft )
{
	b2AABB box = { soft->points[0], soft->points[0] };
	float speed = 0.0f;
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		box.lowerBound = b2Min( box.lowerBound, soft->points[i] );
		box.upperBound = b2Max( box.upperBound, soft->points[i] );
		speed = b2MaxFloat( speed, b2LengthSquared( soft->velocities[i] ) );
	}
	soft->box = box;
	soft->speed = sqrtf( speed );
}

static bool SoftBodyReaches( const b2SoftBody* soft, b2AABB box, float margin )
{
	box = Grow( box, margin );
	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		if ( b2AABB_Overlaps( box, TriangleBox( soft, t ) ) )
		{
			return true;
		}
	}
	return false;
}

void b2MoveSoftBody( b2World* world, int bodyIndex )
{
	int index = FindSoftBody( world, bodyIndex );
	if ( index == B2_NULL_INDEX )
	{
		return;
	}
	b2SoftBody* soft = world->softBodies->bodies.data + index;
	b2SoftBodyState* s = &soft->state;
	const b2BodySim* sim = b2GetBodySim( world, world->bodies.data + bodyIndex );
	b2WorldTransform transform = sim->transform;
	b2Rot turn = b2InvMulRot( s->bodyRotation, transform.q );
	for ( int i = 0; i < s->pointCount; ++i )
	{
		b2Vec2 r = b2RotateVector( turn, b2Sub( soft->points[i], s->center ) );
		soft->points[i] = r;
		soft->velocities[i] = b2RotateVector( turn, soft->velocities[i] );
	}
	// The body keeps its velocity, and what the corners have beyond it turns
	b2Vec2 turned = b2RotateVector( turn, s->linearVelocity );
	s->origin = sim->center;
	s->center = b2Vec2_zero;
	AddRigidMotion( soft, b2Sub( s->linearVelocity, turned ), 0.0f );
	s->rotation = b2MulRot( turn, s->rotation );
	s->bodyPosition = transform.p;
	s->bodyRotation = transform.q;
	MeasureSoftBody( soft );
}

// Takes up what was done to the body since the last step that is neither a move nor a change of velocity
static void FollowBody( b2World* world, b2SoftBody* soft )
{
	b2SoftBodyState* s = &soft->state;
	b2Body* body = world->bodies.data + s->bodyId;

	// Its mass was changed, through its shapes' density or b2Body_SetMassData
	if ( body->mass != s->mass && body->mass > 0.0f )
	{
		float share = s->mass / body->mass;
		for ( int i = 0; i < s->pointCount; ++i )
		{
			soft->invMass[i] *= share;
		}
		s->mass = body->mass;
	}

	if ( body->setIndex != b2_awakeSet )
	{
		// A body that wakes does so at rest
		memset( soft->velocities, 0, (size_t)s->pointCount * sizeof( b2Vec2 ) );
		s->linearVelocity = b2Vec2_zero;
		s->angularVelocity = 0.0f;
	}

	// The corners stay close to their origin, far from the world's too
	if ( b2LengthSquared( s->center ) > b2_lengthUnitsPerMeter * b2_lengthUnitsPerMeter )
	{
		b2Vec2 shift = s->center;
		s->origin = b2OffsetPos( s->origin, shift );
		for ( int i = 0; i < s->pointCount; ++i )
		{
			soft->points[i] = b2Sub( soft->points[i], shift );
		}
		s->center = b2Vec2_zero;
	}
	MeasureSoftBody( soft );
}

typedef struct b2SoftBodyNearContext
{
	b2World* world;
	b2SoftBody* soft;
	float timeStep;
	// Looking for what has to wake, or for what the soft body may touch
	bool wake;
} b2SoftBodyNearContext;

static bool NearShapeCallback( int proxyId, uint64_t userData, void* context )
{
	B2_UNUSED( proxyId );
	b2SoftBodyNearContext* c = context;
	b2World* world = c->world;
	b2SoftBody* soft = c->soft;
	b2Shape* shape = world->shapes.data + (int)userData;
	b2Body* body = world->bodies.data + shape->bodyId;
	if ( shape->sensorIndex != B2_NULL_INDEX || body->id == soft->state.bodyId )
	{
		return true;
	}
	b2Body* softBody = world->bodies.data + soft->state.bodyId;
	bool awake = body->setIndex == b2_awakeSet, softAwake = softBody->setIndex == b2_awakeSet;
	b2BodySim* sim = b2GetBodySim( world, body );
	float speed = awake ? GetBodySpeed( sim, b2GetBodyState( world, body ) ) : 0.0f;
	b2AABB box = BoxAbout( shape->aabb, soft->state.origin );

	if ( c->wake )
	{
		// What moves wakes what it is about to reach, before it does
		bool wakes = awake && softAwake == false && speed > body->sleepThreshold;
		bool isWoken = softAwake && body->setIndex >= b2_firstSleepingSet && soft->speed > softBody->sleepThreshold;
		if ( wakes == false && isWoken == false )
		{
			return true;
		}
		float margin = ( soft->speed + speed ) * c->timeStep + B2_SPECULATIVE_DISTANCE;
		if ( b2ShouldBodiesCollide( world, softBody, body ) && SoftBodyReaches( soft, box, margin ) )
		{
			b2WakeBody( world, wakes ? softBody : body );
		}
		return true;
	}

	// Two that are awake meet outline to outline. An awake one meets a sleeping one's shapes.
	if ( awake && ( body->flags & b2_isSoftBody ) != 0 )
	{
		return true;
	}
	float margin = ( soft->speed + speed ) * c->timeStep + B2_SOFT_MAX_TRAVEL;
	if ( b2AABB_Overlaps( Grow( box, margin ), soft->box ) && b2ShouldBodiesCollide( world, softBody, body ) )
	{
		b2Array_Push( soft->nearShapes, shape->id );
	}
	return true;
}

static void QueryNear( b2SoftBodyNearContext* context, int firstType, float reach )
{
	const b2SoftBody* soft = context->soft;
	b2AABB box = b2OffsetAABB( Grow( soft->box, reach + B2_SOFT_MAX_TRAVEL ), soft->state.origin );
	for ( int type = firstType; type < b2_bodyTypeCount; ++type )
	{
		b2DynamicTree_OverlapAABB( context->world->broadPhase.trees + type, box, B2_DEFAULT_MASK_BITS,
								   NearShapeCallback, context );
	}
}

static int CompareInts( const void* a, const void* b )
{
	int left = *(const int*)a, right = *(const int*)b;
	return ( left > right ) - ( left < right );
}

void b2PrepareSoftBodies( b2World* world, float timeStep )
{
	b2SoftBodyWorld* softBodies = world->softBodies;
	if ( softBodies == NULL || softBodies->bodies.count == 0 )
	{
		return;
	}
	b2SoftBody* list = softBodies->bodies.data;
	int count = softBodies->bodies.count;

	bool anyAwake = false;
	for ( int i = 0; i < count; ++i )
	{
		if ( world->bodies.data[list[i].state.bodyId].setIndex != b2_disabledSet )
		{
			FollowBody( world, list + i );
		}
		else
		{
			ForgetTouches( world, list + i );
		}
	}
	float fastest = 0.0f;
	const b2SolverSet* awakeSet = world->solverSets.data + b2_awakeSet;
	for ( int i = 0; i < awakeSet->bodySims.count; ++i )
	{
		fastest = b2MaxFloat( fastest, GetBodySpeed( awakeSet->bodySims.data + i, awakeSet->bodyStates.data + i ) );
		anyAwake = true;
	}

	for ( int i = 0; i < count && anyAwake; ++i )
	{
		if ( world->bodies.data[list[i].state.bodyId].setIndex != b2_disabledSet )
		{
			b2SoftBodyNearContext context = { world, list + i, timeStep, true };
			QueryNear( &context, b2_kinematicBody, ( list[i].speed + fastest ) * timeStep );
		}
	}

	// What touches sleeps and wakes together, as an island does, and losing what it touched wakes a soft body
	bool changed = true;
	while ( changed )
	{
		changed = false;
		for ( int i = 0; i < count; ++i )
		{
			b2Body* body = world->bodies.data + list[i].state.bodyId;
			for ( int j = 0; j < list[i].touches.count; ++j )
			{
				b2Body* other = GetTouchedBody( world, list[i].touches.data + j );
				bool awake = body->setIndex == b2_awakeSet;
				bool otherAwake = other != NULL && other->type == b2_dynamicBody && other->setIndex == b2_awakeSet;
				if ( awake == false && ( other == NULL || otherAwake ) )
				{
					changed = b2WakeBody( world, body ) || changed;
				}
				else if ( awake && other != NULL && otherAwake == false )
				{
					changed = b2WakeBody( world, other ) || changed;
				}
			}
		}
	}

	for ( int i = 0; i < count; ++i )
	{
		// A joint's other body can still wake a soft body while the step looks for contacts
		b2SoftBody* soft = list + i;
		const b2Body* body = world->bodies.data + soft->state.bodyId;
		b2Array_Clear( soft->nearShapes );
		if ( body->setIndex == b2_awakeSet || ( body->setIndex != b2_disabledSet && body->jointCount > 0 ) )
		{
			b2SoftBodyNearContext context = { world, soft, timeStep, false };
			QueryNear( &context, b2_staticBody, ( soft->speed + fastest ) * timeStep );
			if ( soft->nearShapes.count > 1 )
			{
				qsort( soft->nearShapes.data, (size_t)soft->nearShapes.count, sizeof( int ), CompareInts );
			}
		}
	}
}

typedef struct b2SoftBodyStepContext
{
	b2World* world;
	// Of a look, and of the whole sub-step
	float h, subStep;
	// How long before the end of the sub-step this look is
	float back;
	bool last;
} b2SoftBodyStepContext;

static b2SoftBody* GetAwakeSoftBody( const b2World* world, int index )
{
	return world->softBodies->bodies.data + world->softBodies->awake.data[index];
}

// A joint closes its gap by moving its bodies and then takes the speed of that back, so what the body moved beyond its
// speed is the joint's, and the soft body goes along
static void FollowJoints( b2SoftBody* soft, const b2BodySim* sim, const b2BodyState* state, float h )
{
	b2SoftBodyState* s = &soft->state;
	b2Vec2 center = b2Add( b2SubPos( sim->center, s->origin ), state->deltaPosition );
	b2Vec2 expected = b2MulAdd( s->center, h, state->linearVelocity );
	b2Rot turn = b2InvMulRot( b2IntegrateRotation( s->rotation, h * state->angularVelocity ),
							  b2MulRot( state->deltaRotation, sim->transform.q ) );
	b2Vec2 move = b2Sub( center, expected );
	for ( int i = 0; i < s->pointCount; ++i )
	{
		b2Vec2 arm = b2Sub( soft->points[i], s->center );
		soft->points[i] = b2Add( b2Add( s->center, move ), b2RotateVector( turn, arm ) );
	}
}

static void BeginSubStepTask( int startIndex, int endIndex, int workerIndex, void* context )
{
	B2_UNUSED( workerIndex );
	const b2SoftBodyStepContext* c = context;
	b2World* world = c->world;
	const b2SolverSet* awakeSet = world->solverSets.data + b2_awakeSet;
	for ( int index = startIndex; index < endIndex; ++index )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, index );
		const b2Body* softBody = world->bodies.data + soft->state.bodyId;
		const b2BodyState* state = awakeSet->bodyStates.data + softBody->localIndex;
		FitShape( soft, soft->points );
		if ( softBody->jointCount > 0 )
		{
			FollowJoints( soft, awakeSet->bodySims.data + softBody->localIndex, state, c->h );
			FitShape( soft, soft->points );
		}
		AddRigidMotion( soft, b2Sub( state->linearVelocity, soft->state.linearVelocity ),
						state->angularVelocity - soft->state.angularVelocity );
		MeasureSoftBody( soft );
		for ( int i = 0; i < soft->nearShapes.count; ++i )
		{
			const b2Body* body = world->bodies.data + world->shapes.data[soft->nearShapes.data[i]].bodyId;
			if ( body->setIndex == b2_awakeSet )
			{
				const b2BodySim* sim = awakeSet->bodySims.data + body->localIndex;
				soft->speed =
					b2MaxFloat( soft->speed, GetBodySpeed( sim, awakeSet->bodyStates.data + body->localIndex ) );
			}
		}
	}
}

// Pulls each triangle back to its own shape, and then to its own area
static void PullTriangle( b2SoftBody* soft, const int* k, float shapeShare, float areaShare )
{
	b2Vec2* p = soft->goals;
	float m[3], mass = 0.0f;
	b2Vec2 center = b2Vec2_zero, restCenter = b2Vec2_zero;
	for ( int e = 0; e < 3; ++e )
	{
		m[e] = 1.0f / soft->invMass[k[e]];
		mass += m[e];
		center = b2MulAdd( center, m[e], p[k[e]] );
		restCenter = b2MulAdd( restCenter, m[e], soft->rest[k[e]] );
	}
	center = b2MulSV( 1.0f / mass, center );
	restCenter = b2MulSV( 1.0f / mass, restCenter );

	float cosine = 0.0f, sine = 0.0f;
	for ( int e = 0; e < 3; ++e )
	{
		b2Vec2 a = b2Sub( soft->rest[k[e]], restCenter ), b = b2Sub( p[k[e]], center );
		cosine += m[e] * b2Dot( a, b );
		sine += m[e] * b2Cross( a, b );
	}
	b2Rot q = b2NormalizeRot( (b2Rot){ cosine, sine } );
	for ( int e = 0; e < 3; ++e )
	{
		b2Vec2 goal = b2Add( center, b2RotateVector( q, b2Sub( soft->rest[k[e]], restCenter ) ) );
		p[k[e]] = b2Lerp( p[k[e]], goal, shapeShare );
	}

	// A step of a constraint on the area along its slope (Mueller, Heidelberger, Hennix and Ratcliff 2007,
	// section 3.3). The area has a sign, so this also turns a triangle back that was pressed inside out.
	b2Vec2 slope[3];
	float denominator = 0.0f, invMass = 0.0f, restArea = RestArea( soft, k );
	for ( int e = 0; e < 3; ++e )
	{
		slope[e] = b2MulSV( 0.5f, b2LeftPerp( b2Sub( p[k[( e + 2 ) % 3]], p[k[( e + 1 ) % 3]] ) ) );
		denominator += soft->invMass[k[e]] * b2Dot( slope[e], slope[e] );
		invMass += soft->invMass[k[e]];
	}
	// Pressed to a sliver its slope is next to nothing, and a step that reached the area at once would fling it
	denominator = b2MaxFloat( denominator, restArea * invMass / 6.0f );
	float step = areaShare * ( restArea - Area( p[k[0]], p[k[1]], p[k[2]] ) ) / denominator;
	for ( int e = 0; e < 3; ++e )
	{
		p[k[e]] = b2MulAdd( p[k[e]], step * soft->invMass[k[e]], slope[e] );
	}
}

// The share of the way a pull of this strength goes in a time, which is stable at any strength
static float PullShare( float strength, float h )
{
	float k = strength * h * h;
	return k / ( 1.0f + k );
}

static void PullSoftBody( b2SoftBody* soft, float h )
{
	b2SoftBodyState* s = &soft->state;
	b2Vec2* p = soft->goals;
	for ( int i = 0; i < s->pointCount; ++i )
	{
		p[i] = b2MulAdd( soft->points[i], h, soft->velocities[i] );
	}
	if ( s->firmness > 0.0f )
	{
		float shapeShare = PullShare( s->firmness, h ),
			  areaShare = PullShare( B2_SOFT_AREA_STIFFNESS * s->firmness, h );
		for ( int t = 0; t < s->triangleCount; ++t )
		{
			PullTriangle( soft, soft->corners + 3 * t, shapeShare, areaShare );
		}
	}
	FitShape( soft, p );
	float share = PullShare( s->stiffness, h );
	for ( int i = 0; i < s->pointCount; ++i )
	{
		b2Vec2 goal = b2Add( s->center, b2RotateVector( s->rotation, soft->rest[i] ) );
		soft->velocities[i] = b2MulSV( 1.0f / h, b2Sub( b2Lerp( p[i], goal, share ), soft->points[i] ) );
	}
}

// Slows what is not the soft body's motion as a whole (Mueller et al. 2007, section 3.5)
static void DampSoftBody( b2SoftBody* soft, float h )
{
	b2Vec2 center = CenterOf( soft, soft->points ), v;
	float w, keep = 1.0f / ( 1.0f + h * soft->state.damping );
	GetRigidMotion( soft, center, &v, &w );
	for ( int i = 0; i < soft->state.pointCount; ++i )
	{
		b2Vec2 rigid = b2Add( v, b2CrossSV( w, b2Sub( soft->points[i], center ) ) );
		soft->velocities[i] = b2Lerp( rigid, soft->velocities[i], keep );
	}
}

// A triangle pressed flat or inside out touches nothing until it has turned back, which its pulls always make it do if
// nothing holds it. Meanwhile what pressed it meets the triangles behind, and then has to leave through the outline.
static void MakeLookTriangles( b2SoftBody* soft )
{
	MeasureSoftBody( soft );
	int ringCount = soft->state.ringCount;
	b2Vec2 before = b2Normalize( b2RightPerp( b2Sub( soft->points[0], soft->points[ringCount - 1] ) ) );
	for ( int i = 0; i < ringCount; ++i )
	{
		b2Vec2 after =
			b2Normalize( b2RightPerp( b2Sub( soft->points[i + 1 < ringCount ? i + 1 : 0], soft->points[i] ) ) );
		b2Vec2 axis = b2Normalize( b2Add( before, after ) );
		// A little wider, as the soft body bends between two looks
		soft->cones[i] = (b2SoftBodyCone){ axis, b2Dot( axis, after ) - 0.1f };
		before = after;
	}
	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		const int* k = soft->corners + 3 * t;
		b2SoftBodyTriangle* triangle = soft->triangles + t;
		b2Vec2 a = soft->points[k[0]], b = soft->points[k[1]], c = soft->points[k[2]];
		float area = Area( a, b, c ), restArea = RestArea( soft, k );
		triangle->box = TriangleBox( soft, t );
		triangle->solid = area > B2_SOFT_FLAT_SHARE * restArea;
	}
}

static void PullTask( int startIndex, int endIndex, int workerIndex, void* context )
{
	B2_UNUSED( workerIndex );
	const b2SoftBodyStepContext* c = context;
	for ( int index = startIndex; index < endIndex; ++index )
	{
		b2SoftBody* soft = GetAwakeSoftBody( c->world, index );
		PullSoftBody( soft, c->h );
		DampSoftBody( soft, c->h );
		MakeLookTriangles( soft );
	}
}

// How much of a triangle's corners a point in it is made of
static void GetWeights( const b2SoftBody* soft, const int* k, b2Vec2 point, float weights[3] )
{
	b2Vec2 a = soft->points[k[0]], b = soft->points[k[1]], c = soft->points[k[2]];
	float area = Area( a, b, c );
	if ( b2AbsFloat( area ) < 1e-2f * RestArea( soft, k ) )
	{
		weights[0] = weights[1] = weights[2] = 1.0f / 3.0f;
		return;
	}
	weights[0] = b2ClampFloat( Area( point, b, c ) / area, 0.0f, 1.0f );
	weights[1] = b2ClampFloat( Area( a, point, c ) / area, 0.0f, 1.0f );
	weights[2] = b2ClampFloat( Area( a, b, point ) / area, 0.0f, 1.0f );
	float sum = weights[0] + weights[1] + weights[2];
	for ( int e = 0; e < 3; ++e )
	{
		weights[e] /= sum;
	}
}

static float GetPointInvMass( const b2SoftBody* soft, const int* k, const float weights[3] )
{
	float invMass = 0.0f;
	for ( int e = 0; e < 3; ++e )
	{
		invMass += weights[e] * weights[e] * soft->invMass[k[e]];
	}
	return invMass;
}

// The points, one on each side, are about soft body A's origin
static void AddContact( const b2SoftBodyContact* base, b2Vec2 point, b2Vec2 otherPoint, b2Vec2 bodyCenter, float h )
{
	b2SoftBody* softA = base->softA;
	b2SoftBodyContact contact = *base;
	GetWeights( softA, contact.cornersA, point, contact.weightsA );
	float k = GetPointInvMass( softA, contact.cornersA, contact.weightsA ), tangentK;
	if ( contact.softB != NULL )
	{
		b2Vec2 pointB = b2Sub( otherPoint, b2SubPos( contact.softB->state.origin, softA->state.origin ) );
		GetWeights( contact.softB, contact.cornersB, pointB, contact.weightsB );
		k += GetPointInvMass( contact.softB, contact.cornersB, contact.weightsB );
		tangentK = k;
	}
	else
	{
		contact.anchor = b2Sub( otherPoint, bodyCenter );
		float rn = b2Cross( contact.anchor, contact.normal ), rt = b2Dot( contact.anchor, contact.normal );
		tangentK = k + contact.invMass + contact.invInertia * rt * rt;
		k += contact.invMass + contact.invInertia * rn * rn;
	}
	contact.normalMass = 1.0f / k;
	contact.tangentMass = 1.0f / tangentK;

	// Contacts come in much the same order every time, so the one sought is mostly the next
	int count = softA->forces.count;
	for ( int i = 0; i < count; ++i )
	{
		int index = softA->nextForce + i < count ? softA->nextForce + i : softA->nextForce + i - count;
		const b2SoftBodyForce* force = softA->forces.data + index;
		if ( force->triangle == contact.triangle && force->shapeId == contact.shapeId &&
			 force->pointId == contact.pointId )
		{
			contact.normalImpulse = h * force->normal;
			contact.tangentImpulse = h * force->tangent;
			softA->nextForce = index + 1 < count ? index + 1 : 0;
			break;
		}
	}
	b2Array_Push( softA->contacts, contact );
}

// Triangle against shape, both about the same origin. The normal goes from the triangle to the shape.
static b2LocalManifold CollideTriangle( const b2Polygon* triangle, const b2Shape* shape, b2Transform transform )
{
	b2LocalManifold m = { 0 };
	b2Transform inverse = { b2InvRotateVector( transform.q, b2Neg( transform.p ) ), b2InvertRot( transform.q ) };
	switch ( shape->type )
	{
		case b2_polygonShape:
			return b2CollidePolygons( triangle, &shape->polygon, transform );
		case b2_circleShape:
			return b2CollidePolygonAndCircle( triangle, &shape->circle, transform );
		case b2_capsuleShape:
			return b2CollidePolygonAndCapsule( triangle, &shape->capsule, transform );
		case b2_segmentShape:
			m = b2CollideSegmentAndPolygon( &shape->segment, triangle, inverse );
			break;
		case b2_chainSegmentShape:
		{
			b2SimplexCache cache = { 0 };
			m = b2CollideChainSegmentAndPolygon( &shape->chainSegment, triangle, inverse, &cache );
			break;
		}
		default:
			break;
	}
	m.normal = b2Neg( b2RotateVector( transform.q, m.normal ) );
	for ( int i = 0; i < m.pointCount; ++i )
	{
		m.points[i].point = b2TransformPoint( transform, m.points[i].point );
	}
	return m;
}

// Whether a push along this normal, out of a triangle, leaves the soft body at once: through the outline, or at a
// corner of it one of the ways between its two lines
static bool LeavesSoftBody( const b2SoftBody* soft, int triangle, const b2Polygon* polygon, b2Vec2 normal )
{
	const b2Vec2* v = polygon->vertices;
	int far = 0;
	for ( int e = 1; e < 3; ++e )
	{
		far = b2Dot( v[e], normal ) > b2Dot( v[far], normal ) ? e : far;
	}
	int corner = soft->corners[3 * triangle + far];
	return corner < soft->state.ringCount && b2Dot( soft->cones[corner].axis, normal ) >= soft->cones[corner].least;
}

// What two polygons make of each other if the second has to leave the first through this edge: the side of the second
// that is deepest, as far as it lies under the edge. The normal goes out of the first. Returns how deep that is, as a
// separation, or -FLT_MAX if none of it lies there.
static float ClipToEdge( b2LocalManifold* m, const b2Polygon* polygon, int edge, const b2Polygon* other )
{
	b2Vec2 normal = polygon->normals[edge], start = polygon->vertices[edge];
	b2Vec2 tangent = b2LeftPerp( normal );
	float length = b2Dot( tangent, b2Sub( polygon->vertices[( edge + 1 ) % polygon->count], start ) );
	float radius = polygon->radius + other->radius;
	int low = 0;
	for ( int i = 1; i < other->count; ++i )
	{
		low = b2Dot( normal, other->vertices[i] ) < b2Dot( normal, other->vertices[low] ) ? i : low;
	}
	int before = ( low + other->count - 1 ) % other->count, after = ( low + 1 ) % other->count;
	int next = b2Dot( normal, other->vertices[before] ) < b2Dot( normal, other->vertices[after] ) ? before : after;
	b2Vec2 a = b2Sub( other->vertices[low], start ), b = b2Sub( other->vertices[next], start );

	// In the edge's axes: how far along it, and how far out of it
	b2Vec2 p = { b2Dot( a, tangent ), b2Dot( a, normal ) }, q = { b2Dot( b, tangent ), b2Dot( b, normal ) };
	if ( b2MaxFloat( p.x, q.x ) < 0.0f || b2MinFloat( p.x, q.x ) > length )
	{
		return -FLT_MAX;
	}
	float slope = q.x != p.x ? ( q.y - p.y ) / ( q.x - p.x ) : 0.0f;
	b2Vec2 ends[2] = { { b2ClampFloat( p.x, 0.0f, length ), 0.0f }, { b2ClampFloat( q.x, 0.0f, length ), 0.0f } };
	m->normal = normal;
	m->pointCount = other->count > 1 ? 2 : 1;
	for ( int i = 0; i < m->pointCount; ++i )
	{
		float out = p.y + slope * ( ends[i].x - p.x );
		b2Vec2 point = b2MulAdd( b2MulAdd( start, ends[i].x, tangent ), out - other->radius, normal );
		m->points[i] = (b2LocalManifoldPoint){
			.point = point, .separation = out - radius, .id = (uint16_t)( 0x8000 + 64 * edge + i ) };
	}
	return b2MinFloat( m->points[0].separation, m->points[m->pointCount - 1].separation );
}

// Box2D parts two shapes the shortest way. For one triangle out of many that can be through the edge it shares with
// another, which pushes what came in along the soft body or deeper into it, and for a triangle more than half way
// through something thin it is out of the far side. Then the least deep way is taken through one of the triangle's
// exits, or back through a side of the shape that looks at them.
static void FindWayOut( b2LocalManifold* m, const b2Polygon* triangle, int exits, const b2Polygon* other )
{
	// What came in since the last look is not deep yet, and the triangle it came through has its contact
	if ( b2MinFloat( m->points[0].separation, m->points[m->pointCount - 1].separation ) > -B2_SOFT_MAX_TRAVEL )
	{
		m->pointCount = 0;
		return;
	}
	b2Vec2 out = b2Vec2_zero;
	b2LocalManifold best = { 0 };
	float leastDeep = -FLT_MAX;
	for ( int e = 0; e < triangle->count; ++e )
	{
		if ( ( exits >> e & 1 ) != 0 )
		{
			b2LocalManifold way = { 0 };
			float separation = ClipToEdge( &way, triangle, e, other );
			out = b2Add( out, triangle->normals[e] );
			if ( separation > leastDeep )
			{
				leastDeep = separation;
				best = way;
			}
		}
	}
	for ( int e = 0; e < other->count && other->count >= 3; ++e )
	{
		if ( b2Dot( other->normals[e], out ) < -0.3f * b2Length( out ) )
		{
			b2LocalManifold way = { 0 };
			float separation = ClipToEdge( &way, other, e, triangle );
			if ( separation > leastDeep )
			{
				leastDeep = separation;
				way.normal = b2Neg( way.normal );
				way.points[0].id |= 0x4000;
				way.points[1].id |= 0x4000;
				best = way;
			}
		}
	}
	*m = best;
}

// A shape's polygon in the triangles' axes. One without sides of its own has one or two corners and a radius.
static b2Polygon GetShapePolygon( const b2Shape* shape, b2Transform transform )
{
	b2Polygon polygon = { 0 };
	switch ( shape->type )
	{
		case b2_polygonShape:
			return b2TransformPolygon( &shape->polygon, transform );
		case b2_circleShape:
			polygon.vertices[0] = b2TransformPoint( transform, shape->circle.center );
			polygon.radius = shape->circle.radius;
			polygon.count = 1;
			break;
		case b2_capsuleShape:
			polygon.vertices[0] = b2TransformPoint( transform, shape->capsule.center1 );
			polygon.vertices[1] = b2TransformPoint( transform, shape->capsule.center2 );
			polygon.radius = shape->capsule.radius;
			polygon.count = 2;
			break;
		default:
			break;
	}
	return polygon;
}

static void SetMaterial( const b2World* world, b2SoftBodyContact* contact, const b2Shape* shapeA,
						 const b2Shape* shapeB )
{
	const b2SurfaceMaterial *a = &shapeA->material, *b = &shapeB->material;
	contact->friction = world->frictionCallback == NULL
							? b2MixFriction( a->friction, b->friction )
							: world->frictionCallback( a->friction, a->userMaterial, b->friction, b->userMaterial );
	contact->tangentSpeed = a->tangentVelocity + b->tangentVelocity;
	contact->shapeId = shapeB->id;
}

static void CollideWithShape( const b2SoftBodyStepContext* c, b2SoftBody* soft, const b2Shape* shape )
{
	b2World* world = c->world;
	const b2Body* body = world->bodies.data + shape->bodyId;
	const b2SolverSet* set = world->solverSets.data + body->setIndex;
	const b2BodySim* sim = set->bodySims.data + body->localIndex;
	b2SoftBodyContact base = { .softA = soft };
	b2Vec2 center = b2SubPos( sim->center, soft->state.origin );
	b2Rot q = sim->transform.q;
	if ( body->setIndex == b2_awakeSet )
	{
		b2BodyState* state = set->bodyStates.data + body->localIndex;
		base.state = state;
		base.invMass = sim->invMass;
		base.invInertia = sim->invInertia;
		base.travel = c->back + c->h;
		center = b2MulAdd( b2Add( center, state->deltaPosition ), -c->back, state->linearVelocity );
		q = b2IntegrateRotation( b2MulRot( state->deltaRotation, q ), -c->back * state->angularVelocity );
	}
	b2Transform transform = { b2Sub( center, b2RotateVector( q, sim->localCenter ) ), q };
	b2AABB box = b2ComputeShapeAABB( shape, (b2WorldTransform){ b2ToPos( transform.p ), q } );
	box = Grow( box, B2_SPECULATIVE_DISTANCE );
	if ( b2AABB_Overlaps( box, soft->box ) == false )
	{
		return;
	}
	// A segment has no inside to come out of, and its contact is always with its own side
	b2Polygon polygon = GetShapePolygon( shape, transform );

	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		const b2SoftBodyTriangle* triangle = soft->triangles + t;
		if ( triangle->solid == false || b2AABB_Overlaps( box, triangle->box ) == false )
		{
			continue;
		}
		const b2Shape* own = TriangleShape( world, soft, t );
		if ( own == NULL || b2ShouldFiltersCollide( own->filter, shape->filter ) == false )
		{
			continue;
		}
		const int* k = soft->corners + 3 * t;
		b2Polygon trianglePolygon = MakeTriangle( soft->points[k[0]], soft->points[k[1]], soft->points[k[2]] );
		b2LocalManifold m = CollideTriangle( &trianglePolygon, shape, transform );
		if ( polygon.count > 0 && m.pointCount > 0 && LeavesSoftBody( soft, t, &trianglePolygon, m.normal ) == false )
		{
			FindWayOut( &m, &trianglePolygon, soft->exits[t], &polygon );
		}
		if ( m.pointCount == 0 )
		{
			continue;
		}
		SetMaterial( world, &base, own, shape );
		base.triangle = t;
		base.cornersA = k;
		base.normal = m.normal;
		for ( int i = 0; i < m.pointCount; ++i )
		{
			base.separation = m.points[i].separation;
			base.pointId = m.points[i].id;
			AddContact( &base, m.points[i].point, m.points[i].point, center, c->h );
		}
	}
}

// A triangle that has this corner of the outline, or the line from it to the next
static int FindOutlineTriangle( const b2SoftBody* soft, int corner, bool line )
{
	int next = corner + 1 < soft->state.ringCount ? corner + 1 : 0;
	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		const int* k = soft->corners + 3 * t;
		for ( int e = 0; e < 3; ++e )
		{
			if ( k[e] == corner && ( line == false || k[( e + 1 ) % 3] == next ) )
			{
				return t;
			}
		}
	}
	return 0;
}

// Each corner of the one's outline meets the nearest point of the other's, and leaves through it if it is inside
// (Mueller, Heidelberger, Hennix and Ratcliff 2007, section 3.4). Triangle against triangle does not work where soft
// bodies are deep in each other: a tip in a thin arm is pushed out of both sides of it in turn. Turned takes the
// corners of the second soft body.
static void AddCornerContacts( const b2SoftBodyStepContext* c, b2SoftBody* softA, b2SoftBody* softB, bool turned )
{
	const b2SoftBody *in = turned ? softB : softA, *of = turned ? softA : softB;
	b2Vec2 offset = b2SubPos( in->state.origin, of->state.origin );
	b2Vec2 offsetA = b2SubPos( of->state.origin, softA->state.origin );
	b2AABB box = Grow( of->box, B2_SPECULATIVE_DISTANCE );
	int count = of->state.ringCount;
	for ( int i = 0; i < in->state.ringCount; ++i )
	{
		b2Vec2 point = b2Add( in->points[i], offset );
		if ( b2AABB_Overlaps( box, (b2AABB){ point, point } ) == false )
		{
			continue;
		}
		bool inside = false;
		float nearest = FLT_MAX;
		int line = 0;
		b2Vec2 exit = b2Vec2_zero;
		for ( int k = count - 1, next = 0; next < count; k = next++ )
		{
			b2Vec2 a = b2Sub( of->points[k], point ), b = b2Sub( of->points[next], point ), d = b2Sub( b, a );
			if ( ( a.y > 0.0f ) != ( b.y > 0.0f ) && a.x - a.y * d.x / d.y > 0.0f )
			{
				inside = inside == false;
			}
			b2Vec2 q =
				b2MulAdd( a, b2ClampFloat( -b2Dot( a, d ) / b2MaxFloat( b2Dot( d, d ), FLT_MIN ), 0.0f, 1.0f ), d );
			if ( b2LengthSquared( q ) < nearest )
			{
				nearest = b2LengthSquared( q );
				line = k;
				exit = q;
			}
		}
		float distance = sqrtf( nearest );
		if ( inside == false && distance > B2_SPECULATIVE_DISTANCE )
		{
			continue;
		}
		int ownTriangle = FindOutlineTriangle( in, i, false ), otherTriangle = FindOutlineTriangle( of, line, true );
		const b2Shape* own = TriangleShape( c->world, in, ownTriangle );
		const b2Shape* otherShape = TriangleShape( c->world, of, otherTriangle );
		if ( own == NULL || otherShape == NULL || b2ShouldFiltersCollide( own->filter, otherShape->filter ) == false )
		{
			continue;
		}

		// The way out of the other soft body
		b2Vec2 way = b2MulSV( inside ? 1.0f / distance : -1.0f / distance, exit );
		if ( distance < 0.1f * B2_LINEAR_SLOP )
		{
			way = b2Normalize( b2RightPerp( b2Sub( of->points[line + 1 < count ? line + 1 : 0], of->points[line] ) ) );
		}
		b2SoftBodyContact base = { .softA = softA, .softB = softB };
		SetMaterial( c->world, &base, turned ? otherShape : own, turned ? own : otherShape );
		base.triangle = turned ? otherTriangle : ownTriangle;
		base.cornersA = softA->corners + 3 * base.triangle;
		base.cornersB = softB->corners + 3 * ( turned ? ownTriangle : otherTriangle );
		base.separation = inside ? -distance : distance;
		base.normal = turned ? way : b2Neg( way );
		base.pointId = ( turned ? 0xC000 : 0x8000 ) + i;
		b2Vec2 from = b2Add( point, offsetA ), to = b2Add( b2Add( point, exit ), offsetA );
		AddContact( &base, turned ? to : from, turned ? from : to, b2Vec2_zero, c->h );
	}
}

static void CollideWithSoftBody( const b2SoftBodyStepContext* c, b2SoftBody* soft, b2SoftBody* other )
{
	b2World* world = c->world;
	b2AABB box = Grow( soft->box, B2_SPECULATIVE_DISTANCE );
	b2Vec2 offset = b2SubPos( soft->state.origin, other->state.origin );
	box = (b2AABB){ b2Add( box.lowerBound, offset ), b2Add( box.upperBound, offset ) };
	if ( b2AABB_Overlaps( box, other->box ) && b2ShouldBodiesCollide( world, world->bodies.data + soft->state.bodyId,
																	  world->bodies.data + other->state.bodyId ) )
	{
		AddCornerContacts( c, soft, other, false );
		AddCornerContacts( c, soft, other, true );
	}
}

// Each soft body finds its own contacts with shapes and with the soft bodies after it, so they come out the same on any
// number of workers
static void FindContactsTask( int startIndex, int endIndex, int workerIndex, void* context )
{
	B2_UNUSED( workerIndex );
	const b2SoftBodyStepContext* c = context;
	b2World* world = c->world;
	for ( int index = startIndex; index < endIndex; ++index )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, index );
		b2Array_Clear( soft->contacts );
		soft->nextForce = 0;
		for ( int i = 0; i < soft->nearShapes.count; ++i )
		{
			CollideWithShape( c, soft, world->shapes.data + soft->nearShapes.data[i] );
		}
		for ( int i = index + 1; i < world->softBodies->awake.count; ++i )
		{
			CollideWithSoftBody( c, soft, GetAwakeSoftBody( world, i ) );
		}
	}
}

static inline b2Vec2 GetPoint( const b2Vec2* values, const int* k, const float weights[3] )
{
	return b2MulAdd( b2MulAdd( b2MulSV( weights[0], values[k[0]] ), weights[1], values[k[1]] ), weights[2],
					 values[k[2]] );
}

static inline b2Vec2 GetPointVelocity( const b2SoftBody* soft, const int* k, const float weights[3] )
{
	return GetPoint( soft->velocities, k, weights );
}

static inline void PushPoint( b2Vec2* values, const b2SoftBody* soft, const int* k, const float weights[3],
							  b2Vec2 impulse )
{
	for ( int e = 0; e < 3; ++e )
	{
		values[k[e]] = b2MulAdd( values[k[e]], weights[e] * soft->invMass[k[e]], impulse );
	}
}

// Box2D has moved the body for the whole sub-step, at the velocity it had. What a look changes that by also moves it, for
// the time that is left from the look on. Without that a pull came a look late, which threw what swung on a soft body
// outward: it gained speed, as with an explicit Euler step.
static inline void PushBody( b2BodyState* state, float invMass, float invInertia, b2Vec2 anchor, b2Vec2 impulse, float travel )
{
	b2Vec2 v = b2MulSV( invMass, impulse );
	float w = invInertia * b2Cross( anchor, impulse );
	state->linearVelocity = b2Add( state->linearVelocity, v );
	state->angularVelocity += w;
	state->deltaPosition = b2MulAdd( state->deltaPosition, travel, v );
	state->deltaRotation = b2IntegrateRotation( state->deltaRotation, travel * w );
}

static inline b2Vec2 GetRelativeVelocity( const b2SoftBodyContact* c )
{
	b2Vec2 v = b2Vec2_zero;
	if ( c->softB != NULL )
	{
		v = GetPointVelocity( c->softB, c->cornersB, c->weightsB );
	}
	else if ( c->state != NULL )
	{
		v = b2Add( c->state->linearVelocity, b2CrossSV( c->state->angularVelocity, c->anchor ) );
	}
	return b2Sub( v, GetPointVelocity( c->softA, c->cornersA, c->weightsA ) );
}

static inline void ApplyImpulse( b2SoftBodyContact* c, b2Vec2 impulse )
{
	PushPoint( c->softA->velocities, c->softA, c->cornersA, c->weightsA, b2Neg( impulse ) );
	if ( c->softB != NULL )
	{
		PushPoint( c->softB->velocities, c->softB, c->cornersB, c->weightsB, impulse );
	}
	else if ( c->invMass > 0.0f || c->invInertia > 0.0f )
	{
		PushBody( c->state, c->invMass, c->invInertia, c->anchor, impulse, c->travel );
	}
}

static void SolveContact( b2SoftBodyContact* c, float invH )
{
	float vn = b2Dot( GetRelativeVelocity( c ), c->normal ) + b2MaxFloat( c->separation, 0.0f ) * invH;
	float impulse = b2MaxFloat( c->normalImpulse - c->normalMass * vn, 0.0f );
	if ( impulse == 0.0f && c->normalImpulse == 0.0f )
	{
		return;
	}
	ApplyImpulse( c, b2MulSV( impulse - c->normalImpulse, c->normal ) );
	c->normalImpulse = impulse;

	b2Vec2 tangent = b2RightPerp( c->normal );
	float vt = b2Dot( GetRelativeVelocity( c ), tangent ) - c->tangentSpeed, most = c->friction * c->normalImpulse;
	impulse = b2ClampFloat( c->tangentImpulse - c->tangentMass * vt, -most, most );
	ApplyImpulse( c, b2MulSV( impulse - c->tangentImpulse, tangent ) );
	c->tangentImpulse = impulse;
}

// Moves what overlaps apart without giving it speed
static void SolveOverlap( b2SoftBodyContact* c, float h )
{
	float depth = -c->separation - B2_LINEAR_SLOP;
	if ( depth <= 0.0f )
	{
		return;
	}
	float move = b2MinFloat( B2_SOFT_OVERLAP_SHARE * depth, B2_SOFT_OVERLAP_SPEED * h );
	b2Vec2 impulse = b2MulSV( c->normalMass * move, c->normal );
	PushPoint( c->softA->points, c->softA, c->cornersA, c->weightsA, b2Neg( impulse ) );
	if ( c->softB != NULL )
	{
		PushPoint( c->softB->points, c->softB, c->cornersB, c->weightsB, impulse );
	}
	else if ( c->invMass > 0.0f || c->invInertia > 0.0f )
	{
		c->state->deltaPosition = b2MulAdd( c->state->deltaPosition, c->invMass, impulse );
		c->state->deltaRotation =
			b2IntegrateRotation( c->state->deltaRotation, c->invInertia * b2Cross( c->anchor, impulse ) );
	}
}

// The triangle that a point fixed in the soft body's frame is in when nothing bends it, and how much of each of its corners
// the point is made of. Returns false for a point outside the soft body.
static bool FindSpot( const b2SoftBody* soft, b2Vec2 point, const int** corners, float weights[3] )
{
	// A spot on the outline counts
	float most = -0.01f;
	bool found = false;
	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		const int* k = soft->corners + 3 * t;
		b2Vec2 a = soft->rest[k[0]], b = soft->rest[k[1]], c = soft->rest[k[2]];
		float area = Area( a, b, c );
		float u = Area( point, b, c ) / area, v = Area( a, point, c ) / area, w = Area( a, b, point ) / area;
		float least = b2MinFloat( u, b2MinFloat( v, w ) );
		if ( least > most )
		{
			most = least;
			*corners = k;
			weights[0] = u, weights[1] = v, weights[2] = w;
			found = true;
		}
	}
	return found;
}

static b2SoftBody* FindSpotOfBody( b2World* world, int bodyIndex, b2Vec2 localPoint, const int** corners, float weights[3] )
{
	b2Body* body = world->bodies.data + bodyIndex;
	if ( ( body->flags & b2_isSoftBody ) == 0 )
	{
		return NULL;
	}
	b2SoftBody* soft = world->softBodies->bodies.data + FindSoftBody( world, bodyIndex );
	b2Vec2 point = b2Sub( localPoint, b2GetBodySim( world, body )->localCenter );
	return FindSpot( soft, point, corners, weights ) ? soft : NULL;
}

bool b2HoldsSoftSpot( b2World* world, const b2JointSim* joint )
{
	bool softA = ( world->bodies.data[joint->bodyIdA].flags & b2_isSoftBody ) != 0;
	bool softB = ( world->bodies.data[joint->bodyIdB].flags & b2_isSoftBody ) != 0;
	const int* corners;
	float weights[3];
	return ( softA || softB ) &&
		   ( softA == false || FindSpotOfBody( world, joint->bodyIdA, joint->localFrameA.p, &corners, weights ) != NULL ) &&
		   ( softB == false || FindSpotOfBody( world, joint->bodyIdB, joint->localFrameB.p, &corners, weights ) != NULL );
}

b2Pos b2GetSoftSpot( b2World* world, int bodyIndex, b2Vec2 localPoint )
{
	const int* k;
	float weights[3];
	const b2SoftBody* soft = FindSpotOfBody( world, bodyIndex, localPoint, &k, weights );
	if ( soft == NULL )
	{
		return b2TransformWorldPoint( b2GetBodyTransform( world, bodyIndex ), localPoint );
	}
	return b2OffsetPos( soft->state.origin, GetPoint( soft->points, k, weights ) );
}

static void FindHinges( b2World* world )
{
	b2SoftBodyWorld* softBodies = world->softBodies;
	b2Array_Clear( softBodies->hinges );
	for ( int i = 0; i < softBodies->awake.count; ++i )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, i );
		int key = world->bodies.data[soft->state.bodyId].headJointKey;
		while ( key != B2_NULL_INDEX )
		{
			b2Joint* joint = world->joints.data + ( key >> 1 );
			int side = key & 1;
			key = joint->edges[side].nextKey;
			if ( joint->type != b2_revoluteJoint || joint->setIndex != b2_awakeSet )
			{
				continue;
			}
			b2JointSim* sim = b2GetJointSim( world, joint );
			int otherId = joint->edges[1 - side].bodyId;
			b2Body* other = world->bodies.data + otherId;
			bool otherSoft = ( other->flags & b2_isSoftBody ) != 0;
			// One between two soft bodies goes with its body A
			if ( sim->revoluteJoint.holdsSpot == false || ( otherSoft && side == 1 ) )
			{
				continue;
			}
			b2SoftBodyHinge hinge = { .joint = sim, .sign = side == 0 ? 1.0f : -1.0f };
			b2Vec2 own = side == 0 ? sim->localFrameA.p : sim->localFrameB.p;
			hinge.localAnchor = side == 0 ? sim->localFrameB.p : sim->localFrameA.p;
			hinge.softA = FindSpotOfBody( world, soft->state.bodyId, own, &hinge.cornersA, hinge.weightsA );
			hinge.softB = FindSpotOfBody( world, otherId, hinge.localAnchor, &hinge.cornersB, hinge.weightsB );
			hinge.sim = b2GetBodySim( world, other );
			if ( otherSoft == false && other->setIndex == b2_awakeSet )
			{
				hinge.state = b2GetBodyState( world, other );
				hinge.invMass = hinge.sim->invMass;
				hinge.invInertia = hinge.sim->invInertia;
			}
			b2Array_Push( softBodies->hinges, hinge );
		}
	}
}

static inline void ApplyHingeImpulse( b2SoftBodyHinge* hinge, b2Vec2 impulse )
{
	PushPoint( hinge->softA->velocities, hinge->softA, hinge->cornersA, hinge->weightsA, b2Neg( impulse ) );
	if ( hinge->softB != NULL )
	{
		PushPoint( hinge->softB->velocities, hinge->softB, hinge->cornersB, hinge->weightsB, impulse );
	}
	else if ( hinge->invMass > 0.0f || hinge->invInertia > 0.0f )
	{
		PushBody( hinge->state, hinge->invMass, hinge->invInertia, hinge->anchor, impulse, hinge->travel );
	}
}

// Where the two points are as the look starts, and the impulse that held them in the last one
static void PrepareHinge( b2SoftBodyHinge* hinge, const b2SoftBodyStepContext* c )
{
	const b2SoftBody* softA = hinge->softA;
	b2Vec2 pointB;
	float k = GetPointInvMass( softA, hinge->cornersA, hinge->weightsA );
	hinge->anchor = b2Vec2_zero;
	hinge->travel = c->back + c->h;
	if ( hinge->softB != NULL )
	{
		const b2SoftBody* softB = hinge->softB;
		k += GetPointInvMass( softB, hinge->cornersB, hinge->weightsB );
		pointB = b2Add( b2SubPos( softB->state.origin, softA->state.origin ),
						GetPoint( softB->points, hinge->cornersB, hinge->weightsB ) );
	}
	else
	{
		const b2BodySim* sim = hinge->sim;
		b2Vec2 center = b2SubPos( sim->center, softA->state.origin );
		b2Rot q = sim->transform.q;
		if ( hinge->state != NULL )
		{
			center = b2MulAdd( b2Add( center, hinge->state->deltaPosition ), -hinge->travel, hinge->state->linearVelocity );
			q = b2IntegrateRotation( b2MulRot( hinge->state->deltaRotation, q ), -hinge->travel * hinge->state->angularVelocity );
		}
		hinge->anchor = b2RotateVector( q, b2Sub( hinge->localAnchor, sim->localCenter ) );
		pointB = b2Add( center, hinge->anchor );
	}
	b2Vec2 r = hinge->anchor;
	float m = k + hinge->invMass, i = hinge->invInertia;
	hinge->mass.cx = (b2Vec2){ m + i * r.y * r.y, -i * r.x * r.y };
	hinge->mass.cy = (b2Vec2){ -i * r.x * r.y, m + i * r.x * r.x };
	b2Vec2 gap = b2Sub( pointB, GetPoint( softA->points, hinge->cornersA, hinge->weightsA ) );
	hinge->bias = b2MulSV( B2_SOFT_OVERLAP_SHARE / c->h, gap );
	hinge->impulse = b2MulSV( hinge->sign * c->h / c->subStep, hinge->joint->revoluteJoint.linearImpulse );
	ApplyHingeImpulse( hinge, hinge->impulse );
}

static void SolveHinge( b2SoftBodyHinge* hinge )
{
	b2Vec2 v;
	if ( hinge->softB != NULL )
	{
		v = GetPointVelocity( hinge->softB, hinge->cornersB, hinge->weightsB );
	}
	else
	{
		v = hinge->state == NULL ? b2Vec2_zero
								 : b2Add( hinge->state->linearVelocity, b2CrossSV( hinge->state->angularVelocity, hinge->anchor ) );
	}
	v = b2Sub( v, GetPointVelocity( hinge->softA, hinge->cornersA, hinge->weightsA ) );
	b2Vec2 impulse = b2Neg( b2SolveMat22( hinge->mass, b2Add( v, hinge->bias ) ) );
	hinge->impulse = b2Add( hinge->impulse, impulse );
	ApplyHingeImpulse( hinge, impulse );
}

static void SolveContacts( const b2SoftBodyStepContext* context )
{
	b2World* world = context->world;
	float h = context->h;
	b2SoftBodyHinge* hinges = world->softBodies->hinges.data;
	int hingeCount = world->softBodies->hinges.count;
	for ( int i = 0; i < hingeCount; ++i )
	{
		PrepareHinge( hinges + i, context );
	}
	int count = world->softBodies->awake.count;
	for ( int i = 0; i < count; ++i )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, i );
		for ( int j = 0; j < soft->contacts.count; ++j )
		{
			b2SoftBodyContact* c = soft->contacts.data + j;
			if ( c->normalImpulse > 0.0f )
			{
				b2Vec2 tangent = b2RightPerp( c->normal );
				ApplyImpulse( c, b2MulAdd( b2MulSV( c->normalImpulse, c->normal ), c->tangentImpulse, tangent ) );
			}
		}
	}
	for ( int pass = 0; pass < B2_SOFT_ITERATIONS; ++pass )
	{
		for ( int i = 0; i < hingeCount; ++i )
		{
			SolveHinge( hinges + i );
		}
		// Each way in turn, so that no end of a pile comes first every time
		for ( int i = 0; i < count; ++i )
		{
			b2SoftBody* soft = GetAwakeSoftBody( world, ( pass & 1 ) != 0 ? count - 1 - i : i );
			for ( int j = 0; j < soft->contacts.count; ++j )
			{
				SolveContact( soft->contacts.data + ( ( pass & 1 ) != 0 ? soft->contacts.count - 1 - j : j ),
							  1.0f / h );
			}
		}
	}
	for ( int i = 0; i < hingeCount; ++i )
	{
		// Kept as an impulse of a sub-step, for the joint's force and for the next look
		hinges[i].joint->revoluteJoint.linearImpulse = b2MulSV( hinges[i].sign * context->subStep / h, hinges[i].impulse );
	}
	for ( int i = 0; i < count; ++i )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, i );
		for ( int k = 0; k < soft->state.pointCount; ++k )
		{
			soft->points[k] = b2MulAdd( soft->points[k], h, soft->velocities[k] );
		}
	}
	for ( int i = 0; i < count; ++i )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, i );
		b2Array_Clear( soft->forces );
		for ( int j = 0; j < soft->contacts.count; ++j )
		{
			b2SoftBodyContact* c = soft->contacts.data + j;
			SolveOverlap( c, h );
			if ( c->normalImpulse > 0.0f )
			{
				b2SoftBodyForce force = { c->triangle, c->shapeId, c->pointId, c->normalImpulse / h,
										  c->tangentImpulse / h };
				b2Array_Push( soft->forces, force );
			}
		}
	}
}

// The body's shapes as the soft body is now. Box2D takes up their bounds when it finishes the step's bodies.
static void UpdateShapes( b2World* world, b2SoftBody* soft, const b2BodySim* sim )
{
	b2Rot q = soft->state.rotation;
	b2Vec2 position = b2Sub( soft->state.center, b2RotateVector( q, sim->localCenter ) );
	for ( int t = 0; t < soft->state.triangleCount; ++t )
	{
		const int* k = soft->corners + 3 * t;
		b2Shape* shape = TriangleShape( world, soft, t );
		b2Vec2 v[3];
		for ( int e = 0; e < 3; ++e )
		{
			v[e] = b2InvRotateVector( q, b2Sub( soft->points[k[e]], position ) );
		}
		// One pressed flat keeps the shape it had
		if ( shape != NULL && Area( v[0], v[1], v[2] ) > B2_SOFT_FLAT_SHARE * RestArea( soft, k ) )
		{
			shape->polygon = MakeTriangle( v[0], v[1], v[2] );
			shape->localCentroid = shape->polygon.centroid;
		}
	}
}

static void FindTouches( b2World* world, b2SoftBody* soft )
{
	b2Array_Clear( soft->touches );
	for ( int i = 0; i < soft->contacts.count; ++i )
	{
		const b2SoftBodyContact* c = soft->contacts.data + i;
		if ( c->normalImpulse == 0.0f && c->separation > B2_LINEAR_SLOP )
		{
			continue;
		}
		bool known = false;
		for ( int j = 0; j < soft->touches.count && known == false; ++j )
		{
			known = soft->touches.data[j].shapeId == c->shapeId;
		}
		if ( known == false )
		{
			b2SoftBodyTouch touch = { c->shapeId, world->shapes.data[c->shapeId].generation };
			b2Array_Push( soft->touches, touch );
		}
	}
}

static void EndSubStepTask( int startIndex, int endIndex, int workerIndex, void* context )
{
	B2_UNUSED( workerIndex );
	const b2SoftBodyStepContext* c = context;
	b2World* world = c->world;
	const b2SolverSet* awakeSet = world->solverSets.data + b2_awakeSet;
	for ( int index = startIndex; index < endIndex; ++index )
	{
		b2SoftBody* soft = GetAwakeSoftBody( world, index );
		b2SoftBodyState* s = &soft->state;
		b2Body* body = world->bodies.data + s->bodyId;
		b2BodyState* state = awakeSet->bodyStates.data + body->localIndex;
		const b2BodySim* sim = awakeSet->bodySims.data + body->localIndex;
		FitShape( soft, soft->points );
		GetRigidMotion( soft, s->center, &s->linearVelocity, &s->angularVelocity );
		state->linearVelocity = s->linearVelocity;
		state->angularVelocity = s->angularVelocity;
		state->deltaPosition = b2Sub( s->center, b2SubPos( sim->center, s->origin ) );
		state->deltaRotation = b2InvMulRot( sim->transform.q, s->rotation );
		if ( c->last )
		{
			UpdateShapes( world, soft, sim );
			FindTouches( world, soft );
			// Its body can be still while the soft body wobbles. Box2D adds the step's time after this.
			MeasureSoftBody( soft );
			body->sleepTime = soft->speed > body->sleepThreshold ? 0.0f : body->sleepTime;
		}
	}
}

void b2SoftBodySubStep( b2SubStepContext* context, b2World* world, int subStepIndex, int subStepCount, float h )
{
	b2SoftBodyWorld* softBodies = world->softBodies;
	if ( softBodies == NULL || softBodies->bodies.count == 0 )
	{
		return;
	}
	if ( subStepIndex == 0 )
	{
		b2Array_Clear( softBodies->awake );
		for ( int i = 0; i < softBodies->bodies.count; ++i )
		{
			if ( world->bodies.data[softBodies->bodies.data[i].state.bodyId].setIndex == b2_awakeSet )
			{
				b2Array_Push( softBodies->awake, i );
			}
		}
	}
	int count = softBodies->awake.count;
	if ( count == 0 )
	{
		return;
	}

	if ( subStepIndex == 0 )
	{
		FindHinges( world );
	}

	b2SoftBodyStepContext step = { .world = world, .h = h, .subStep = h, .last = subStepIndex == subStepCount - 1 };
	b2SubStep_ParallelFor( context, BeginSubStepTask, count, 1, &step );
	float speed = 0.0f;
	for ( int i = 0; i < count; ++i )
	{
		speed = b2MaxFloat( speed, GetAwakeSoftBody( world, i )->speed );
	}

	int looks = (int)ceilf( b2MinFloat( speed * h / B2_SOFT_MAX_TRAVEL, B2_SOFT_MAX_LOOKS ) );
	looks = b2MaxInt( looks, (int)ceilf( b2MinFloat( h * B2_SOFT_LOOK_RATE - 0.01f, B2_SOFT_MAX_LOOKS ) ) );
	step.h = h / (float)looks;
	for ( int look = 0; look < looks; ++look )
	{
		step.back = h - (float)( look + 1 ) * step.h;
		b2SubStep_ParallelFor( context, PullTask, count, 1, &step );
		b2SubStep_ParallelFor( context, FindContactsTask, count, 1, &step );
		SolveContacts( &step );
	}
	b2SubStep_ParallelFor( context, EndSubStepTask, count, 1, &step );
}

static int FindGroup( b2SoftBodyGroup* groups, int island )
{
	while ( groups[island].parent != island )
	{
		groups[island].parent = groups[groups[island].parent].parent;
		island = groups[island].parent;
	}
	return island;
}

void b2FinishSoftBodies( b2World* world, float timeStep )
{
	b2SoftBodyWorld* softBodies = world->softBodies;
	if ( softBodies == NULL || softBodies->bodies.count == 0 )
	{
		return;
	}

	b2Array_Resize( softBodies->groups, world->islands.count );
	b2SoftBodyGroup* groups = softBodies->groups.data;
	for ( int i = 0; i < world->islands.count; ++i )
	{
		groups[i] = (b2SoftBodyGroup){ .parent = i, .sleepTime = FLT_MAX };
	}

	// The islands that soft bodies join, which Box2D does not see
	bool joined = false;
	for ( int i = 0; i < softBodies->bodies.count; ++i )
	{
		b2SoftBody* soft = softBodies->bodies.data + i;
		b2Body* body = world->bodies.data + soft->state.bodyId;
		if ( body->setIndex == b2_disabledSet )
		{
			continue;
		}
		const b2BodySim* sim = b2GetBodySim( world, body );
		soft->state.bodyPosition = sim->transform.p;
		soft->state.bodyRotation = sim->transform.q;
		for ( int j = 0; j < soft->touches.count && body->setIndex == b2_awakeSet; ++j )
		{
			const b2Body* other = GetTouchedBody( world, soft->touches.data + j );
			if ( other != NULL && other->type == b2_kinematicBody )
			{
				// One that moves keeps the soft body awake. It does not join what else touches it, as in Box2D's
				// islands.
				body->sleepTime = b2MinFloat( body->sleepTime, other->sleepTime );
			}
			else if ( other != NULL && other->setIndex == b2_awakeSet )
			{
				int group = FindGroup( groups, body->islandId );
				groups[FindGroup( groups, other->islandId )].parent = group;
				groups[group].joined = true;
				joined = true;
			}
		}
	}
	if ( joined == false )
	{
		return;
	}

	// Box2D puts an island to sleep once each of its bodies has been slow for B2_TIME_TO_SLEEP. All of a group get the
	// shortest time among them, so its islands fall asleep in the same step. One that Box2D has yet to split cannot,
	// and it splits one a step once they have waited long enough, so the rest of the group waits just short of it.
	const b2SolverSet* awakeSet = world->solverSets.data + b2_awakeSet;
	for ( int i = 0; i < awakeSet->islandSims.count; ++i )
	{
		const b2Island* island = world->islands.data + awakeSet->islandSims.data[i].islandId;
		b2SoftBodyGroup* group = groups + FindGroup( groups, island->islandId );
		group->joined = group->joined || groups[island->islandId].joined;
		group->splits = group->splits || ( island->constraintRemoveCount > 0 && island->bodies.count > 1 );
		for ( int k = 0; k < island->bodies.count; ++k )
		{
			group->sleepTime = b2MinFloat( group->sleepTime, world->bodies.data[island->bodies.data[k]].sleepTime );
		}
	}
	for ( int i = 0; i < awakeSet->islandSims.count; ++i )
	{
		const b2Island* island = world->islands.data + awakeSet->islandSims.data[i].islandId;
		const b2SoftBodyGroup* group = groups + FindGroup( groups, island->islandId );
		bool waits = group->splits && ( island->constraintRemoveCount == 0 || island->bodies.count == 1 );
		float sleepTime = waits ? b2MinFloat( group->sleepTime, B2_TIME_TO_SLEEP - 1.5f * timeStep ) : group->sleepTime;
		for ( int k = 0; k < island->bodies.count && group->joined; ++k )
		{
			world->bodies.data[island->bodies.data[k]].sleepTime = sleepTime;
		}
	}
}

// Each line of the outline that faces the explosion takes its share of the impulse, so a soft body is dented as well as
// thrown
void b2ExplodeSoftBodies( b2World* world, const b2Explosion* explosion )
{
	int count = world->softBodies != NULL ? world->softBodies->bodies.count : 0;
	for ( int i = 0; i < count; ++i )
	{
		b2SoftBody* soft = world->softBodies->bodies.data + i;
		b2SoftBodyState* s = &soft->state;
		b2Body* body = world->bodies.data + s->bodyId;
		const b2Shape* shape = TriangleShape( world, soft, 0 );
		if ( body->setIndex == b2_disabledSet || shape == NULL ||
			 ( shape->filter.categoryBits & explosion->maskBits ) == 0 )
		{
			continue;
		}
		FollowBody( world, soft );
		b2Vec2 at = b2SubPos( explosion->position, s->origin );
		float reach = explosion->radius + explosion->falloff;
		if ( b2AABB_Overlaps( Grow( soft->box, reach ), (b2AABB){ at, at } ) == false )
		{
			continue;
		}

		b2Vec2 momentum = b2Vec2_zero;
		float spin = 0.0f, inertia = 0.0f;
		for ( int a = 0; a < s->ringCount; ++a )
		{
			int b = ( a + 1 ) % s->ringCount;
			b2Vec2 middle = b2Lerp( soft->points[a], soft->points[b], 0.5f ),
				   edge = b2Sub( soft->points[b], soft->points[a] );
			float distance;
			b2Vec2 away = b2GetLengthAndNormalize( b2Sub( middle, at ), &distance );
			float facing = -b2Dot( b2RightPerp( edge ), away );
			if ( distance > reach || facing <= 0.0f )
			{
				continue;
			}
			float scale = distance > explosion->radius ? ( reach - distance ) / explosion->falloff : 1.0f;
			b2Vec2 impulse = b2MulSV( 0.5f * scale * explosion->impulsePerLength * facing, away );
			for ( int e = 0; e < 2; ++e )
			{
				int k = e == 0 ? a : b;
				soft->velocities[k] = b2MulAdd( soft->velocities[k], soft->invMass[k], impulse );
				momentum = b2Add( momentum, impulse );
				spin += b2Cross( b2Sub( soft->points[k], s->center ), impulse );
			}
		}
		if ( momentum.x == 0.0f && momentum.y == 0.0f )
		{
			continue;
		}
		for ( int k = 0; k < s->pointCount; ++k )
		{
			inertia += b2LengthSquared( b2Sub( soft->points[k], s->center ) ) / soft->invMass[k];
		}

		// The body gets the same, as part of what it was left with
		b2WakeBody( world, body );
		b2BodyState* state = b2GetBodyState( world, body );
		b2Vec2 dv = b2MulSV( 1.0f / s->mass, momentum );
		float dw = spin / inertia;
		state->linearVelocity = b2Add( state->linearVelocity, dv );
		state->angularVelocity += dw;
		s->linearVelocity = b2Add( s->linearVelocity, dv );
		s->angularVelocity += dw;
	}
}

// A snapshot keeps each soft body's state, its block, what it touched and what held it there. The rest is made anew in
// each step.
#define B2_SOFT_SNAP_MAGIC 0x54464F53u // 'SOFT'
#define B2_SOFT_SNAP_VERSION 1u

bool b2HasSoftBodies( const b2World* world )
{
	return world->softBodies != NULL && world->softBodies->bodies.count > 0;
}

void b2SerializeSoftBodies( const b2World* world, b2RecBuffer* buf )
{
	const b2SoftBodyWorld* softBodies = world->softBodies;
	uint32_t header[4] = { B2_SOFT_SNAP_MAGIC, B2_SOFT_SNAP_VERSION, (uint32_t)sizeof( b2SoftBodyState ),
						   (uint32_t)softBodies->bodies.count };
	b2RecBufAppend( buf, header, (int)sizeof( header ) );
	for ( int i = 0; i < softBodies->bodies.count; ++i )
	{
		const b2SoftBody* soft = softBodies->bodies.data + i;
		b2RecBufAppend( buf, &soft->state, (int)sizeof( b2SoftBodyState ) );
		b2RecBufAppend( buf, soft->memory, (int)soft->byteCount );
		int counts[2] = { soft->touches.count, soft->forces.count };
		b2RecBufAppend( buf, counts, (int)sizeof( counts ) );
		if ( counts[0] > 0 )
		{
			b2RecBufAppend( buf, soft->touches.data, counts[0] * (int)sizeof( b2SoftBodyTouch ) );
		}
		if ( counts[1] > 0 )
		{
			b2RecBufAppend( buf, soft->forces.data, counts[1] * (int)sizeof( b2SoftBodyForce ) );
		}
	}
}

static bool ReadBytes( const uint8_t* data, int size, int* cursor, void* out, size_t byteCount )
{
	if ( byteCount > (size_t)( size - *cursor ) )
	{
		return false;
	}
	memcpy( out, data + *cursor, byteCount );
	*cursor += (int)byteCount;
	return true;
}

static bool AreIndicesValid( const int* indices, int count, int limit )
{
	for ( int i = 0; i < count; ++i )
	{
		if ( indices[i] < 0 || indices[i] >= limit )
		{
			return false;
		}
	}
	return true;
}

static bool ReadSoftBody( b2World* world, const uint8_t* data, int size, int* cursor )
{
	b2SoftBody soft;
	memset( &soft, 0, sizeof( soft ) );
	if ( ReadBytes( data, size, cursor, &soft.state, sizeof( b2SoftBodyState ) ) == false )
	{
		return false;
	}
	const b2SoftBodyState* s = &soft.state;
	// Every point and triangle takes more bytes than one, so a count past the image's size is a bad one
	if ( s->pointCount < 3 || s->pointCount > size || s->ringCount < 3 || s->ringCount > s->pointCount ||
		 s->triangleCount < 1 || s->triangleCount > size ||
		 LayOutSoftBody( &soft, NULL ) > (size_t)( size - *cursor ) || s->bodyId < 0 ||
		 s->bodyId >= world->bodies.count || world->bodies.data[s->bodyId].id != s->bodyId ||
		 ( world->bodies.data[s->bodyId].flags & b2_isSoftBody ) == 0 )
	{
		return false;
	}
	AllocateSoftBody( &soft );
	int counts[2] = { 0 };
	bool ok = ReadBytes( data, size, cursor, soft.memory, soft.byteCount ) &&
			  ReadBytes( data, size, cursor, counts, sizeof( counts ) ) &&
			  AreIndicesValid( soft.corners, 3 * s->triangleCount, s->pointCount ) &&
			  AreIndicesValid( soft.shapeIds, s->triangleCount, world->shapes.count ) && counts[0] >= 0 &&
			  counts[1] >= 0 &&
			  (size_t)counts[0] * sizeof( b2SoftBodyTouch ) + (size_t)counts[1] * sizeof( b2SoftBodyForce ) <=
				  (size_t)( size - *cursor );
	if ( ok )
	{
		b2Array_Resize( soft.touches, counts[0] );
		b2Array_Resize( soft.forces, counts[1] );
		ok = ( counts[0] == 0 ||
			   ReadBytes( data, size, cursor, soft.touches.data, (size_t)counts[0] * sizeof( b2SoftBodyTouch ) ) ) &&
			 ( counts[1] == 0 ||
			   ReadBytes( data, size, cursor, soft.forces.data, (size_t)counts[1] * sizeof( b2SoftBodyForce ) ) );
		for ( int i = 0; i < counts[0]; ++i )
		{
			ok = ok && AreIndicesValid( &soft.touches.data[i].shapeId, 1, world->shapes.count );
		}
	}
	if ( ok == false )
	{
		FreeSoftBody( &soft );
		return false;
	}
	b2Array_Push( world->softBodies->bodies, soft );
	return true;
}

bool b2DeserializeSoftBodies( b2World* world, const uint8_t* data, int size, int* cursor )
{
	b2FreeSoftBodies( world );
	uint32_t header[4];
	if ( ReadBytes( data, size, cursor, header, sizeof( header ) ) == false || header[0] != B2_SOFT_SNAP_MAGIC ||
		 header[1] != B2_SOFT_SNAP_VERSION || header[2] != (uint32_t)sizeof( b2SoftBodyState ) )
	{
		b2Log( "snapshot soft body section mismatch\n" );
		return false;
	}
	world->softBodies = b2AllocZero( sizeof( b2SoftBodyWorld ) );
	for ( uint32_t i = 0; i < header[3]; ++i )
	{
		if ( ReadSoftBody( world, data, size, cursor ) == false )
		{
			b2FreeSoftBodies( world );
			return false;
		}
	}
	return true;
}

static uint64_t HashWords( uint64_t hash, const void* data, size_t byteCount )
{
	for ( size_t i = 0; i + sizeof( uint32_t ) <= byteCount; i += sizeof( uint32_t ) )
	{
		uint32_t word;
		memcpy( &word, (const char*)data + i, sizeof( word ) );
		hash = ( hash ^ (uint64_t)word ) * B2_SNAP_FNV_PRIME;
	}
	return hash;
}

uint64_t b2HashSoftBodies( const b2World* world, uint64_t hash )
{
	for ( int i = 0; i < world->softBodies->bodies.count; ++i )
	{
		const b2SoftBody* soft = world->softBodies->bodies.data + i;
		const b2Body* body = world->bodies.data + soft->state.bodyId;
		hash = HashWords( hash, soft->points, (size_t)soft->state.pointCount * sizeof( b2Vec2 ) );
		hash = HashWords( hash, soft->velocities, (size_t)soft->state.pointCount * sizeof( b2Vec2 ) );
		hash = HashWords( hash, &body->setIndex, sizeof( int ) );
		hash = HashWords( hash, &body->sleepTime, sizeof( float ) );
	}
	return hash;
}
