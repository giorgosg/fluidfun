// SPDX-License-Identifier: MIT
// Soft bodies without a fluid. The one in water is in sample_fluid.cpp, with the other scenes that have liquid.
#include "draw.h"
#include "sample.h"

#include "box2d/box2d.h"
#include "box2d/math_functions.h"
#include "box2d/soft_body.h"

#include <GLFW/glfw3.h>
#include <imgui.h>
#include <vector>

// Draws each soft body's outline as it is bent, and has the sliders that change them while they move
class SampleSoftBody : public Sample
{
public:
	explicit SampleSoftBody( SampleContext* context )
		: Sample( context )
	{
	}

	b2BodyId CreateSoftBody( const b2Vec2* corners, int count, b2Vec2 center, b2SoftBodyDef def )
	{
		b2Pos points[32];
		count = b2MinInt( count, 32 );
		for ( int i = 0; i < count; ++i )
		{
			points[i] = b2ToPos( b2Add( center, corners[i] ) );
		}
		def.points = points;
		def.count = count;
		b2BodyId bodyId = b2CreateSoftBody( m_worldId, &def );
		m_softBodies.push_back( bodyId );
		return bodyId;
	}

	b2BodyId CreateDisc( b2Vec2 center, float radius, const b2SoftBodyDef& def )
	{
		b2Vec2 corners[24];
		for ( int i = 0; i < 24; ++i )
		{
			corners[i] = b2RotateVector( b2MakeRot( b2UnwindAngle( 2.0f * B2_PI * i / 24.0f ) ), { radius, 0.0f } );
		}
		return CreateSoftBody( corners, 24, center, def );
	}

	b2BodyId CreateBox( b2Vec2 center, b2Vec2 half, const b2SoftBodyDef& def )
	{
		b2Vec2 corners[4] = { { -half.x, -half.y }, { half.x, -half.y }, { half.x, half.y }, { -half.x, half.y } };
		return CreateSoftBody( corners, 4, center, def );
	}

	// Points outward in turn at the first radius and the second
	b2BodyId CreateStar( b2Vec2 center, float outer, float inner, int tips, const b2SoftBodyDef& def )
	{
		b2Vec2 corners[32];
		for ( int i = 0; i < 2 * tips; ++i )
		{
			b2Rot turn = b2MakeRot( b2UnwindAngle( B2_PI * i / tips ) );
			corners[i] = b2RotateVector( turn, { i % 2 == 0 ? outer : inner, 0.0f } );
		}
		return CreateSoftBody( corners, 2 * tips, center, def );
	}

	void Step() override
	{
		Sample::Step();
		for ( b2BodyId bodyId : m_softBodies )
		{
			b2Pos points[256];
			int count = b2MinInt( b2SoftBody_GetOutline( bodyId, points, 256 ), 256 );
			for ( int i = 0, j = count - 1; i < count; j = i++ )
			{
				DrawLine( m_draw, points[j], points[i], b2_colorWhite );
			}
		}
	}

	// Sliders for how elastic every soft body of the sample is
	void DrawElasticity( b2SoftBodyDef* def )
	{
		bool changed =
			ImGui::SliderFloat( "Stiffness", &def->stiffness, 0.0f, 200000.0f, "%.0f", ImGuiSliderFlags_Logarithmic );
		changed |=
			ImGui::SliderFloat( "Firmness", &def->firmness, 1000.0f, 200000.0f, "%.0f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Damping", &def->damping, 0.0f, 200.0f, "%.1f", ImGuiSliderFlags_Logarithmic );
		for ( b2BodyId bodyId : m_softBodies )
		{
			if ( changed )
			{
				b2SoftBody_SetElasticity( bodyId, def->stiffness, def->firmness, def->damping );
			}
		}
	}

	std::vector<b2BodyId> m_softBodies;
};

// The same beam with a crate on it, by the two settings that hold it in shape: to the right, how hard the whole beam is
// pulled back to its shape, which keeps it from bending; upward, how hard each triangle is.
class SoftBeams : public SampleSoftBody
{
public:
	static constexpr int m_count = 5;

	explicit SoftBeams( SampleContext* context )
		: SampleSoftBody( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { -0.8f, 8.3f };
			m_context->camera.zoom = 10.0f;
		}

		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		shapeDef.material.friction = 0.9f;
		for ( int row = 0; row < m_count; ++row )
		{
			float floor = GetFloor( row );
			b2Polygon box = b2MakeOffsetBox( 11.0f, 0.1f, { 0.0f, floor - 0.1f }, b2Rot_identity );
			b2CreatePolygonShape( groundId, &shapeDef, &box );
			for ( int column = 0; column < m_count; ++column )
			{
				float x = GetX( column );
				for ( float side = -1.0f; side < 2.0f; side += 2.0f )
				{
					box = b2MakeOffsetBox( 0.2f, 0.7f, { x + 1.4f * side, floor + 0.7f }, b2Rot_identity );
					b2CreatePolygonShape( groundId, &shapeDef, &box );
				}

				b2SoftBodyDef def = b2DefaultSoftBodyDef();
				def.stiffness = m_stiffness[column];
				def.firmness = m_firmness[row];
				CreateBox( { x, floor + 1.61f }, { 1.7f, 0.2f }, def );

				bodyDef = b2DefaultBodyDef();
				bodyDef.type = b2_dynamicBody;
				bodyDef.position = b2ToPos( { x, floor + 2.3f } );
				b2BodyId crateId = b2CreateBody( m_worldId, &bodyDef );
				b2ShapeDef crateDef = b2DefaultShapeDef();
				crateDef.density = 1.0f;
				box = b2MakeBox( 0.3f, 0.3f );
				b2CreatePolygonShape( crateId, &crateDef, &box );
			}
		}
	}

	static float GetX( int column )
	{
		return 4.4f * ( column - 0.5f * ( m_count - 1 ) );
	}

	static float GetFloor( int row )
	{
		return 3.4f * row;
	}

	void Step() override
	{
		SampleSoftBody::Step();
		for ( int i = 0; i < m_count; ++i )
		{
			DrawString( m_draw, m_camera, b2ToPos( { GetX( i ) - 1.2f, -0.6f } ), b2_colorWhite, "stiffness %.0f",
						m_stiffness[i] );
			DrawString( m_draw, m_camera, b2ToPos( { -14.6f, GetFloor( i ) + 1.5f } ), b2_colorWhite, "firmness %.0f",
						m_firmness[i] );
		}
	}

	bool DrawControls() override
	{
		ImGui::TextWrapped( "To the right, more stiffness: it pulls a beam back to its whole shape." );
		ImGui::TextWrapped( "Upward, more firmness: it holds each triangle, and lets the beam bend." );
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SoftBeams( context );
	}

	static constexpr float m_stiffness[m_count] = { 0.0f, 20.0f, 100.0f, 1000.0f, 10000.0f };
	static constexpr float m_firmness[m_count] = { 1000.0f, 5000.0f, 20000.0f, 80000.0f, 200000.0f };
};

static int sampleSoftBeams = RegisterSample( "Soft Body", "Beams", SoftBeams::Create );

// Box2D's joints on soft bodies. Each holds the whole body, by where its undeformed shape lies best over it.
class SoftJoints : public SampleSoftBody
{
public:
	explicit SoftJoints( SampleContext* context )
		: SampleSoftBody( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 1.0f, 4.0f };
			m_context->camera.zoom = 5.6f;
			s_def = b2DefaultSoftBodyDef();
		}

		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon walls[4] = {
			b2MakeOffsetBox( 8.2f, 0.1f, { 0.0f, -0.1f }, b2Rot_identity ),
			b2MakeOffsetBox( 8.2f, 0.1f, { 0.0f, 8.1f }, b2Rot_identity ),
			b2MakeOffsetBox( 0.1f, 4.0f, { -8.1f, 4.0f }, b2Rot_identity ),
			b2MakeOffsetBox( 0.1f, 4.0f, { 8.1f, 4.0f }, b2Rot_identity ),
		};
		for ( const b2Polygon& wall : walls )
		{
			b2CreatePolygonShape( groundId, &shapeDef, &wall );
		}

		// A star on the end of a rope, by a hinge in its middle
		{
			b2RevoluteJointDef jointDef = b2DefaultRevoluteJointDef();
			b2BodyId previousId = groundId;
			b2Capsule link = { { 0.0f, -0.2f }, { 0.0f, 0.2f }, 0.06f };
			float x = -6.2f, top = 8.0f;
			for ( int i = 0; i < 6; ++i )
			{
				bodyDef = b2DefaultBodyDef();
				bodyDef.type = b2_dynamicBody;
				bodyDef.position = b2ToPos( { x, top - 0.25f } );
				b2BodyId linkId = b2CreateBody( m_worldId, &bodyDef );
				b2CreateCapsuleShape( linkId, &shapeDef, &link );
				SetHinge( &jointDef, previousId, linkId, { x, top } );
				b2CreateRevoluteJoint( m_worldId, &jointDef );
				previousId = linkId;
				top -= 0.5f;
			}
			b2BodyId starId = CreateStar( { x, top }, 0.9f, 0.45f, 5, s_def );
			SetHinge( &jointDef, previousId, starId, { x, top } );
			b2CreateRevoluteJoint( m_worldId, &jointDef );
			b2Body_SetLinearVelocity( starId, { 4.0f, 0.0f } );
		}

		// Two discs held apart by a spring, which is hung on another
		{
			b2BodyId upperId = CreateDisc( { -2.9f, 6.0f }, 0.5f, s_def );
			b2BodyId lowerId = CreateDisc( { -2.9f, 4.3f }, 0.6f, s_def );
			b2Body_SetLinearVelocity( lowerId, { 0.0f, 6.0f } );
			b2DistanceJointDef jointDef = b2DefaultDistanceJointDef();
			jointDef.enableSpring = true;
			jointDef.hertz = 1.5f;
			jointDef.dampingRatio = 0.1f;
			jointDef.base.bodyIdA = groundId;
			jointDef.base.bodyIdB = upperId;
			jointDef.base.localFrameA.p = { -2.9f, 8.0f };
			jointDef.restLength = 1.7f;
			b2CreateDistanceJoint( m_worldId, &jointDef );
			jointDef.base.bodyIdA = upperId;
			jointDef.base.bodyIdB = lowerId;
			jointDef.base.localFrameA.p = b2Vec2_zero;
			b2CreateDistanceJoint( m_worldId, &jointDef );
		}

		// A paddle turned by a motor, over discs to throw about
		{
			b2Vec2 hub = { 1.2f, 1.65f };
			b2BodyId paddleId = CreateStar( hub, 1.5f, 0.45f, 4, s_def );
			b2RevoluteJointDef jointDef = b2DefaultRevoluteJointDef();
			SetHinge( &jointDef, groundId, paddleId, hub );
			jointDef.enableMotor = true;
			jointDef.motorVelocity = -s_motor;
			jointDef.maxMotorTorque = 60.0f;
			m_motorId = b2CreateRevoluteJoint( m_worldId, &jointDef );
			for ( int i = 0; i < 4; ++i )
			{
				CreateDisc( { i < 2 ? -1.6f + 0.8f * i : 2.4f + 0.8f * i - 0.9f, 0.5f }, 0.35f, s_def );
			}
		}

		// A press on a slide, which squashes what lies under it
		{
			bodyDef = b2DefaultBodyDef();
			bodyDef.type = b2_dynamicBody;
			bodyDef.position = b2ToPos( { 6.3f, 4.5f } );
			b2BodyId pressId = b2CreateBody( m_worldId, &bodyDef );
			b2ShapeDef pressDef = b2DefaultShapeDef();
			pressDef.density = 4.0f;
			b2Polygon plate = b2MakeBox( 1.5f, 0.15f );
			b2CreatePolygonShape( pressId, &pressDef, &plate );
			b2PrismaticJointDef jointDef = b2DefaultPrismaticJointDef();
			jointDef.base.bodyIdA = groundId;
			jointDef.base.bodyIdB = pressId;
			jointDef.base.localFrameA.p = { 6.3f, 0.0f };
			jointDef.base.localFrameA.q = b2MakeRot( 0.5f * B2_PI );
			jointDef.base.localFrameB.q = b2MakeRot( 0.5f * B2_PI );
			jointDef.enableLimit = true;
			jointDef.lowerTranslation = 0.9f;
			jointDef.upperTranslation = 4.5f;
			jointDef.enableMotor = true;
			jointDef.maxMotorForce = 400.0f;
			m_pressId = b2CreatePrismaticJoint( m_worldId, &jointDef );
			CreateBox( { 6.3f, 0.75f }, { 0.7f, 0.7f }, s_def );
		}
	}

	static void SetHinge( b2RevoluteJointDef* def, b2BodyId bodyIdA, b2BodyId bodyIdB, b2Vec2 pivot )
	{
		def->base.bodyIdA = bodyIdA;
		def->base.bodyIdB = bodyIdB;
		def->base.localFrameA.p = b2Body_GetLocalPoint( bodyIdA, b2ToPos( pivot ) );
		def->base.localFrameB.p = b2Body_GetLocalPoint( bodyIdB, b2ToPos( pivot ) );
	}

	void Step() override
	{
		// Down for two seconds, and up for two
		float speed = ( m_stepCount / 120 ) % 2 == 0 ? -2.0f : 2.0f;
		b2PrismaticJoint_SetMotorVelocity( m_pressId, speed );
		SampleSoftBody::Step();
	}

	bool DrawControls() override
	{
		ImGui::TextWrapped( "Hinges, springs, a motor and a press. Drag any of them with the mouse." );
		DrawElasticity( &s_def );
		if ( ImGui::SliderFloat( "Motor", &s_motor, -10.0f, 10.0f, "%.1f rad/s" ) )
		{
			b2RevoluteJoint_SetMotorVelocity( m_motorId, -s_motor );
			b2Joint_WakeBodies( m_motorId );
		}
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SoftJoints( context );
	}

	inline static b2SoftBodyDef s_def = b2DefaultSoftBodyDef();
	inline static float s_motor = 3.0f;
	b2JointId m_motorId;
	b2JointId m_pressId;
};

static int sampleSoftJoints = RegisterSample( "Soft Body", "Joints", SoftJoints::Create );

// Heavy balls swinging on thin soft bodies, each by two hinges: an elastic and a rope
class SoftPendulum : public SampleSoftBody
{
public:
	explicit SoftPendulum( SampleContext* context )
		: SampleSoftBody( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 1.5f, 4.2f };
			m_context->camera.zoom = 6.0f;
		}

		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon box = b2MakeOffsetBox( 10.0f, 0.1f, { 0.0f, -0.1f }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &box );

		for ( int i = 0; i < m_count; ++i )
		{
			// From the hook out to the side and down a little
			b2Vec2 hook = { i == 0 ? -4.5f : 4.5f, 9.0f };
			b2Vec2 along = b2Normalize( { 1.0f, -0.6f } );
			b2Vec2 across = b2MulSV( 0.5f * s_width, b2LeftPerp( along ) );
			b2Vec2 end = b2MulAdd( hook, m_length, along );
			b2Vec2 corners[4] = { b2Sub( hook, across ), b2Sub( end, across ), b2Add( end, across ),
								  b2Add( hook, across ) };
			b2SoftBodyDef def = b2DefaultSoftBodyDef();
			def.stiffness = 0.0f;
			def.firmness = s_firmness[i];
			// Its pulls go by its mass, so a dense one gives less
			def.density = i == 0 ? def.density : 4.0f;
			m_bandIds[i] = CreateSoftBody( corners, 4, b2Vec2_zero, def );

			b2Vec2 pivots[2] = { b2MulAdd( hook, 0.1f, along ), b2MulAdd( end, -0.1f, along ) };
			bodyDef = b2DefaultBodyDef();
			bodyDef.type = b2_dynamicBody;
			bodyDef.position = b2ToPos( pivots[1] );
			m_ballIds[i] = b2CreateBody( m_worldId, &bodyDef );
			b2Circle circle = { { 0.0f, 0.0f }, m_radius };
			shapeDef.density = s_mass / ( B2_PI * m_radius * m_radius );
			m_shapeIds[i] = b2CreateCircleShape( m_ballIds[i], &shapeDef, &circle );

			for ( int k = 0; k < 2; ++k )
			{
				b2RevoluteJointDef jointDef = b2DefaultRevoluteJointDef();
				jointDef.base.bodyIdA = k == 0 ? groundId : m_ballIds[i];
				jointDef.base.bodyIdB = m_bandIds[i];
				jointDef.base.localFrameA.p = b2Body_GetLocalPoint( jointDef.base.bodyIdA, b2ToPos( pivots[k] ) );
				jointDef.base.localFrameB.p = b2Body_GetLocalPoint( m_bandIds[i], b2ToPos( pivots[k] ) );
				m_hingeIds[i][k] = b2CreateRevoluteJoint( m_worldId, &jointDef );
			}
		}
	}

	void Step() override
	{
		SampleSoftBody::Step();
		for ( int i = 0; i < m_count; ++i )
		{
			b2Pos hook = b2Body_GetWorldPoint( b2Joint_GetBodyA( m_hingeIds[i][0] ),
											   b2Joint_GetLocalFrameA( m_hingeIds[i][0] ).p );
			float length = b2Length( b2SubPos( b2Body_GetPosition( m_ballIds[i] ), hook ) );
			DrawString( m_draw, m_camera, b2OffsetPos( hook, { -0.9f, 0.3f } ), b2_colorWhite,
						"%s: %.0f %% of its length", i == 0 ? "elastic" : "rope",
						100.0f * length / ( m_length - 0.2f ) );
		}
	}

	bool DrawControls() override
	{
		ImGui::TextWrapped(
			"A heavy ball on a thin soft body, held by a hinge at each end. Drag the balls with the mouse." );
		for ( int i = 0; i < m_count; ++i )
		{
			if ( ImGui::SliderFloat( i == 0 ? "Elastic" : "Rope", s_firmness + i, 5000.0f, 1000000.0f, "%.0f",
									 ImGuiSliderFlags_Logarithmic ) )
			{
				b2SoftBody_SetElasticity( m_bandIds[i], 0.0f, s_firmness[i], b2DefaultSoftBodyDef().damping );
			}
		}
		if ( ImGui::SliderFloat( "Ball", &s_mass, 0.5f, 20.0f, "%.1f kg" ) )
		{
			for ( int i = 0; i < m_count; ++i )
			{
				b2Shape_SetDensity( m_shapeIds[i], s_mass / ( B2_PI * m_radius * m_radius ), true );
				b2Body_SetAwake( m_ballIds[i], true );
			}
		}
		ImGui::SliderFloat( "Width", &s_width, 0.1f, 0.5f, "%.2f m" );
		return ImGui::IsItemDeactivatedAfterEdit();
	}

	static Sample* Create( SampleContext* context )
	{
		return new SoftPendulum( context );
	}

	static constexpr int m_count = 2;
	static constexpr float m_length = 3.5f;
	static constexpr float m_radius = 0.4f;
	inline static float s_firmness[m_count] = { 20000.0f, 400000.0f };
	inline static float s_mass = 3.0f;
	inline static float s_width = 0.2f;
	b2BodyId m_bandIds[m_count];
	b2BodyId m_ballIds[m_count];
	b2ShapeId m_shapeIds[m_count];
	b2JointId m_hingeIds[m_count][2];
};

static int sampleSoftPendulum = RegisterSample( "Soft Body", "Pendulum", SoftPendulum::Create );

// A car whose tires are soft bodies on Box2D's wheel joints
class SoftTires : public SampleSoftBody
{
public:
	explicit SoftTires( SampleContext* context )
		: SampleSoftBody( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 0.0f, 2.5f };
			m_context->camera.zoom = 5.0f;
			m_context->debugDraw.drawJoints = false;
			s_def = GetTireDef();
		}

		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId groundId = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		shapeDef.material.friction = 0.9f;
		b2Polygon box = b2MakeOffsetBox( 60.0f, 0.5f, { 50.0f, -0.5f }, b2Rot_identity );
		b2CreatePolygonShape( groundId, &shapeDef, &box );
		for ( float x = -10.0f; x < 120.0f; x += 120.0f )
		{
			box = b2MakeOffsetBox( 0.5f, 3.0f, { x, 3.0f }, b2Rot_identity );
			b2CreatePolygonShape( groundId, &shapeDef, &box );
		}
		// Kerbs, round bumps, a washboard, and two ramps to jump from
		for ( int i = 0; i < 3; ++i )
		{
			box = b2MakeOffsetBox( 0.6f, 0.1f + 0.06f * i, { 8.0f + 5.0f * i, 0.0f }, b2Rot_identity );
			b2CreatePolygonShape( groundId, &shapeDef, &box );
			b2Circle bump = { { 26.0f + 4.0f * i, -0.6f }, 0.85f + 0.05f * i };
			b2CreateCircleShape( groundId, &shapeDef, &bump );
		}
		for ( int i = 0; i < 20; ++i )
		{
			b2Circle bump = { { 42.0f + 0.6f * i, 0.0f }, 0.1f };
			b2CreateCircleShape( groundId, &shapeDef, &bump );
		}
		for ( float x = 62.0f; x < 90.0f; x += 16.0f )
		{
			b2Vec2 corners[3] = { { x, 0.0f }, { x + 5.0f, 0.0f }, { x + 5.0f, 1.2f } };
			b2Hull hull = b2ComputeHull( corners, 3 );
			b2Polygon ramp = b2MakePolygon( &hull, 0.0f );
			b2CreatePolygonShape( groundId, &shapeDef, &ramp );
		}

		bodyDef = b2DefaultBodyDef();
		bodyDef.type = b2_dynamicBody;
		bodyDef.position = b2ToPos( { 0.0f, 1.25f } );
		m_chassisId = b2CreateBody( m_worldId, &bodyDef );
		b2Vec2 corners[6] = { { -1.6f, -0.3f }, { 1.6f, -0.3f },  { 1.6f, 0.1f },
							  { 0.3f, 0.75f },	{ -1.0f, 0.75f }, { -1.6f, 0.3f } };
		b2Hull hull = b2ComputeHull( corners, 6 );
		b2Polygon chassis = b2MakePolygon( &hull, 0.05f );
		b2ShapeDef chassisDef = b2DefaultShapeDef();
		chassisDef.density = 0.5f;
		b2CreatePolygonShape( m_chassisId, &chassisDef, &chassis );
		// Most of its weight is low down, so that it does not tip over at full throttle
		chassisDef.density = 6.0f;
		b2Polygon ballast = b2MakeOffsetBox( 1.4f, 0.08f, { 0.0f, -0.25f }, b2Rot_identity );
		b2CreatePolygonShape( m_chassisId, &chassisDef, &ballast );

		for ( int i = 0; i < 2; ++i )
		{
			b2Vec2 hub = { i == 0 ? -1.1f : 1.1f, 0.6f };
			b2BodyId tireId = CreateDisc( hub, 0.55f, s_def );
			b2WheelJointDef jointDef = b2DefaultWheelJointDef();
			jointDef.base.bodyIdA = m_chassisId;
			jointDef.base.bodyIdB = tireId;
			jointDef.base.localFrameA.q = b2MakeRot( 0.5f * B2_PI );
			jointDef.base.localFrameA.p = b2Body_GetLocalPoint( m_chassisId, b2ToPos( hub ) );
			jointDef.base.localFrameB.p = b2Body_GetLocalPoint( tireId, b2ToPos( hub ) );
			jointDef.maxMotorTorque = 6.0f;
			jointDef.enableMotor = true;
			jointDef.hertz = 4.0f;
			jointDef.dampingRatio = 0.7f;
			jointDef.lowerTranslation = -0.2f;
			jointDef.upperTranslation = 0.2f;
			jointDef.enableLimit = true;
			m_axleIds[i] = b2CreateWheelJoint( m_worldId, &jointDef );
		}
	}

	static b2SoftBodyDef GetTireDef()
	{
		b2SoftBodyDef def = b2DefaultSoftBodyDef();
		def.stiffness = 500.0f;
		def.firmness = 3000.0f;
		def.density = 1.0f;
		def.friction = 1.2f;
		def.triangleSize = 0.18f;
		return def;
	}

	void Step() override
	{
		float speed = 0.0f;
		if ( glfwGetKey( m_context->window, GLFW_KEY_A ) == GLFW_PRESS )
		{
			speed += m_speed;
		}
		if ( glfwGetKey( m_context->window, GLFW_KEY_D ) == GLFW_PRESS )
		{
			speed -= m_speed;
		}
		if ( speed != m_throttle )
		{
			m_throttle = speed;
			for ( b2JointId axleId : m_axleIds )
			{
				b2WheelJoint_SetMotorVelocity( axleId, speed );
				b2Joint_WakeBodies( axleId );
			}
		}
		SampleSoftBody::Step();
		DrawScreenTextLine( "left = a, right = d. Hold to drive." );
		float motion = b2Body_GetLinearVelocity( m_chassisId ).x;
		DrawScreenTextLine( "speed %.1f m/s", motion );
		m_context->camera.center.x = b2Body_GetPosition( m_chassisId ).x;
	}

	bool DrawControls() override
	{
		DrawElasticity( &s_def );
		if ( ImGui::Button( "Defaults" ) )
		{
			s_def = GetTireDef();
			m_context->restart = true;
		}
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SoftTires( context );
	}

	inline static b2SoftBodyDef s_def = GetTireDef();
	static constexpr float m_speed = 18.0f;
	float m_throttle = 0.0f;
	b2BodyId m_chassisId;
	b2JointId m_axleIds[2];
};

static int sampleSoftTires = RegisterSample( "Soft Body", "Tires", SoftTires::Create );
