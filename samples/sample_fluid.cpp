// SPDX-License-Identifier: MIT
#include "draw.h"
#include "sample.h"
#include "scene.h"

#include <GLFW/glfw3.h>
#include <imgui.h>

// Draws every particle. Liquid 0 is blue, then amber and red. Speed lightens each toward white, and liquid 0 coarser
// than the finest size is drawn greener. With showAsleep, sleeping particles are drawn dark. Shift moves the drawing.
static void DrawLiquid( SampleContext* context, b2FluidId fluid, float spacing, float pointSize, const float* color, bool showAsleep,
						b2Vec2 shift = b2Vec2_zero )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluid );
	static const float tints[3][3] = { { 40.0f, 110.0f, 255.0f }, { 230.0f, 170.0f, 40.0f }, { 200.0f, 40.0f, 60.0f } };
	for ( int i = 0; i < particles.count; ++i )
	{
		float scale = particles.sizes[i] / spacing;
		float speed = b2MinFloat( b2Length( { particles.velocitiesX[i], particles.velocitiesY[i] } ) / 8.0f, 1.0f );
		unsigned char liquid = particles.liquids[i];
		const float* tint = liquid == 0 && color != nullptr && color[0] + color[1] + color[2] > 0.0f ? color : tints[liquid % 3];
		uint32_t red = (uint32_t)( tint[0] + ( 255.0f - tint[0] ) * speed );
		uint32_t green = (uint32_t)( tint[1] + ( 255.0f - tint[1] ) * speed );
		uint32_t blue = (uint32_t)( tint[2] + ( 255.0f - tint[2] ) * speed );
		if ( scale > 1.05f && liquid == 0 )
		{
			green = b2MinInt( 255, (int)( (float)green + 60.0f * scale ) );
		}
		if ( showAsleep && particles.asleep[i] != 0 )
		{
			red = red * 2 / 5;
			green = green * 2 / 5;
			blue = blue * 2 / 5;
		}
		DrawPoint( context->draw, b2OffsetPos( particles.positions[i], shift ), pointSize * scale, b2HexColor( ( red << 16 ) | ( green << 8 ) | blue ) );
	}
}

class SampleFluid : public Sample
{
public:
	SampleFluid( SampleContext* context, LabSceneType type )
		: Sample( context )
	{
		static bool first = true;
		if ( first )
		{
			// Each scene keeps its own settings, starting from the liquid it was made to show
			for ( int i = 0; i < lab_sceneCount; ++i )
			{
				s_scenes[i] = LabDefaultScene( (LabSceneType)i );
				s_defs[i] = LabDefaultDef();
				s_defs[i].fluid.capacity = 2000000;
				LabSceneSettings( (LabSceneType)i, s_defs + i );
			}
			first = false;
		}

		m_scene = &s_scenes[type];
		m_def = &s_defs[type];
		if ( m_context->restart == false )
		{
			m_context->camera.center = { m_scene->viewCenter.x, m_scene->viewCenter.y };
			m_context->camera.zoom = m_scene->viewHalfWidth;
			// Only on opening the scene, so the Sub-steps slider still holds across restarts
			if ( m_scene->subSteps > 0 )
			{
				m_context->subStepCount = m_scene->subSteps;
			}
		}

		m_fluid = LabCreateScene( m_worldId, m_scene, m_def );
	}

	~SampleFluid() override
	{
		b2DestroyFluid( m_fluid );
	}

	void Step() override
	{
		if ( m_context->pause == false || m_context->singleStep > 0 )
		{
			LabStepScene( m_scene, m_fluid, 1.0f / m_context->hertz );
		}

		Sample::Step();

		DrawLiquid( m_context, m_fluid, m_def->fluid.particleSpacing, m_pointSize, m_scene->color, s_showAsleep );
	}

	bool DrawControls() override
	{
		ImGui::Text( "Particles %d", b2Fluid_GetParticleCount( m_fluid ) );
		b2FluidProfile p = b2Fluid_GetProfile( m_fluid );
		b2FluidParticles particles = b2Fluid_GetParticles( m_fluid );
		int asleep = 0;
		for ( int i = 0; i < particles.count; ++i )
		{
			asleep += particles.asleep[i] != 0 ? 1 : 0;
		}
		ImGui::Text( "Asleep %d", asleep );
		if ( ImGui::Checkbox( "Liquid sleeps", &m_def->fluid.enableSleep ) )
		{
			b2Fluid_EnableSleep( m_fluid, m_def->fluid.enableSleep );
		}
		ImGui::Checkbox( "Show asleep", &s_showAsleep );

		bool changed = false;
		changed |= ImGui::SliderFloat( "Stiffness", &m_def->liquid.tuning.stiffness, 0.0f, 0.1f, "%.3f" );
		changed |= ImGui::SliderFloat( "Near", &m_def->liquid.tuning.nearStiffness, 0.0f, 0.25f, "%.3f" );
		changed |= ImGui::SliderFloat( "Tensile pressure", &m_def->liquid.tuning.tensilePressure, 0.0f, 1.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Cohesion", &m_def->liquid.cohesion, 0.0f, 0.25f, "%.3f" );
		changed |= ImGui::SliderFloat( "Adhesion", &m_def->liquid.adhesion, 0.0f, 0.25f, "%.3f" );
		changed |= ImGui::SliderFloat( "Viscosity", &m_def->liquid.viscosity, 0.0f, 20.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Quad viscosity", &m_def->liquid.tuning.quadraticViscosity, 0.0f, 5.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Fast speed (0 off)", &m_def->liquid.tuning.adaptiveSpeed, 0.0f, 12.0f, "%.1f" );
		changed |= ImGui::Checkbox( "Respect depth limit", &m_def->liquid.tuning.adaptiveDepthLimit );
		ImGui::Text( "Size changes %d", p.sizeChanges );
		changed |= ImGui::SliderFloat( "Full box", &m_def->fluid.adaptiveFullBox, 0.5f, 1.2f, "%.2f" );
		changed |= ImGui::SliderFloat( "Size tolerance", &m_def->liquid.tuning.adaptiveTolerance, 0.0f, 0.45f, "%.2f" );
		changed |= ImGui::SliderFloat( "Split/merge limit", &m_def->liquid.tuning.adaptiveLimit, 1.5f, 4.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Exchange rate /s", &m_def->liquid.tuning.adaptiveRate, 0.5f, 60.0f, "%.1f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Contact pressure", &m_def->liquid.tuning.buoyancyAssist, 0.0f, 2.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Friction", &m_def->liquid.friction, 0.0f, 0.95f, "%.2f" );
		changed |= ImGui::SliderFloat( "Added mass", &m_def->liquid.tuning.addedMass, 0.0f, 1.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Spring stiffness", &m_def->liquid.springStiffness, 0.0f, 100000.0f, "%.0f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Plasticity", &m_def->liquid.plasticity, 0.0f, 5.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Yield ratio", &m_def->liquid.yieldRatio, 0.0f, 0.5f, "%.2f" );
		changed |= ImGui::Checkbox( "Form springs after spawn", &m_def->liquid.formSpringsAfterSpawn );
		if ( changed )
		{
			b2Fluid_SetAdaptiveFullBox( m_fluid, m_def->fluid.adaptiveFullBox );
			b2Liquid_SetDef( m_scene->liquids[0], &m_def->liquid );
		}

		ImGui::SliderFloat( "Dot size", &m_pointSize, 1.0f, 12.0f, "%.1f" );

		// These need a new scene. A live change of the adaptive ratio or depth regrades the whole liquid at once and a
		// settled pool bounces for many seconds.
		bool rebuild = ImGui::SliderFloat( "Spacing", &m_def->fluid.particleSpacing, 0.02f, 0.2f, "%.3f" );
		rebuild |= ImGui::SliderFloat( "Adaptive ratio", &m_def->liquid.tuning.adaptiveRatio, 1.0f, 30.0f, "%.1f" );
		rebuild |= ImGui::SliderFloat( "Adaptive depth", &m_def->fluid.adaptiveDepth, 0.0f, 60.0f, "%.1f" );
		rebuild |= ImGui::SliderFloat( "Liquid density", &m_def->liquid.density, 0.25f, 4.0f, "%.2f" );
		// Read at each spawn, so the scene is spawned again to show it
		rebuild |= ImGui::SliderFloat( "Spawn spacing", &m_def->liquid.tuning.spawnSpacing, 0.95f, 1.25f, "%.3f" );
		if ( m_scene->type == lab_tank )
		{
			rebuild |= ImGui::SliderInt( "Crates", &m_scene->crateCount, 0, 40 );
		}
		if ( m_scene->controlLabel != nullptr )
		{
			// A range over two decades, such as the ball's density, reads better on a log scale
			bool wide = m_scene->controlMin > 0.0f && m_scene->controlMax >= 100.0f * m_scene->controlMin;
			bool moved = ImGui::SliderFloat( m_scene->controlLabel, &m_scene->control, m_scene->controlMin, m_scene->controlMax, wide ? "%.3f" : "%.2f",
											 wide ? ImGuiSliderFlags_Logarithmic : 0 );

			// The hole and the ball are built into the scene
			rebuild |= moved && ( m_scene->type == lab_hole || m_scene->type == lab_tap || m_scene->type == lab_space || m_scene->type == lab_splash || m_scene->type == lab_drain || m_scene->type == lab_pool ||
						 m_scene->type == lab_tanks );
		}
		if ( rebuild )
		{
			m_context->restart = true;
		}
		return false;
	}

	template <LabSceneType type>
	static Sample* Create( SampleContext* context )
	{
		return new SampleFluid( context, type );
	}

	static inline LabDef s_defs[lab_sceneCount];
	static inline LabScene s_scenes[lab_sceneCount];
	static inline bool s_showAsleep = false;

	LabScene* m_scene;
	LabDef* m_def;
	b2FluidId m_fluid;
	float m_pointSize = 4.0f;
};

// Scenes that show the liquid off are under Fluid. Fluid Tests holds the ones built to stress or measure it.
static int sampleTank = RegisterSample( "Fluid", "Tank", SampleFluid::Create<lab_tank> );
static int sampleHole = RegisterSample( "Fluid", "Hole And Slopes", SampleFluid::Create<lab_hole> );
static int sampleBoat = RegisterSample( "Fluid", "Paddle Boat", SampleFluid::Create<lab_boat> );
static int sampleDrum = RegisterSample( "Fluid", "Rotating Tank", SampleFluid::Create<lab_drum> );
static int sampleWheel = RegisterSample( "Fluid", "Water Wheel", SampleFluid::Create<lab_wheel> );
static int sampleWaves = RegisterSample( "Fluid", "Wave Maker", SampleFluid::Create<lab_waves> );
static int sampleSplash = RegisterSample( "Fluid", "Splash", SampleFluid::Create<lab_splash> );
static int sampleDrain = RegisterSample( "Fluid Tests", "Deep Drain", SampleFluid::Create<lab_drain> );
static int samplePool = RegisterSample( "Fluid Tests", "Deep Pool", SampleFluid::Create<lab_pool> );
static int sampleDrop = RegisterSample( "Fluid", "Drop", SampleFluid::Create<lab_drop> );
static int sampleLayers = RegisterSample( "Fluid", "Three Liquids", SampleFluid::Create<lab_layers> );
static int sampleChain = RegisterSample( "Fluid Tests", "Chain Bowl", SampleFluid::Create<lab_chain> );
static int sampleTap = RegisterSample( "Fluid", "Dripping Tap", SampleFluid::Create<lab_tap> );
static int sampleHoney = RegisterSample( "Fluid", "Honey Race", SampleFluid::Create<lab_honey> );
static int sampleLava = RegisterSample( "Fluid", "Lava Lamp", SampleFluid::Create<lab_lava> );
static int sampleSpace = RegisterSample( "Fluid", "Zero-G Drops", SampleFluid::Create<lab_space> );
static int samplePlunge = RegisterSample( "Fluid", "Drop Into Pool", SampleFluid::Create<lab_plunge> );
static int sampleMercury = RegisterSample( "Fluid", "Quicksilver", SampleFluid::Create<lab_mercury> );
static int sampleSlime = RegisterSample( "Fluid", "Slime Stairs", SampleFluid::Create<lab_slime> );
static int sampleJelly = RegisterSample( "Fluid", "Jelly And Dough", SampleFluid::Create<lab_jelly> );
static int sampleBasin = RegisterSample( "Fluid", "Overflowing Basin", SampleFluid::Create<lab_basin> );
static int sampleSprinkler = RegisterSample( "Fluid", "Sprinkler", SampleFluid::Create<lab_sprinkler> );
static int sampleTiles = RegisterSample( "Fluid", "Tile Floor", SampleFluid::Create<lab_tiles> );
static int sampleTanks = RegisterSample( "Fluid Tests", "Far Tanks", SampleFluid::Create<lab_tanks> );

// Two crates held kinematic in a settled pool and then let go: one floating at its own draft, one with its centre at
// half depth. Each is lowered into the water at 0.5 m/s once the pool has settled, held still, and made dynamic, after
// Hold seconds or on G. R starts again. Not one of the test scenes. For seeing what a release does to the liquid round a body that was held in it.
class SampleHeldCrates : public Sample
{
public:
	explicit SampleHeldCrates( SampleContext* context )
		: Sample( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 0.0f, 2.5f };
			m_context->camera.zoom = 8.0f;
		}

		float half = 0.5f * s_width, wallHeight = s_depth + 3.0f;
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId ground = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon box = b2MakeOffsetBox( half + 0.5f, 0.25f, { 0.0f, -0.25f }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );
		box = b2MakeOffsetBox( 0.25f, 0.5f * wallHeight, { -half - 0.25f, 0.5f * wallHeight }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );
		box = b2MakeOffsetBox( 0.25f, 0.5f * wallHeight, { half + 0.25f, 0.5f * wallHeight }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );

		b2FluidDef fluidDef = b2DefaultFluidDef();
		m_spacing = fluidDef.particleSpacing;
		m_fluid = b2CreateFluid( m_worldId, &fluidDef );
		b2LiquidDef liquidDef = b2DefaultLiquidDef();
		b2LiquidId water = b2CreateLiquid( m_fluid, &liquidDef );
		b2Liquid_SpawnBox( water, { -half + 0.5f * m_spacing, 0.5f * m_spacing }, { half - 0.5f * m_spacing, s_depth }, b2Vec2_zero );

		// Held 0.5 m over the water while the pool settles, out of the liquid's reach
		bodyDef.type = b2_kinematicBody;
		shapeDef.density = s_density;
		b2Polygon crate = b2MakeSquare( s_halfSize );
		for ( int i = 0; i < 2; ++i )
		{
			bodyDef.position = { i == 0 ? -0.25f * s_width : 0.25f * s_width, s_depth + 0.5f + s_halfSize };
			m_crates[i] = b2CreateBody( m_worldId, &bodyDef );
			b2CreatePolygonShape( m_crates[i], &shapeDef, &crate );
		}
	}

	~SampleHeldCrates() override
	{
		b2DestroyFluid( m_fluid );
	}

	// Where each crate's centre goes: the floating one with the share of it under the surface its density gives, the
	// other at half the depth
	float Target( int i, float level ) const
	{
		return i == 0 ? level - ( 2.0f * s_density - 1.0f ) * s_halfSize : 0.5f * level;
	}

	void Release()
	{
		for ( b2BodyId crate : m_crates )
		{
			b2Body_SetLinearVelocity( crate, b2Vec2_zero );
			b2Body_SetType( crate, b2_dynamicBody );
		}
		m_phase = phase_released;
		m_releaseChanges = 0;
		m_releaseSteps = 0;
	}

	void Step() override
	{
		bool stepping = m_context->pause == false || m_context->singleStep > 0;
		float dt = m_context->hertz > 0.0f ? 1.0f / m_context->hertz : 0.0f;
		if ( stepping )
		{
			m_time += dt;
			if ( m_phase == phase_settling && m_time >= s_settle )
			{
				// The surface under each crate, read once, as the pool has settled
				for ( int i = 0; i < 2; ++i )
				{
					b2Pos at = b2Body_GetPosition( m_crates[i] );
					b2Pos surface;
					m_level[i] = b2Fluid_GetSurfaceHeight( m_fluid, { at.x, 0.5f * s_depth }, &surface ) ? (float)surface.y : s_depth;
					b2Body_SetLinearVelocity( m_crates[i], { 0.0f, -s_lowerSpeed } );
				}
				m_phase = phase_lowering;
			}
			if ( m_phase == phase_lowering )
			{
				bool placed = true;
				for ( int i = 0; i < 2; ++i )
				{
					float y = (float)b2Body_GetPosition( m_crates[i] ).y, target = Target( i, m_level[i] );
					// Slow down over the last step so it stops on the target
					float speed = b2MinFloat( s_lowerSpeed, b2MaxFloat( 0.0f, y - target ) / b2MaxFloat( dt, 1e-6f ) );
					b2Body_SetLinearVelocity( m_crates[i], { 0.0f, -speed } );
					placed = placed && speed <= 0.0f;
				}
				if ( placed )
				{
					m_phase = phase_holding;
					m_holdStart = m_time;
				}
			}
			if ( m_phase == phase_holding && s_autoRelease && m_time - m_holdStart >= s_hold )
			{
				Release();
			}
		}

		Sample::Step();

		b2FluidProfile profile = b2Fluid_GetProfile( m_fluid );
		if ( stepping && m_phase == phase_released && m_releaseSteps < 3 )
		{
			m_releaseChanges += profile.sizeChanges;
			m_releaseSteps += 1;
		}
		DrawLiquid( m_context, m_fluid, m_spacing, s_pointSize, nullptr, false );
	}

	void Keyboard( int key, int, int ) override
	{
		if ( key == GLFW_KEY_G && m_phase == phase_holding )
		{
			Release();
		}
	}

	bool DrawControls() override
	{
		static const char* phases[] = { "settling", "lowering", "held", "released" };
		ImGui::Text( "%s, %.1f s", phases[m_phase], m_time );
		ImGui::Text( "Particles %d", b2Fluid_GetParticleCount( m_fluid ) );
		b2FluidProfile profile = b2Fluid_GetProfile( m_fluid );
		ImGui::Text( "Size changes %d", profile.sizeChanges );
		if ( m_phase == phase_released )
		{
			ImGui::Text( "In the 3 steps from release %d", m_releaseChanges );
		}

		b2FluidParticles particles = b2Fluid_GetParticles( m_fluid );
		double speed2 = 0.0;
		for ( int i = 0; i < particles.count; ++i )
		{
			speed2 += (double)particles.velocitiesX[i] * particles.velocitiesX[i] + (double)particles.velocitiesY[i] * particles.velocitiesY[i];
		}
		ImGui::Text( "Liquid rms %.3f m/s", particles.count > 0 ? sqrt( speed2 / particles.count ) : 0.0 );

		if ( m_phase == phase_holding && ImGui::Button( "Release (G)" ) )
		{
			Release();
		}
		ImGui::Checkbox( "Release after hold", &s_autoRelease );
		ImGui::SliderFloat( "Hold, s", &s_hold, 0.5f, 10.0f, "%.1f" );
		ImGui::SliderFloat( "Dot size", &s_pointSize, 1.0f, 12.0f, "%.1f" );

		// These need a new scene
		bool rebuild = ImGui::SliderFloat( "Settle, s", &s_settle, 1.0f, 30.0f, "%.1f" );
		rebuild |= ImGui::SliderFloat( "Crate density", &s_density, 0.05f, 0.95f, "%.2f" );
		rebuild |= ImGui::SliderFloat( "Pool depth", &s_depth, 1.5f, 5.0f, "%.1f" );
		ImGui::TextWrapped( "R starts again." );
		if ( rebuild )
		{
			m_context->restart = true;
		}
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SampleHeldCrates( context );
	}

	enum Phase
	{
		phase_settling,
		phase_lowering,
		phase_holding,
		phase_released,
	};

	static inline float s_width = 12.0f, s_depth = 2.5f, s_halfSize = 0.6f, s_density = 0.5f;
	static inline float s_settle = 8.0f, s_hold = 3.0f, s_lowerSpeed = 0.5f, s_pointSize = 4.0f;
	static inline bool s_autoRelease = true;

	b2FluidId m_fluid;
	b2BodyId m_crates[2];
	float m_spacing, m_time = 0.0f, m_holdStart = 0.0f, m_level[2] = { 0.0f, 0.0f };
	Phase m_phase = phase_settling;
	int m_releaseChanges = 0, m_releaseSteps = 0;
};

static int sampleHeldCrates = RegisterSample( "Fluid Tests", "Held Crates", SampleHeldCrates::Create );

// A debug draw that passes everything on to another, moved by shift, so a second world can be drawn beside the first
struct ShiftedDraw
{
	b2DebugDraw draw;
	const b2DebugDraw* base;
	b2Vec2 shift;

	static const ShiftedDraw* Of( void* context )
	{
		return static_cast<const ShiftedDraw*>( context );
	}

	b2WorldTransform Move( b2WorldTransform t ) const
	{
		t.p = b2OffsetPos( t.p, shift );
		return t;
	}

	explicit ShiftedDraw( const b2DebugDraw* from, b2Vec2 by )
		: draw( *from )
		, base( from )
		, shift( by )
	{
		draw.context = this;
		draw.drawingBounds = { b2Sub( from->drawingBounds.lowerBound, by ), b2Sub( from->drawingBounds.upperBound, by ) };
		draw.DrawPolygonFcn = []( b2WorldTransform t, const b2Vec2* v, int n, b2HexColor c, void* x ) {
			Of( x )->base->DrawPolygonFcn( Of( x )->Move( t ), v, n, c, Of( x )->base->context );
		};
		draw.DrawSolidPolygonFcn = []( b2WorldTransform t, const b2Vec2* v, int n, float r, b2HexColor c, void* x ) {
			Of( x )->base->DrawSolidPolygonFcn( Of( x )->Move( t ), v, n, r, c, Of( x )->base->context );
		};
		draw.DrawCircleFcn = []( b2Pos p, float r, b2HexColor c, void* x ) {
			Of( x )->base->DrawCircleFcn( b2OffsetPos( p, Of( x )->shift ), r, c, Of( x )->base->context );
		};
		draw.DrawSolidCircleFcn = []( b2WorldTransform t, b2Vec2 p, float r, b2HexColor c, void* x ) {
			Of( x )->base->DrawSolidCircleFcn( Of( x )->Move( t ), p, r, c, Of( x )->base->context );
		};
		draw.DrawSolidCapsuleFcn = []( b2Pos a, b2Pos b, float r, b2HexColor c, void* x ) {
			b2Vec2 d = Of( x )->shift;
			Of( x )->base->DrawSolidCapsuleFcn( b2OffsetPos( a, d ), b2OffsetPos( b, d ), r, c, Of( x )->base->context );
		};
		draw.DrawLineFcn = []( b2Pos a, b2Pos b, b2HexColor c, void* x ) {
			b2Vec2 d = Of( x )->shift;
			Of( x )->base->DrawLineFcn( b2OffsetPos( a, d ), b2OffsetPos( b, d ), c, Of( x )->base->context );
		};
		draw.DrawTransformFcn = []( b2WorldTransform t, void* x ) {
			Of( x )->base->DrawTransformFcn( Of( x )->Move( t ), Of( x )->base->context );
		};
		draw.DrawPointFcn = []( b2Pos p, float size, b2HexColor c, void* x ) {
			Of( x )->base->DrawPointFcn( b2OffsetPos( p, Of( x )->shift ), size, c, Of( x )->base->context );
		};
		draw.DrawStringFcn = []( b2Pos p, const char* text, b2HexColor c, void* x ) {
			Of( x )->base->DrawStringFcn( b2OffsetPos( p, Of( x )->shift ), text, c, Of( x )->base->context );
		};
		draw.DrawBoundsFcn = []( b2AABB box, b2HexColor c, void* x ) {
			b2Vec2 d = Of( x )->shift;
			Of( x )->base->DrawBoundsFcn( { b2Add( box.lowerBound, d ), b2Add( box.upperBound, d ) }, c, Of( x )->base->context );
		};
	}
};

// PLAN 5.1's decision on BG4 (findings 98): how much of a body is under liquid. The same pool twice, side by side, each
// in a world of its own so nothing crosses between them, built the same way from the same start. Left, the share is
// the liquid's level on the body over its height, which leaves out liquid on faces within 60 degrees of up; right, the
// body's area below the surface beside it (b2FluidDef::enableSubmergedArea). In each, once the pool has settled, a
// 1.2 m crate turned Crate angle is lowered kinematic to its centre at mid-depth, held there Hold seconds, and let go,
// and at the same moment a 1.2 m circle is dropped from 0.35 m over the surface. The share sets the buoyancy the make-up gives a still body all under, so on the left a crate
// turned 30 to 60 degrees, or a circle near the liquid's density, gets about half its lift and sinks.
class SampleSubmergedShare : public Sample
{
public:
	explicit SampleSubmergedShare( SampleContext* context )
		: Sample( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 0.5f * s_shift, 2.5f };
			m_context->camera.zoom = 11.0f;
		}

		b2WorldDef worldDef = b2DefaultWorldDef();
		worldDef.workerCount = m_context->workerCount;
		worldDef.userTaskContext = this;
		worldDef.enableSleep = m_context->enableSleep;
		worldDef.capacity = m_context->capacity;
		m_other = b2CreateWorld( &worldDef );
		b2World_SetContactRecycleDistance( m_other, m_context->recycleDistance );

		Build( 0, m_worldId );
		Build( 1, m_other );
	}

	~SampleSubmergedShare() override
	{
		b2DestroyFluid( m_fluids[0] );
		b2DestroyFluid( m_fluids[1] );
		b2DestroyWorld( m_other );
	}

	// One copy: a pool between walls, and the crate and the circle held kinematic over the walls while it settles
	void Build( int copy, b2WorldId world )
	{
		float half = 0.5f * s_width, wallHeight = s_depth + 2.5f;
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId ground = b2CreateBody( world, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon box = b2MakeOffsetBox( half + 0.5f, 0.25f, { 0.0f, -0.25f }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );
		box = b2MakeOffsetBox( 0.25f, 0.5f * wallHeight, { -half - 0.25f, 0.5f * wallHeight }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );
		box = b2MakeOffsetBox( 0.25f, 0.5f * wallHeight, { half + 0.25f, 0.5f * wallHeight }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );

		b2FluidDef fluidDef = b2DefaultFluidDef();
		fluidDef.enableSubmergedArea = copy == 1;
		m_spacing = fluidDef.particleSpacing;
		m_fluids[copy] = b2CreateFluid( world, &fluidDef );
		b2LiquidDef liquidDef = b2DefaultLiquidDef();
		b2LiquidId water = b2CreateLiquid( m_fluids[copy], &liquidDef );
		b2Liquid_SpawnBox( water, { -half + 0.5f * m_spacing, 0.5f * m_spacing }, { half - 0.5f * m_spacing, s_depth }, b2Vec2_zero );

		bodyDef.type = b2_kinematicBody;
		bodyDef.position = { -0.25f * s_width, wallHeight + 1.0f };
		bodyDef.rotation = b2MakeRot( s_angle * B2_PI / 180.0f );
		m_crates[copy] = b2CreateBody( world, &bodyDef );
		shapeDef.density = s_crateDensity;
		b2Polygon crate = b2MakeSquare( 0.5f * s_size );
		b2CreatePolygonShape( m_crates[copy], &shapeDef, &crate );

		bodyDef.position = { 0.25f * s_width, wallHeight + 1.0f };
		bodyDef.rotation = b2Rot_identity;
		m_circles[copy] = b2CreateBody( world, &bodyDef );
		shapeDef.density = s_circleDensity;
		b2Circle circle = { { 0.0f, 0.0f }, 0.5f * s_size };
		b2CreateCircleShape( m_circles[copy], &shapeDef, &circle );
	}

	// Both copies at once, in the same step: the circle put with its bottom 0.35 m over the surface, read beside the
	// pool's middle, and the crate and the circle made dynamic at rest
	void Release()
	{
		for ( int copy = 0; copy < 2; ++copy )
		{
			b2Pos surface;
			float level = b2Fluid_GetSurfaceHeight( m_fluids[copy], { 0.0f, 0.5f * s_depth }, &surface ) ? (float)surface.y : s_depth;
			b2Body_SetTransform( m_circles[copy], { 0.25f * s_width, level + 0.35f + 0.5f * s_size }, b2Rot_identity );
			b2BodyId bodies[2] = { m_crates[copy], m_circles[copy] };
			for ( b2BodyId body : bodies )
			{
				b2Body_SetType( body, b2_dynamicBody );
				b2Body_SetLinearVelocity( body, b2Vec2_zero );
				b2Body_SetAngularVelocity( body, 0.0f );
			}
		}
		m_phase = phase_released;
		m_phaseStart = m_time;
	}

	void Step() override
	{
		bool stepping = m_context->pause == false || m_context->singleStep > 0;
		float dt = m_context->hertz > 0.0f ? 1.0f / m_context->hertz : 0.0f;
		if ( stepping )
		{
			m_time += dt;
			if ( m_phase == phase_settling && m_time >= s_settle )
			{
				// The crate goes down to its centre at half the surface's height, read once the pool has settled
				b2Pos surface;
				m_target = 0.5f * ( b2Fluid_GetSurfaceHeight( m_fluids[0], { 0.0f, 0.5f * s_depth }, &surface ) ? (float)surface.y : s_depth );
				m_phase = phase_lowering;
			}
			if ( m_phase == phase_lowering )
			{
				// The same velocity in both copies, from the left crate's height, slowing over the last step to stop on
				// the target
				float y = (float)b2Body_GetPosition( m_crates[0] ).y;
				float speed = b2MinFloat( s_lowerSpeed, b2MaxFloat( 0.0f, y - m_target ) / b2MaxFloat( dt, 1e-6f ) );
				for ( b2BodyId crate : m_crates )
				{
					b2Body_SetLinearVelocity( crate, { 0.0f, -speed } );
				}
				if ( speed <= 0.0f )
				{
					m_phase = phase_holding;
					m_phaseStart = m_time;
				}
			}
			if ( m_phase == phase_holding && m_time - m_phaseStart >= s_hold )
			{
				Release();
			}
		}

		// The base steps and draws the left copy; the right one goes the same way, drawn shifted
		b2World_EnableSleeping( m_other, m_context->enableSleep );
		b2World_EnableWarmStarting( m_other, m_context->enableWarmStarting );
		b2World_EnableContinuous( m_other, m_context->enableContinuous );
		b2World_SetRestitutionIterations( m_other, m_context->restitutionIterations );
		b2World_EnableRestitutionPropagation( m_other, m_context->enableRestitutionPropagation );
		b2World_EnableSSE2Fallback( m_other, m_context->enableSSE2Fallback );
		Sample::Step();
		if ( stepping && dt > 0.0f )
		{
			b2World_Step( m_other, dt, m_context->subStepCount );
		}
		ShiftedDraw shifted( &m_context->debugDraw, { s_shift, 0.0f } );
		b2World_Draw( m_other, &shifted.draw );

		DrawLiquid( m_context, m_fluids[0], m_spacing, s_pointSize, nullptr, false );
		DrawLiquid( m_context, m_fluids[1], m_spacing, s_pointSize, nullptr, false, { s_shift, 0.0f } );
		float labelY = s_depth + 3.0f;
		DrawString( m_context->draw, &m_context->camera, { -0.5f * s_width, labelY }, b2_colorWhite, "Level on the body (today)" );
		DrawString( m_context->draw, &m_context->camera, { s_shift - 0.5f * s_width, labelY }, b2_colorWhite, "Area below the surface beside it" );
	}

	bool DrawControls() override
	{
		static const char* phases[] = { "settling", "lowering the crate", "holding it", "released" };
		ImGui::Text( "%s, %.1f s", phases[m_phase], m_phase == phase_released ? m_time - m_phaseStart : m_time );
		static const char* names[] = { "Level", "Area" };
		for ( int copy = 0; copy < 2; ++copy )
		{
			b2FluidBodyState crate = b2Fluid_GetBodyState( m_fluids[copy], m_crates[copy] );
			b2FluidBodyState circle = b2Fluid_GetBodyState( m_fluids[copy], m_circles[copy] );
			float crateAngle = b2Rot_GetAngle( b2Body_GetRotation( m_crates[copy] ) ) * 180.0f / B2_PI;
			ImGui::Text( "%s: crate y %.2f, %.0f deg, under %.2f", names[copy], (float)b2Body_GetPosition( m_crates[copy] ).y, crateAngle,
						 crate.submerged );
			ImGui::Text( "%s: circle y %.2f, under %.2f", names[copy], (float)b2Body_GetPosition( m_circles[copy] ).y, circle.submerged );
		}
		ImGui::SliderFloat( "Dot size", &s_pointSize, 1.0f, 12.0f, "%.1f" );

		// These start again
		bool rebuild = ImGui::SliderFloat( "Crate angle", &s_angle, 0.0f, 90.0f, "%.0f" );
		rebuild |= ImGui::SliderFloat( "Crate density", &s_crateDensity, 0.1f, 1.5f, "%.2f" );
		rebuild |= ImGui::SliderFloat( "Circle density", &s_circleDensity, 0.1f, 1.5f, "%.2f" );
		rebuild |= ImGui::SliderFloat( "Settle, s", &s_settle, 2.0f, 20.0f, "%.1f" );
		rebuild |= ImGui::SliderFloat( "Hold, s", &s_hold, 0.5f, 10.0f, "%.1f" );
		ImGui::TextWrapped( "R starts again. The mouse drags bodies in the left pool only." );
		if ( rebuild )
		{
			m_context->restart = true;
		}
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SampleSubmergedShare( context );
	}

	enum Phase
	{
		phase_settling,
		phase_lowering,
		phase_holding,
		phase_released,
	};

	static inline float s_width = 8.0f, s_depth = 3.4f, s_size = 1.2f, s_shift = 10.0f, s_lowerSpeed = 1.0f;
	static inline float s_angle = 35.0f, s_crateDensity = 0.8f, s_circleDensity = 0.9f, s_settle = 8.0f, s_hold = 3.0f;
	static inline float s_pointSize = 4.0f;

	b2WorldId m_other;
	b2FluidId m_fluids[2];
	b2BodyId m_crates[2], m_circles[2];
	float m_spacing = 0.0f, m_time = 0.0f, m_phaseStart = 0.0f, m_target = 0.0f;
	Phase m_phase = phase_settling;
};

static int sampleSubmergedShare = RegisterSample( "Fluid Tests", "Submerged Share", SampleSubmergedShare::Create );
