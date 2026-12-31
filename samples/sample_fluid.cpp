// SPDX-License-Identifier: MIT
#include "draw.h"
#include "sample.h"
#include "scene.h"

#include <GLFW/glfw3.h>
#include <imgui.h>
#include <initializer_list>

// Draws every particle. Liquid 0 is blue, then amber and red. Speed lightens each toward white, and liquid 0 coarser
// than the finest size is drawn greener. Sand that takes liquid in is drawn darker the wetter it is. With showAsleep, sleeping particles are drawn dark.
static void DrawLiquid( SampleContext* context, b2FluidId fluid, float spacing, float pointSize, const float* color, bool sand, bool showAsleep )
{
	b2FluidParticles particles = b2Fluid_GetParticles( fluid );
	static const float tints[3][3] = { { 40.0f, 110.0f, 255.0f }, { 230.0f, 170.0f, 40.0f }, { 200.0f, 40.0f, 60.0f } };
	for ( int i = 0; i < particles.count; ++i )
	{
		float scale = particles.sizes[i] / spacing;
		float speed = b2MinFloat( b2Length( { particles.velocitiesX[i], particles.velocitiesY[i] } ) / 8.0f, 1.0f );
		unsigned char liquid = particles.liquids[i];
		// A scene with a colour of its own for its first liquid has the usual blue for the second
		bool own = color != nullptr && color[0] + color[1] + color[2] > 0.0f;
		const float* tint = own && liquid == 0 ? color : tints[( own ? liquid - 1 : liquid ) % 3];
		uint32_t red = (uint32_t)( tint[0] + ( 255.0f - tint[0] ) * speed );
		uint32_t green = (uint32_t)( tint[1] + ( 255.0f - tint[1] ) * speed );
		uint32_t blue = (uint32_t)( tint[2] + ( 255.0f - tint[2] ) * speed );
		if ( liquid == 0 && sand && particles.wetness != nullptr )
		{
			// Dark once damp, and on to darkest when soaked
			float wet = particles.wetness[i], dark = 1.0f - 0.45f * b2MinFloat( wet / 0.4f, 1.0f ) - 0.3f * b2MaxFloat( ( wet - 0.4f ) / 0.6f, 0.0f );
			red = (uint32_t)( dark * (float)red );
			green = (uint32_t)( dark * (float)green );
			blue = (uint32_t)( dark * (float)blue );
		}
		// Coarse particles show greener, which sand would not look like itself in
		if ( scale > 1.05f && liquid == 0 && sand == false )
		{
			green = b2MinInt( 255, (int)( (float)green + 60.0f * scale ) );
		}
		if ( showAsleep && particles.asleep[i] != 0 )
		{
			red = red * 2 / 5;
			green = green * 2 / 5;
			blue = blue * 2 / 5;
		}
		DrawPoint( context->draw, particles.positions[i], b2MaxFloat( 1.0f, pointSize * scale ), b2HexColor( ( red << 16 ) | ( green << 8 ) | blue ) );
	}
}

// The outlines of the liquids' surface, but for sand's
static void DrawSurface( SampleContext* context, b2FluidId fluid )
{
	b2LiquidId ids[B2_MAX_LIQUIDS];
	int count = 0;
	for ( int i = 0, all = b2Fluid_GetLiquids( fluid, ids, B2_MAX_LIQUIDS ); i < all; ++i )
	{
		if ( b2Liquid_GetDef( ids[i] ).frictionAngle == 0.0f )
		{
			ids[count++] = ids[i];
		}
	}
	if ( count == 0 )
	{
		return;
	}

	b2FluidSurfaceDef def = b2DefaultFluidSurfaceDef();
	def.origin = context->camera.center;
	def.liquids = ids;
	def.liquidCount = count;
	def.triangles = false;
	b2FluidSurface surface = b2Fluid_BuildSurface( fluid, &def );
	for ( int i = 0; i < surface.loopCount; ++i )
	{
		const b2Vec2* points = surface.points + surface.loops[i].firstPoint;
		int pointCount = surface.loops[i].pointCount;
		for ( int k = 0; k < pointCount; ++k )
		{
			b2Pos p = b2OffsetPos( def.origin, points[k] ), q = b2OffsetPos( def.origin, points[k + 1 < pointCount ? k + 1 : 0] );
			DrawLine( context->draw, p, q, b2_colorWhite );
		}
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

		// Dots are in pixels, whatever the zoom. Sand Mountain is seen from so far away that its coarse grains' would cover
		// it, so there they go by the zoom, and the finest are a pixel.
		float pointSize = m_pointSize;
		if ( m_scene->type == lab_heap )
		{
			float pixels = m_context->camera.height / ( 2.0f * m_context->camera.zoom );
			pointSize *= 0.2f * m_def->fluid.particleSpacing * pixels;
		}
		bool sand = b2Liquid_GetDef( m_scene->liquids[0] ).frictionAngle > 0.0f;
		DrawLiquid( m_context, m_fluid, m_def->fluid.particleSpacing, pointSize, m_scene->color, sand, s_showAsleep );
		if ( s_showSurface )
		{
			DrawSurface( m_context, m_fluid );
		}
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
		ImGui::Checkbox( "Show surface", &s_showSurface );

		bool changed = false;
		changed |= ImGui::SliderFloat( "Stiffness", &m_def->liquid.tuning.stiffness, 0.0f, 0.1f, "%.3f" );
		changed |= ImGui::SliderFloat( "Near", &m_def->liquid.tuning.nearStiffness, 0.0f, 0.25f, "%.3f" );
		changed |= ImGui::SliderFloat( "Tensile pressure", &m_def->liquid.tuning.tensilePressure, 0.0f, 1.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Cohesion", &m_def->liquid.cohesion, 0.0f, 0.25f, "%.3f" );
		changed |= ImGui::SliderFloat( "Adhesion", &m_def->liquid.adhesion, 0.0f, 0.5f, "%.3f" );
		changed |= ImGui::SliderFloat( "Viscosity", &m_def->liquid.viscosity, 0.0f, 20.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Thickness, m^2/s", &m_def->liquid.kinematicViscosity, 0.0f, 50.0f, "%.2f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Quad viscosity", &m_def->liquid.tuning.quadraticViscosity, 0.0f, 5.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Fast speed (0 off)", &m_def->liquid.tuning.adaptiveSpeed, 0.0f, 12.0f, "%.1f" );
		// Only some steps change sizes, so the last count that was not zero
		m_sizeChanges = p.sizeChanges > 0 ? p.sizeChanges : m_sizeChanges;
		ImGui::Text( "Size changes %d", m_sizeChanges );
		if ( ImGui::SliderInt( "Steps a size change", &m_def->fluid.adaptiveSteps, 1, 16 ) )
		{
			b2Fluid_SetAdaptiveSteps( m_fluid, m_def->fluid.adaptiveSteps );
		}
		if ( ImGui::SliderInt( "Substeps a search", &m_def->fluid.searchSubSteps, 1, 8 ) )
		{
			b2Fluid_SetSearchSubSteps( m_fluid, m_def->fluid.searchSubSteps );
		}
		changed |= ImGui::SliderFloat( "Full box", &m_def->fluid.adaptiveFullBox, 0.5f, 1.2f, "%.2f" );
		changed |= ImGui::SliderFloat( "Size tolerance", &m_def->liquid.tuning.adaptiveTolerance, 0.0f, 0.45f, "%.2f" );
		changed |= ImGui::SliderFloat( "Split/merge limit", &m_def->liquid.tuning.adaptiveLimit, 1.5f, 4.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Exchange rate /s", &m_def->liquid.tuning.adaptiveRate, 0.5f, 60.0f, "%.1f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Contact pressure", &m_def->liquid.tuning.buoyancyAssist, 0.0f, 2.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Friction", &m_def->liquid.friction, 0.0f, 0.95f, "%.2f" );
		if ( m_scene->type == lab_sand || m_scene->type == lab_heap || m_scene->type == lab_beach || m_scene->type == lab_damp || m_scene->type == lab_soak )
		{
			if ( m_scene->type == lab_soak )
			{
				changed |= ImGui::SliderFloat( "Porosity", &m_def->liquid.porosity, 0.0f, 0.6f, "%.2f" );
				changed |= ImGui::SliderAngle( "Soaked angle", &m_def->liquid.soakedFrictionAngle, 0.0f, 45.0f, "%.0f deg" );
				float speed = b2Liquid_GetSoaking( m_scene->liquids[0], m_scene->liquids[1] );
				if ( ImGui::SliderFloat( "Soak speed", &speed, 0.0f, 3.0f, "%.2f" ) )
				{
					b2Liquid_SetSoaking( m_scene->liquids[0], m_scene->liquids[1], speed );
				}
			}
			changed |= ImGui::SliderFloat( "Shear stiffness", &m_def->liquid.tuning.shearStiffness, 0.0f, 1.0f, "%.2f" );
		}
		changed |= ImGui::SliderFloat( "Added mass", &m_def->liquid.tuning.addedMass, 0.0f, 1.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Spring stiffness", &m_def->liquid.springStiffness, 0.0f, 100000.0f, "%.0f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Plasticity", &m_def->liquid.plasticity, 0.0f, 40.0f, "%.2f", ImGuiSliderFlags_Logarithmic );
		changed |= ImGui::SliderFloat( "Yield ratio", &m_def->liquid.yieldRatio, 0.0f, 0.5f, "%.3f", ImGuiSliderFlags_Logarithmic );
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
		rebuild |= ImGui::SliderFloat( "Adaptive ratio", &m_def->liquid.tuning.adaptiveRatio, 1.0f, 60.0f, "%.1f" );
		rebuild |= ImGui::SliderFloat( "Adaptive depth", &m_def->fluid.adaptiveDepth, 0.5f, 60.0f, "%.1f" );
		rebuild |= ImGui::SliderFloat( "Liquid density", &m_def->liquid.density, 0.25f, 4.0f, "%.2f" );
		// Read at each spawn, so the scene is spawned again to show it
		rebuild |= ImGui::SliderFloat( "Spawn spacing", &m_def->liquid.tuning.spawnSpacing, 0.95f, 1.25f, "%.3f" );
		if ( m_scene->type == lab_tank )
		{
			rebuild |= ImGui::SliderInt( "Crates", &m_scene->crateCount, 0, 40 );
		}
		if ( m_scene->type == lab_vat )
		{
			rebuild |= ImGui::SliderFloat( "Fall", &m_scene->tankHeight, 0.8f, 3.0f, "%.2f m" );
			rebuild |= ImGui::SliderFloat( "Honey in the tank", &m_scene->liquidHeight, 0.1f, 1.1f, "%.2f m" );
		}
		if ( m_scene->controlLabel != nullptr )
		{
			// A range over two decades, such as the ball's density, reads better on a log scale
			bool wide = m_scene->controlMin > 0.0f && m_scene->controlMax >= 100.0f * m_scene->controlMin;
			bool moved = ImGui::SliderFloat( m_scene->controlLabel, &m_scene->control, m_scene->controlMin, m_scene->controlMax, wide ? "%.3f" : "%.2f",
											 wide ? ImGuiSliderFlags_Logarithmic : 0 );

			rebuild |= moved && m_scene->controlRebuilds;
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
	static inline bool s_showSurface = false;

	LabScene* m_scene;
	LabDef* m_def;
	b2FluidId m_fluid;
	float m_pointSize = 4.0f;
	int m_sizeChanges = 0;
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
static int sampleLava = RegisterSample( "Fluid", "Lava Lamp", SampleFluid::Create<lab_lava> );
static int sampleSpace = RegisterSample( "Fluid", "Zero-G Drops", SampleFluid::Create<lab_space> );
static int samplePlunge = RegisterSample( "Fluid", "Drop Into Pool", SampleFluid::Create<lab_plunge> );
static int sampleMercury = RegisterSample( "Fluid", "Quicksilver", SampleFluid::Create<lab_mercury> );
static int sampleSlime = RegisterSample( "Fluid", "Slime Stairs", SampleFluid::Create<lab_slime> );
static int sampleJelly = RegisterSample( "Fluid", "Jelly And Dough", SampleFluid::Create<lab_jelly> );
static int sampleBasin = RegisterSample( "Fluid", "Overflowing Basin", SampleFluid::Create<lab_basin> );
static int sampleSprinkler = RegisterSample( "Fluid", "Sprinkler", SampleFluid::Create<lab_sprinkler> );
static int sampleTiles = RegisterSample( "Fluid", "Tile Floor", SampleFluid::Create<lab_tiles> );
static int sampleBlade = RegisterSample( "Fluid", "Spinning Blade", SampleFluid::Create<lab_blade> );
static int sampleSand = RegisterSample( "Fluid", "Sand Pit", SampleFluid::Create<lab_sand> );
static int sampleHeap = RegisterSample( "Fluid", "Sand Mountain", SampleFluid::Create<lab_heap> );
static int sampleVat = RegisterSample( "Fluid", "Honey Tank", SampleFluid::Create<lab_vat> );
static int sampleDamp = RegisterSample( "Fluid", "Damp Sand", SampleFluid::Create<lab_damp> );
static int sampleSoak = RegisterSample( "Fluid", "Soaking Sand", SampleFluid::Create<lab_soak> );
static int sampleBeach = RegisterSample( "Fluid", "Sand And Water", SampleFluid::Create<lab_beach> );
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
		DrawLiquid( m_context, m_fluid, m_spacing, s_pointSize, nullptr, false, false );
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

// A bucket floating upright in a pool, with a heavy slab on the inside of its floor to keep it from tipping. A click
// in the open drops an iron ball there, so the bucket can be loaded until it sinks. A click on the bucket or a ball
// drags it, as in the other samples. Not one of the test scenes.
class SampleBucket : public Sample
{
public:
	explicit SampleBucket( SampleContext* context )
		: Sample( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 0.0f, 4.0f };
			m_context->camera.zoom = 6.5f;
		}

		float wallHeight = s_depth + 4.0f;
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId ground = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		b2Polygon box = b2MakeOffsetBox( s_poolHalf + 0.5f, 0.25f, { 0.0f, -0.25f }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );
		box = b2MakeOffsetBox( 0.25f, 0.5f * wallHeight, { -s_poolHalf - 0.25f, 0.5f * wallHeight }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );
		box = b2MakeOffsetBox( 0.25f, 0.5f * wallHeight, { s_poolHalf + 0.25f, 0.5f * wallHeight }, b2Rot_identity );
		b2CreatePolygonShape( ground, &shapeDef, &box );

		// The bucket's origin is the middle of its underside
		float b = s_bottomHalf, r = s_rimHalf, h = s_height, t = s_wall;
		bodyDef.type = b2_dynamicBody;
		m_bucket = b2CreateBody( m_worldId, &bodyDef );
		shapeDef.density = s_bucketDensity;
		box = b2MakeOffsetBox( b, 0.5f * t, { 0.0f, 0.5f * t }, b2Rot_identity );
		b2CreatePolygonShape( m_bucket, &shapeDef, &box );
		for ( float side : { -1.0f, 1.0f } )
		{
			b2Vec2 points[4] = { { side * b, 0.0f }, { side * r, h }, { side * ( r - t ), h }, { side * ( b - t ), 0.0f } };
			b2Hull hull = b2ComputeHull( points, 4 );
			b2Polygon wall = b2MakePolygon( &hull, 0.0f );
			b2CreatePolygonShape( m_bucket, &shapeDef, &wall );
		}
		if ( s_ballastDensity > 0.0f )
		{
			shapeDef.density = s_ballastDensity;
			shapeDef.material.customColor = b2_colorSlateGray;
			box = b2MakeOffsetBox( b - t, 0.5f * s_ballast, { 0.0f, t + 0.5f * s_ballast }, b2Rot_identity );
			b2CreatePolygonShape( m_bucket, &shapeDef, &box );
		}

		b2FluidDef fluidDef = b2DefaultFluidDef();
		m_spacing = fluidDef.particleSpacing;
		m_fluid = b2CreateFluid( m_worldId, &fluidDef );
		b2LiquidDef liquidDef = b2DefaultLiquidDef();
		b2LiquidId water = b2CreateLiquid( m_fluid, &liquidDef );

		// Start the bucket at its own draft, where the water it displaces, 2 b d + k d^2, weighs what it does. The water
		// goes under it and to each side, so that it starts empty.
		float k = ( r - b ) / h;
		float area = b2Body_GetMass( m_bucket ) / liquidDef.density;
		float draft = b2MinFloat( ( sqrtf( b * b + k * area ) - b ) / k, 0.9f * h );
		float keel = s_depth - draft, gap = 0.5f * m_spacing;
		b2Body_SetTransform( m_bucket, { 0.0f, keel }, b2Rot_identity );
		b2Liquid_SpawnBox( water, { -s_poolHalf + gap, gap }, { s_poolHalf - gap, keel - gap }, b2Vec2_zero );
		for ( float side : { -1.0f, 1.0f } )
		{
			b2Vec2 points[4] = { { side * ( s_poolHalf - gap ), keel + gap },
								 { side * ( s_poolHalf - gap ), s_depth },
								 { side * ( b + k * draft + gap ), s_depth },
								 { side * ( b + gap ), keel + gap } };
			b2Hull hull = b2ComputeHull( points, 4 );
			b2Polygon part = b2MakePolygon( &hull, 0.0f );
			b2Liquid_SpawnPolygon( water, b2Pos_zero, b2Rot_identity, &part, b2Vec2_zero );
		}
	}

	~SampleBucket() override
	{
		b2DestroyFluid( m_fluid );
	}

	void MouseDown( b2Pos p, int button, int mod ) override
	{
		Sample::MouseDown( p, button, mod );

		// Over nothing to drag, and between the pool's walls
		if ( button == GLFW_MOUSE_BUTTON_1 && B2_IS_NULL( m_mouseJointId ) && p.y > s_ballRadius &&
			 b2AbsFloat( (float)p.x ) < s_poolHalf - s_ballRadius )
		{
			b2BodyDef bodyDef = b2DefaultBodyDef();
			bodyDef.type = b2_dynamicBody;
			bodyDef.position = p;
			b2BodyId ball = b2CreateBody( m_worldId, &bodyDef );
			b2ShapeDef shapeDef = b2DefaultShapeDef();
			shapeDef.density = s_ballDensity;
			shapeDef.material.customColor = b2_colorDimGray;
			b2Circle circle = { b2Vec2_zero, s_ballRadius };
			b2CreateCircleShape( ball, &shapeDef, &circle );
			m_ballCount += 1;
		}
	}

	void Step() override
	{
		Sample::Step();
		DrawLiquid( m_context, m_fluid, m_spacing, s_pointSize, nullptr, false, false );
	}

	bool DrawControls() override
	{
		ImGui::TextWrapped( "Click in the open to drop an iron ball, or on a body to drag it. R starts again." );
		ImGui::Text( "Balls %d", m_ballCount );

		b2Pos origin = b2Body_GetPosition( m_bucket );
		b2Rot rotation = b2Body_GetRotation( m_bucket );
		ImGui::Text( "Tilt %.1f deg", b2Rot_GetAngle( rotation ) * 180.0f / B2_PI );

		// The pool's level, read at the end of it farther from the bucket
		b2Pos surface;
		if ( b2Fluid_GetSurfaceHeight( m_fluid, { origin.x > 0.0f ? 0.5f - s_poolHalf : s_poolHalf - 0.5f, 0.0f }, &surface ) )
		{
			b2Pos left = b2Body_GetWorldPoint( m_bucket, { -s_rimHalf, s_height } );
			b2Pos right = b2Body_GetWorldPoint( m_bucket, { s_rimHalf, s_height } );
			ImGui::Text( "Lower rim above water %.2f m", b2MinFloat( (float)left.y, (float)right.y ) - (float)surface.y );
		}

		b2Vec2 inside[4] = { { s_wall - s_bottomHalf, s_wall },
							 { s_bottomHalf - s_wall, s_wall },
							 { s_rimHalf - s_wall, s_height },
							 { s_wall - s_rimHalf, s_height } };
		for ( b2Vec2& point : inside )
		{
			point = b2RotateVector( rotation, point );
		}
		b2ShapeProxy proxy = b2MakeProxy( inside, 4, 0.0f );
		b2FluidAmount held = b2Fluid_Measure( m_fluid, b2_nullLiquidId, b2MakeProxyRegion( origin, &proxy ) );
		ImGui::Text( "Water in the bucket %.2f m^2", held.area );

		// For the next ball
		ImGui::SliderFloat( "Ball radius", &s_ballRadius, 0.08f, 0.5f, "%.2f" );
		ImGui::SliderFloat( "Ball density", &s_ballDensity, 0.5f, 20.0f, "%.1f" );
		ImGui::SliderFloat( "Dot size", &s_pointSize, 1.0f, 12.0f, "%.1f" );

		// These need a new scene
		bool rebuild = ImGui::SliderFloat( "Bucket density", &s_bucketDensity, 0.2f, 2.0f, "%.2f" );
		rebuild |= ImGui::SliderFloat( "Ballast density", &s_ballastDensity, 0.0f, 8.0f, "%.1f" );
		if ( rebuild )
		{
			m_context->restart = true;
		}
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SampleBucket( context );
	}

	static constexpr float s_poolHalf = 7.0f, s_depth = 5.0f;
	static constexpr float s_bottomHalf = 1.4f, s_rimHalf = 1.7f, s_height = 3.0f, s_wall = 0.15f, s_ballast = 0.2f;
	// Iron is 7.8 times as dense as water
	static inline float s_ballRadius = 0.15f, s_ballDensity = 7.8f;
	static inline float s_bucketDensity = 0.7f, s_ballastDensity = 4.0f, s_pointSize = 4.0f;

	b2FluidId m_fluid;
	b2BodyId m_bucket;
	float m_spacing;
	int m_ballCount = 0;
};

static int sampleBucket = RegisterSample( "Fluid", "Floating Bucket", SampleBucket::Create );

// Liquid in an outline drawn by hand, over a valley with a cave in its side. A drag from the open draws the outline and
// shows where its particles would go, and letting go fills it. A drag from a crate moves it. Not one of the test scenes.
class SampleDrawPool : public Sample
{
public:
	explicit SampleDrawPool( SampleContext* context )
		: Sample( context )
	{
		if ( m_context->restart == false )
		{
			m_context->camera.center = { 0.0f, 3.5f };
			m_context->camera.zoom = 5.0f;
		}

		// The ground's height at each place, 1 m apart, and the roof over the cave
		static const float heights[] = { 6.0f, 4.2f, 2.6f, 2.2f, 0.9f, 0.4f, 0.8f, 0.5f, 1.5f, 1.1f, 1.2f, 0.7f, 1.0f, 1.9f, 6.0f };
		static const float roof[] = { 3.6f, 2.8f, 3.0f, 2.6f, 2.9f, 3.1f };
		b2BodyDef bodyDef = b2DefaultBodyDef();
		b2BodyId ground = b2CreateBody( m_worldId, &bodyDef );
		b2ShapeDef shapeDef = b2DefaultShapeDef();
		int count = ARRAY_COUNT( heights ), roofStart = count - ARRAY_COUNT( roof );
		for ( int i = 0; i + 1 < count; ++i )
		{
			float x = (float)i - 7.0f;
			AddColumn( ground, &shapeDef, x, -1.0f, -1.0f, heights[i], heights[i + 1] );
			if ( i >= roofStart )
			{
				AddColumn( ground, &shapeDef, x, roof[i - roofStart], roof[i + 1 - roofStart], 6.0f, 6.0f );
			}
		}

		bodyDef.type = b2_dynamicBody;
		shapeDef.density = 0.5f;
		b2Polygon crate = b2MakeSquare( 0.35f );
		for ( float x : { -2.6f, 0.2f } )
		{
			bodyDef.position = { x, 1.2f };
			b2CreatePolygonShape( b2CreateBody( m_worldId, &bodyDef ), &shapeDef, &crate );
		}

		b2FluidDef fluidDef = b2DefaultFluidDef();
		m_spacing = fluidDef.particleSpacing;
		m_fluid = b2CreateFluid( m_worldId, &fluidDef );
		b2LiquidDef liquidDef = b2DefaultLiquidDef();
		m_water = b2CreateLiquid( m_fluid, &liquidDef );

		// A pool to start with, drawn into the ground as a hand would. The ground and the crates keep it out.
		const b2Pos pool[] = { { -4.2f, 1.8f }, { -3.2f, 0.6f }, { -2.0f, 0.2f }, { 0.2f, 0.3f }, { 1.2f, 1.0f },
							   { 3.0f, 0.9f },	{ 5.0f, 0.5f },	 { 6.4f, 1.5f }, { 6.2f, 2.0f }, { 1.0f, 2.0f } };
		b2Liquid_SpawnOutline( m_water, pool, ARRAY_COUNT( pool ), b2Vec2_zero );
	}

	~SampleDrawPool() override
	{
		b2DestroyFluid( m_fluid );
	}

	static void AddColumn( b2BodyId ground, const b2ShapeDef* def, float x, float low1, float low2, float high1, float high2 )
	{
		b2Vec2 points[4] = { { x, low1 }, { x + 1.0f, low2 }, { x + 1.0f, high2 }, { x, high1 } };
		b2Hull hull = b2ComputeHull( points, 4 );
		b2Polygon column = b2MakePolygon( &hull, 0.0f );
		b2CreatePolygonShape( ground, def, &column );
	}

	void MouseDown( b2Pos p, int button, int mod ) override
	{
		Sample::MouseDown( p, button, mod );
		if ( button == GLFW_MOUSE_BUTTON_1 && B2_IS_NULL( m_mouseJointId ) )
		{
			m_points[0] = p;
			m_pointCount = 1;
		}
	}

	void MouseMove( b2Pos p ) override
	{
		Sample::MouseMove( p );
		if ( 0 < m_pointCount && m_pointCount < s_maxPoints && b2Length( b2SubPos( p, m_points[m_pointCount - 1] ) ) > 0.1f )
		{
			m_points[m_pointCount++] = p;
		}
	}

	void MouseUp( b2Pos p, int button ) override
	{
		Sample::MouseUp( p, button );
		if ( button == GLFW_MOUSE_BUTTON_1 && m_pointCount > 0 )
		{
			if ( b2IsValidOutline( m_points, m_pointCount ) )
			{
				b2Liquid_SpawnOutline( m_water, m_points, m_pointCount, b2Vec2_zero );
			}
			m_pointCount = 0;
		}
	}

	void Step() override
	{
		Sample::Step();
		DrawLiquid( m_context, m_fluid, m_spacing, s_pointSize, nullptr, false, false );

		bool valid = b2IsValidOutline( m_points, m_pointCount );
		if ( valid )
		{
			int count = b2Liquid_PreviewOutline( m_water, m_points, m_pointCount, m_preview, s_maxPreview );
			for ( int i = 0; i < b2MinInt( count, s_maxPreview ); ++i )
			{
				DrawPoint( m_context->draw, m_preview[i], s_pointSize, b2_colorLightSkyBlue );
			}
		}
		for ( int i = 0; i < m_pointCount; ++i )
		{
			// The line that closes it is dimmer, as it is yet to be drawn
			b2Pos next = m_points[i + 1 < m_pointCount ? i + 1 : 0];
			b2HexColor color = valid == false && m_pointCount > 2 ? b2_colorRed : i + 1 < m_pointCount ? b2_colorWhite : b2_colorGray;
			DrawLine( m_context->draw, m_points[i], next, color );
		}
	}

	bool DrawControls() override
	{
		ImGui::TextWrapped( "Drag from the open to draw a pool, and let go to fill it. While its lines cross it is red, and adds "
							"nothing. Drag a crate to move it. R starts again." );
		ImGui::Text( "Particles %d", b2Fluid_GetParticleCount( m_fluid ) );
		ImGui::SliderFloat( "Dot size", &s_pointSize, 1.0f, 12.0f, "%.1f" );
		return false;
	}

	static Sample* Create( SampleContext* context )
	{
		return new SampleDrawPool( context );
	}

	static constexpr int s_maxPoints = 500, s_maxPreview = 20000;
	static inline float s_pointSize = 4.0f;

	b2FluidId m_fluid;
	b2LiquidId m_water;
	b2Pos m_points[s_maxPoints];
	b2Pos m_preview[s_maxPreview];
	int m_pointCount = 0;
	float m_spacing;
};

static int sampleDrawPool = RegisterSample( "Fluid", "Draw A Pool", SampleDrawPool::Create );
