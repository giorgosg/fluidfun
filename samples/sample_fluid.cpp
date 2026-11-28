// SPDX-License-Identifier: MIT
#include "draw.h"
#include "sample.h"
#include "scene.h"

#include <imgui.h>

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

		b2FluidParticles particles = b2Fluid_GetParticles( m_fluid );
		int n = particles.count;
		const b2Pos* pos = particles.positions;
		const float* vx = particles.velocitiesX;
		const float* vy = particles.velocitiesY;
		const float* size = particles.sizes;
		const unsigned char* liquid = particles.liquids;
		const unsigned char* asleep = particles.asleep;

		// Liquid 0 is blue, then amber and red. Speed lightens each toward white. With Show asleep, sleeping particles
		// are drawn dark.
		static const float tints[3][3] = { { 40.0f, 110.0f, 255.0f }, { 230.0f, 170.0f, 40.0f }, { 200.0f, 40.0f, 60.0f } };
		for ( int i = 0; i < n; ++i )
		{
			float scale = size[i] / m_def->fluid.particleSpacing;
			float speed = b2MinFloat( b2Length( { vx[i], vy[i] } ) / 8.0f, 1.0f );
			const float* tint = liquid[i] == 0 && m_scene->color[0] + m_scene->color[1] + m_scene->color[2] > 0.0f ? m_scene->color : tints[liquid[i] % 3];
			uint32_t red = (uint32_t)( tint[0] + ( 255.0f - tint[0] ) * speed );
			uint32_t green = (uint32_t)( tint[1] + ( 255.0f - tint[1] ) * speed );
			uint32_t blue = (uint32_t)( tint[2] + ( 255.0f - tint[2] ) * speed );
			if ( scale > 1.05f && liquid[i] == 0 )
			{
				green = b2MinInt( 255, (int)( (float)green + 60.0f * scale ) );
			}
			if ( s_showAsleep && asleep[i] != 0 )
			{
				red = red * 2 / 5;
				green = green * 2 / 5;
				blue = blue * 2 / 5;
			}
			DrawPoint( m_context->draw, pos[i], m_pointSize * scale, b2HexColor( ( red << 16 ) | ( green << 8 ) | blue ) );
		}
	}

	bool DrawControls() override
	{
		ImGui::Text( "Particles %d", b2Fluid_GetParticleCount( m_fluid ) );
		b2FluidProfile p = b2Fluid_GetProfile( m_fluid );
		ImGui::Text( "Fluid %.2f ms", p.total );
		ImGui::Text( "prepare %.2f sort %.2f", p.prepare, p.sort );
		ImGui::Text( "density %.2f collide %.2f", p.density, p.collide );
		ImGui::Text( "sleep %.2f sizes %.2f", p.sleep, p.sizes );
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
		changed |= ImGui::SliderFloat( "Stiffness", &m_def->liquid.tuning.stiffness, 0.0f, 0.2f, "%.3f" );
		changed |= ImGui::SliderFloat( "Near", &m_def->liquid.tuning.nearStiffness, 0.0f, 0.5f, "%.3f" );
		changed |= ImGui::SliderFloat( "Tensile pressure", &m_def->liquid.tuning.tensilePressure, 0.0f, 1.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Cohesion", &m_def->liquid.cohesion, 0.0f, 0.5f, "%.3f" );
		changed |= ImGui::SliderFloat( "Adhesion", &m_def->liquid.adhesion, 0.0f, 0.5f, "%.3f" );
		changed |= ImGui::SliderFloat( "Viscosity", &m_def->liquid.viscosity, 0.0f, 20.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Quad viscosity", &m_def->liquid.tuning.quadraticViscosity, 0.0f, 5.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Fast speed (0 off)", &m_def->liquid.tuning.adaptiveSpeed, 0.0f, 12.0f, "%.1f" );
		changed |= ImGui::Checkbox( "Respect depth limit", &m_def->liquid.tuning.adaptiveDepthLimit );
		ImGui::Text( "Size changes %d", p.sizeChanges );
		changed |= ImGui::SliderFloat( "Full box", &m_def->fluid.adaptiveFullBox, 0.5f, 1.2f, "%.2f" );
		changed |= ImGui::SliderFloat( "Size tolerance", &m_def->liquid.tuning.adaptiveTolerance, 0.0f, 0.45f, "%.2f" );
		changed |= ImGui::SliderFloat( "Split/merge limit", &m_def->liquid.tuning.adaptiveLimit, 1.5f, 4.0f, "%.2f" );
		changed |= ImGui::SliderFloat( "Exchange rate /s", &m_def->liquid.tuning.adaptiveRate, 0.5f, 60.0f, "%.1f", ImGuiSliderFlags_Logarithmic );
		ImGui::Text( "Measure %.2f ms", p.measure );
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
