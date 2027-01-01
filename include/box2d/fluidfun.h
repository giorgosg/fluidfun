// SPDX-License-Identifier: MIT
#pragma once

#include "box2d.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @defgroup fluid Liquids
 * Particle liquids that run inside the world's step and push bodies and are pushed by them.
 *
 * A world has one fluid (b2CreateFluid), which holds up to B2_MAX_LIQUIDS liquids (b2CreateLiquid). A fluid starts
 * empty: fill it with the spawn calls or with emitters, and b2World_Step steps it with the bodies. Read the particles
 * back with b2Fluid_GetParticles to draw them.
 *
 * Call whatever changes the fluid between steps. During b2World_Step, as from one of its callbacks, such a call is turned
 * away with an assert and does nothing.
 * @{
 */

/**
 * @defgroup fluid_settings Settings
 * What a fluid and its liquids are made from, and the ready-made liquids.
 *
 * Use b2DefaultFluidDef, b2DefaultLiquidDef and the presets to initialize the defs, as for every Box2D def: create
 * and set calls check that they came from there. Values outside what each field allows, such as a negative viscosity
 * or a value that is not finite, are turned away with an assert and a log, and a create then returns a null id, as
 * Box2D's own creates do.
 * @{
 */

/// fluidfun's own number, the fourth in its version. The first three are those of the Box2D it is built on, which
/// b2GetVersion gives: 3.3.0.0 is the first fluidfun on Box2D 3.3.0. It goes back to 0 when they change.
#define B2_FLUIDFUN_VERSION 0

/// The most liquids one fluid can hold
#define B2_MAX_LIQUIDS 64

/// The solver's settings for one liquid. The defaults suit most liquids; change them knowing how the solver works. The manual's page
/// on tuning liquids, docs/liquids_tuning.md, says which to change for what.
typedef struct b2LiquidTuning
{
	/// Displacement per substep per unit of density error, as a fraction of the interaction radius, at a substep of
	/// 1/240 s (4 substeps at 60 Hz). Like nearStiffness, cohesion and adhesion it is scaled by the square of the
	/// substep over that, as Clavet et al. 2005 scale theirs (Eq. 3), so liquid squeezes and stands the same at any
	/// shorter substep: 8 substeps or 120 Hz no longer make it stiffer. A longer substep, under 4 substeps at 60 Hz,
	/// keeps the moves of 1/240 s, since larger ones made pool corners ring: liquid there is softer than at 4. The
	/// largest move a substep and the speed cap still act per substep, so splashes, thin films and resting bodies can still
	/// change with the substep count.
	float stiffness;
	/// The same for near density, which keeps neighbours from clumping. About 2.5 times stiffness; water's default is
	/// 0.09 against 0.035.
	float nearStiffness;
	/// Share of the pull that pressure gives below rest density, from 0, where pressure only pushes, to 1, where it
	/// pulls as hard as it pushes. At 1 the pull is the liquid's only tension, as in Clavet's double density, and it
	/// can tear the bulk into holes. Lower values need cohesion to hold the liquid together. At 0, liquid with little
	/// cohesion and adaptive sizes never settles: gaps left by merging particles do not close, so particles split and
	/// merge over and over. The default of a half closes them without tearing holes. In sand (b2LiquidDef::frictionAngle)
	/// it never pulls: it only takes from the push that near density gives, so it sets how tight the grains pack, and
	/// b2MakeSandDef has 1. At 0 coarse sand packs looser than fine.
	float tensilePressure;
	/// b2LiquidDef::damping that grows with the square of the closing speed, so it slows only fast impacts. Between two
	/// liquids it is the mean of theirs. It is per length unit, so a value tuned in metres is divided by
	/// b2GetLengthUnitsPerMeter for other units; the default of zero needs nothing.
	float impactDamping;
	/// Share of its buoyancy a body is made up to where the particles' push falls short of it. Still liquid pushes on
	/// a body with the weight of the liquid it displaces: between liquids, the weight of each layer it reaches into,
	/// as the liquids stand beside it. Particles cannot fill a gap narrower than a few of them, so a
	/// body touching a static or kinematic shape, or within three particle spacings of one, gets the missing push along
	/// the direction away from it; between two bodies moved by forces there is none. A nearly still body with liquid all the way round gets it up or down, since settled
	/// particles can otherwise hold it in place. At 1 a body lighter than the liquid lifts off the floor and rises, and
	/// a heavier one sinks and stays down. Zero turns both off.
	float buoyancyAssist;
	/// Share of the liquid within reach of a body that moves with it when the body speeds up or slows down, from 0
	/// to 1. Without it a light body takes the liquid's push alone, so one much lighter than the liquid shoots out of
	/// it. Each particle counts along its contact normal only, the motion the body pushes it with: a box turning
	/// moves the liquid at its faces and so turns as if heavier, a circle turning moves none. The body and that
	/// liquid share each change of the body's motion, which keeps momentum, and a body floating or resting at a
	/// steady speed is not affected.
	float addedMass;
	/// Spacing of the coarsest particles over the fluid's particleSpacing, which is the finest. One keeps this liquid
	/// fine everywhere. Particles are fine at the surface and coarser with depth, growing more gently away from a
	/// moving body than from anything else, and they split and merge as they move.
	/// Merges only join particles of the same liquid. Best set when the liquid is made: see b2Liquid_SetDef for a change
	/// at run time.
	///
	/// Above one in any liquid of the fluid, even one without particles, the steps take about 25% longer for all of its
	/// liquid, until the fluid is made again. That pays once a third to half of the liquid has adaptive sizes. With much
	/// less, use one in every liquid.
	float adaptiveRatio;
	/// Particles moving at this speed stay fine. They turn fine quickly and relax slowly. Zero turns this off.
	float adaptiveSpeed;
	/// A particle within this fraction of its target mass is left alone. Wider means fewer changes and sizes
	/// further from their targets.
	float adaptiveTolerance;
	/// A particle splits above this many times its target mass, and merges into its neighbours below one over it.
	float adaptiveLimit;
	/// Most mass a particle passes to its neighbours per second, as a fraction of its target. Each change of sizes
	/// moves up to this times the time since the last one, b2FluidDef::adaptiveSteps steps ago, so merges and mass
	/// sharing take several changes at small values, and one where that comes to 1 or more, which moves everything at
	/// once. The more a change may move, the coarser the liquid settles. The default of 1.5 is 0.05 a change with two
	/// steps of 1/60 s between them.
	float adaptiveRate;
	/// How far apart a spawn lays its particles, in a triangular lattice, and an emitter its rows. In units of the
	/// solver's lattice, particleSpacing / 1.125, so the default of 1.09 is 0.97 of particleSpacing. Liquid rests looser
	/// than that when nothing weighs on it, at about 1.18, and tighter under its own weight, so the value that keeps a
	/// pool's level depends on the liquid and its depth: water with adaptive sizes keeps it at 1.08 to 1.12, and with
	/// uniform sizes wants about 1.07 at 1 m deep and 1.015 at 3 m. Cohesive liquids rest tighter, so the presets set
	/// their own: oil and mercury 1.045, honey 0.99, slime 0.97. Tighter spawns rise as they settle and looser ones
	/// sink. A spawn tighter than rest holds pressure that a free blob releases at once, and can tear open a void in its
	/// middle, sooner the larger the blob. Read at each spawn, so a change applies to the next one. With adaptive sizes
	/// merge partners are found out to just past this distance, so a spawn's even lattice can coarsen.
	float spawnSpacing;
	/// How fast shear stress builds up in a liquid with a friction angle, in the units of stiffness for a whole strain.
	/// Too low, a pile sags before it holds; too high, it shakes. The default is 0.3. With 8 substeps at 60 Hz it can be 1,
	/// which takes about half the spring out of sand that something lands on.
	float shearStiffness;
} b2LiquidTuning;

/// One liquid: what it is like, then the solver's settings for it. A fluid can hold several liquids, which share its
/// particle spacing and grid but move by their own settings. Liquids do not mix: each pulls only on itself unless
/// b2Liquid_SetCohesionBetween says otherwise.
typedef struct b2LiquidDef
{
	/// Mass per unit area of the liquid at rest, to compare with b2ShapeDef::material density: a body lighter than
	/// this floats. Between liquids the lighter one takes more of each push, which makes it float.
	float density;
	/// How strongly neighbours closing on each other are slowed, in proportion to their closing speed. Between two
	/// liquids it is the mean of theirs. It takes the bounce out of a splash but does not make a liquid thick: for that
	/// use viscosity.
	float damping;
	/// How thick the liquid is: viscosity as physics has it, in length units squared per second. Neighbours drag on each
	/// other however they move, so a stream stretches and folds rather than breaking up, and shapes and bodies drag on the
	/// liquid beside them and it on them. Worked out for all the particles together, after Weiler et al. 2018, it is stable
	/// at any value. 0.1 is a thin syrup, 1 honey as b2MakeHoneyDef has it, and at 10 it creeps out of a jar in one lump.
	/// Real honey has about 0.007, in a jar: poured from a tank metres tall it would run like water, so large scenes want
	/// more. Two liquids that both have it drag on each other, by the harmonic mean of their viscosities. Zero, the default,
	/// turns it off. The liquid's step takes about twice as long with it. Use uniform particles, b2LiquidTuning::adaptiveRatio
	/// at 1: coarse ones cannot settle into place in thick liquid, which then stands up to a sixth too high.
	float viscosity;
	/// Pull between neighbours more than one spacing apart, and a push closer in, as its own term so that tension is
	/// set apart from stiffness. In the same units as stiffness. This is the pull within the liquid; the pull between
	/// two liquids is set with b2Liquid_SetCohesionBetween. The default, 0.02, is low: bodies float near their
	/// Archimedes depth, but a weightless drop does not hold together, and disturbed water takes longer to settle than
	/// at 0.04 and above.
	float cohesion;
	/// Pull of shapes on the liquid, after Akinci et al. 2013: particles between half and all of the interaction radius
	/// from a shape are drawn towards it. Each shape scales this by its own factor, b2Shape_SetLiquidAdhesion, which by
	/// default is 1 at static and kinematic bodies and 0 at bodies moved by forces. It helps a light body pressed onto
	/// the floor come back up. Zero turns it off. In the units of cohesion: at equal values a shape pulls a particle as
	/// hard as liquid at rest would in its place. The default is 0.02, equal to cohesion's, since with little cohesion
	/// more holds particles up the walls above the surface. Above about 0.12 bodies slightly heavier than the liquid
	/// stop settling, and by 0.3 thin films creep up walls.
	float adhesion;
	/// Share of a particle's sliding speed along a shape lost in each 1/240 s it touches it (a substep, with 4 at 60 Hz),
	/// from 0, free slip, to 1, no slip. Shorter substeps lose less each, so that liquid slows as much over the same time.
	/// A longer one loses this share too, as b2LiquidTuning::stiffness keeps its moves. It does not grow with how hard the
	/// particle is pressed. Values above 0.98 are not supported: near no slip, liquid with springs around a moving body can
	/// gain energy and throw the body about.
	float friction;
	/// The angle of internal friction, in radians, which makes the liquid sand: it holds a slope up to about this steep and
	/// carries bodies heavier than itself, and flows once pushed past that. Zero, the default, is a liquid. Dry sand is
	/// about 0.6 (35 degrees). Dry sand has no pull between its particles, so b2MakeSandDef has cohesion and adhesion at
	/// zero. With cohesion it is damp sand: the pull presses the grains together, and friction then holds them with no
	/// weight on them, so it stands as a wall and breaks in lumps. 0.1 suits the default particleSpacing. The strength goes
	/// with the spacing squared, so finer sand is weaker. From about 0.15 it can keep shaking at 4 substeps.
	/// With a friction angle, friction is Coulomb's coefficient against shapes: the
	/// sand slides along a shape once pushed sideways harder than friction times what presses it on.
	float frictionAngle;
	/// How much liquid a particle of sand can take in, as a share of its own area, from 0 to 1. Real sand is about 0.4. Zero,
	/// the default, takes none in. b2Liquid_SetSoaking says which liquids soak into it. Only for liquids with a frictionAngle.
	///
	/// With porosity, cohesion is that of sand which is as damp as it can hold, 0.4 of the way to full: dry sand has none, and
	/// it goes again as the sand fills up. So dry sand firms up when wetted, and damp sand slumps when soaked.
	float porosity;
	/// The angle of internal friction of sand with porosity when it is soaked, in radians. From damp to soaked the sand goes
	/// from frictionAngle to this. Lower, soaked sand slumps flatter, and at zero it runs like a liquid. b2MakeSandDef
	/// has 15 degrees.
	float soakedFrictionAngle;
	/// How full new particles of sand with porosity are, from 0, dry, to 1, soaked. Damp sand, which holds best, is 0.4. The
	/// default is 0. They weigh as if the first liquid that soaks into the sand had wetted them, so call b2Liquid_SetSoaking
	/// before spawning wet sand.
	float wetness;
	/// Scale on the world's gravity for this liquid. Zero makes it weightless.
	float gravityScale;
	/// Springs between neighbouring particles, which make the liquid elastic, after Clavet et al. 2005. Stiffness per
	/// unit mass in 1/s^2, so the square of the angular frequency of a spring holding one particle; zero turns springs
	/// off. A spring forms between two particles of this liquid closer than the interaction radius, at their distance
	/// then, while each takes part in fewer than 16 springs, and is written so that it acts the same whatever the
	/// substep count. Each spring is one for the pair, with one rest length, pulling both ends alike. It weakens as its
	/// rest length grows towards the interaction radius, and goes once it gets there.
	float springStiffness;
	/// How fast a spring's rest length follows its length once stretched or squeezed past the yield ratio, per second.
	/// Zero keeps every spring's rest length; with formSpringsAfterSpawn off that makes an elastic solid, which pulls
	/// back to its spawn shape. Higher values let the liquid flow and keep its new shape, as dough or clay does.
	float plasticity;
	/// Stretch or squeeze a spring takes, as a share of its rest length, before plasticity changes its rest length
	float yieldRatio;
	/// Whether springs form for as long as the liquid lives, between any two of its particles that come within the
	/// interaction radius, at their distance then. With it on, a liquid keeps any change of shape that lasts long
	/// enough for new springs to form, even with no plasticity, and heals where it was torn or cut. Without, a particle
	/// forms springs only in the substep it is first moved in, to every neighbour of its liquid, and those neighbours
	/// take springs only from particles new themselves: a body made of springs at its spawn, which a spawn touching it,
	/// or the parts a particle splits into, join where they are. With no plasticity it then always pulls back to its
	/// spawn shape, and a spring that goes is gone for good.
	bool formSpringsAfterSpawn;

	/// What this liquid is, as category bits, and what it collides with, as mask bits, as b2Filter has for shapes. A
	/// shape and a liquid collide when each one's mask includes the other's category. A shape the liquid does not
	/// collide with is not there for it: no push either way, no friction or adhesion, and the body does not count as in
	/// this liquid. Two liquids push on each other by the same rule; two that do not collide pass through each other
	/// and share the space freely, with no pressure, damping, viscosity or cohesion between them. A liquid always pushes on
	/// itself, whatever its own bits say. Liquids have no group index, so b2Filter::groupIndex has no part here.
	/// The defaults are b2DefaultFilter's, category 1 and every mask bit, so everything collides with everything.
	/// Sensor shapes count the liquids they would collide with by the same rule. A change takes effect at the next
	/// step.
	uint64_t categoryBits;

	/// The categories this liquid collides with. See categoryBits.
	uint64_t maskBits;

	/// The solver's settings, for those who need them
	b2LiquidTuning tuning;

	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2LiquidDef;

/// Settings every liquid in a fluid shares
typedef struct b2FluidDef
{
	/// How far apart particles of water-like liquid rest, away from the weight of deep liquid. The interaction radius
	/// is 1.78 times this. A liquid with much more cohesion than the default rests closer. Like every length and speed
	/// here, it is in Box2D's length units: the defaults (0.08 m here, 12 m for adaptiveDepth) are scaled by
	/// b2GetLengthUnitsPerMeter when b2DefaultFluidDef is called, as Box2D's own defaults are.
	float particleSpacing;
	/// How far from anything that is not liquid particles reach the coarsest size, in length units. Air, walls
	/// and bodies all count, so liquid is fine around each of them. Other liquids do not count. Must be above zero.
	float adaptiveDepth;
	/// How full a box has to be, compared with liquid at rest, to count as full
	float adaptiveFullBox;
	/// Steps from one change of the particles' sizes to the next, 2 by default. The first step of each round measures
	/// how deep every particle is, and the one half a round later changes sizes by it, so with 2 each step does one of
	/// the two and they cost about the same. With several short steps a frame, make it larger: 8 with four steps of
	/// 1/240 s a frame changes sizes as often as 2 at 60 Hz, and each frame does one of the two. At 1 every step does
	/// both. Longer rounds of steps that are not shorter move more mass at each change, so the liquid settles coarser:
	/// lower b2LiquidTuning::adaptiveRate as much to keep it as fine.
	int adaptiveSteps;
	/// Substeps from one sort of the particles and search for their neighbours to the next, within a step: 4 by default,
	/// which with 4 substeps is once a step. The substeps between go by the neighbours found, which take in those that will
	/// come within reach at the speeds they have, so little is missed: liquid that hits a sleeping pool may wake it a few
	/// substeps late. At 1 every substep searches, which takes about a quarter more time. The first substep of a step
	/// always searches, so with 1 substep a step this changes nothing. Nor does it with springs, sand or thick liquid
	/// (b2LiquidDef::viscosity), where every substep searches.
	int searchSubSteps;
	/// How many particles the fluid makes room for at the start, over all its liquids. When a spawn, an emitter or a
	/// particle splitting needs more, the fluid doubles its room, up to maxCapacity. Growing happens only between steps
	/// and does not change how the liquid moves. The default of 4096 is about 2 MB, and a scene with more grows into
	/// it once.
	int capacity;
	/// The most particles the fluid will grow to hold. Each particle of room takes 288 bytes with uniform sizes, 318
	/// once some liquid has adaptive sizes, as the default liquid does, and 326 once one also has adaptiveSpeed;
	/// springs add 28 to 44, sand 32, and a build for large worlds 32 more. Springs themselves take 12 bytes each, and 24 more
	/// for the scratch steps work them out in, which is kept, so about 220 bytes for each particle of jelly, which has
	/// about 6. So the default of 1,000,000 is up to 0.33 GB, or 0.37 GB with springs and about 0.6 GB full of jelly.
	/// While it doubles it briefly holds the old arrays as well. A capacity above this is kept as the most. The fluid
	/// allocates through Box2D, so b2SetAllocator and b2GetByteCount include it. Its scratch within a step comes from
	/// the world's arena (b2Capacity::arenaByteCount): about 16 bytes a particle while spawned liquid settles, plus
	/// about 5 (6 for large worlds) with liquid outside the bulk its grid covers, or up to 64 KB with liquid in parts
	/// far apart. The arena keeps the room it grew to until the world is destroyed, also after the fluid is.
	int maxCapacity;
	/// Let still liquid fall asleep, as bodies do: a particle slower than 3 cm/s for half a second holds still and
	/// costs much less until something wakes it. Bodies in liquid that is asleep around them may sleep too. It also
	/// needs the world's sleep, b2World_EnableSleep. On by default. A change of settings or of gravity wakes all the
	/// fluid's liquid, wherever it is: see b2Liquid_SetDef.
	bool enableSleep;

	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2FluidDef;

/// Timing of the last step in milliseconds. Total is the fluid's whole step: prepare, the substeps, of which sort,
/// density and collide are the parts, sleep, and the end of the step, of which sizes is the larger part. The world's
/// b2Profile has the same times, for the samples' Profile view.
typedef struct b2FluidProfile
{
	/// Before the substeps: coarsening spawns, emitters and gathering the shapes near the liquid
	float prepare;
	/// Putting the particles in grid order
	float sort;
	/// Density relaxation and damping, which share a pass, and the viscosity of thick liquid
	float density;
	/// Collision with shapes and the velocity update
	float collide;
	/// The sleep passes, taken out of the parts above: the shell, spring groups, counting the asleep and waking the
	/// bodies the liquid reached. The checks other passes make for each asleep particle stay in those passes.
	float sleep;
	/// Measuring the liquid and changing sizes, in the last substep and after it. Zero in the steps that do neither
	/// (b2FluidDef::adaptiveSteps)
	float sizes;
	/// Part of sizes spent measuring depth and flow
	float measure;
	/// The fluid's whole step
	float total;
	/// Splits, merges and mass shares at the end of the last step, zero if it did not change sizes
	int sizeChanges;
} b2FluidProfile;

/// A fluid's default settings: particles 0.08 m apart, and sleep on
B2_API b2FluidDef b2DefaultFluidDef( void );

/// Water, which the other liquids below start from
B2_API b2LiquidDef b2DefaultLiquidDef( void );
/// Lighter than water, so it floats on it
B2_API b2LiquidDef b2MakeOilDef( void );
/// Heavier than water, thick and slow: it pours as one thread, folds where it lands and then levels out slowly. Set
/// b2LiquidDef::viscosity for a thicker or thinner one. Uniform sizes, so a large pool of it costs more than one of
/// water.
B2_API b2LiquidDef b2MakeHoneyDef( void );
/// 13.6 times as dense as water, and it beads up
B2_API b2LiquidDef b2MakeMercuryDef( void );
/// Thick, sticky and slow
B2_API b2LiquidDef b2MakeSlimeDef( void );
/// Springs back to the shape it was spawned in. Uniform sizes, since particles that split would form springs anew
B2_API b2LiquidDef b2MakeJellyDef( void );
/// Gives way when pushed and keeps its new shape
B2_API b2LiquidDef b2MakeDoughDef( void );
/// Dry sand: it piles up, carries bodies heavier than itself and flows when tipped. Set cohesion to 0.1 for damp sand. See
/// b2LiquidDef::frictionAngle.
B2_API b2LiquidDef b2MakeSandDef( void );

/**@}*/

/**
 * @defgroup fluid_world Fluid
 * Giving a world its fluid, and the settings that can change after.
 * @{
 */

/// Give a world its fluid, which holds all of its liquids. A world has at most one, and b2World_Step steps it with
/// the bodies. Returns b2_nullFluidId if the world already has one. Call between steps.
///
/// Box2D's recording and snapshots cover the fluid: every call below that changes it is recorded, a snapshot holds
/// the liquid as it is, and a replay reproduces it frame by frame. Queries and events are not recorded, as Box2D
/// records none of its own; a replay gives them again from the state.
B2_API b2FluidId b2CreateFluid( b2WorldId worldId, const b2FluidDef* def );

/// The world's fluid, or b2_nullFluidId if it has none: for a world loaded from a snapshot or stood up by a replay.
/// b2Fluid_GetLiquids and b2Fluid_GetEmitters then give what is in it.
B2_API b2FluidId b2World_GetFluid( b2WorldId worldId );

/// Remove a world's fluid and every particle in it. Destroying the world does this too. Call between steps.
B2_API void b2DestroyFluid( b2FluidId fluidId );

/// Whether the id names a fluid that still exists
B2_API bool b2Fluid_IsValid( b2FluidId fluidId );

/// Change b2FluidDef::adaptiveDepth from the next step on. The spacing and the starting capacity cannot change after
/// the fluid is made, since every particle and the solver's lengths are made from them. A new value wakes all the
/// fluid's liquid, as b2Liquid_SetDef does.
B2_API void b2Fluid_SetAdaptiveDepth( b2FluidId fluidId, float adaptiveDepth );

/// The fluid's b2FluidDef::adaptiveDepth
B2_API float b2Fluid_GetAdaptiveDepth( b2FluidId fluidId );

/// Change b2FluidDef::adaptiveFullBox from the next step on. A new value wakes all the fluid's liquid, as
/// b2Liquid_SetDef does.
B2_API void b2Fluid_SetAdaptiveFullBox( b2FluidId fluidId, float adaptiveFullBox );

/// The fluid's b2FluidDef::adaptiveFullBox
B2_API float b2Fluid_GetAdaptiveFullBox( b2FluidId fluidId );

/// Change b2FluidDef::adaptiveSteps, 1 or more, from the next step on
B2_API void b2Fluid_SetAdaptiveSteps( b2FluidId fluidId, int adaptiveSteps );

/// The fluid's b2FluidDef::adaptiveSteps
B2_API int b2Fluid_GetAdaptiveSteps( b2FluidId fluidId );

/// Change b2FluidDef::searchSubSteps, 1 or more, from the next step on
B2_API void b2Fluid_SetSearchSubSteps( b2FluidId fluidId, int searchSubSteps );

/// The fluid's b2FluidDef::searchSubSteps
B2_API int b2Fluid_GetSearchSubSteps( b2FluidId fluidId );

/// Whether still liquid may fall asleep, b2FluidDef::enableSleep. Turning it off wakes every particle. Particles sleep
/// only while the world's sleep is on as well.
B2_API void b2Fluid_EnableSleep( b2FluidId fluidId, bool flag );

/// Whether still liquid may fall asleep
B2_API bool b2Fluid_IsSleepEnabled( b2FluidId fluidId );

/// The most particles the fluid will grow to hold. It cannot go below the room the fluid already has, and a value
/// below that keeps that room as the most.
B2_API void b2Fluid_SetMaxCapacity( b2FluidId fluidId, int maxCapacity );

/// The most particles the fluid will grow to hold
B2_API int b2Fluid_GetMaxCapacity( b2FluidId fluidId );

/// The spacing the fluid was made with, b2FluidDef::particleSpacing
B2_API float b2Fluid_GetParticleSpacing( b2FluidId fluidId );

/// How many particles the fluid has room for now. It starts at b2FluidDef::capacity and doubles as needed, up to
/// b2FluidDef::maxCapacity.
B2_API int b2Fluid_GetCapacity( b2FluidId fluidId );

/// Timing of the last step
B2_API b2FluidProfile b2Fluid_GetProfile( b2FluidId fluidId );

/**@}*/

/**
 * @defgroup fluid_liquid Liquid
 * Adding liquids to a fluid and changing them.
 * @{
 */

/// Add a liquid to a fluid, which starts with none. Returns b2_nullLiquidId if the fluid already holds
/// B2_MAX_LIQUIDS. Call between steps.
///
/// This wakes every particle of every liquid in the world, however far away, so in a large world that is mostly asleep
/// the next steps can take many times as long. Create all the liquids at the start there, also those needed only later:
/// one without particles costs next to nothing, and spawning into it wakes only the liquid near the new particles. The
/// exceptions are the second liquid, and the first with adaptive sizes, which slow all the liquid in the fluid: see
/// b2LiquidTuning::adaptiveRatio.
B2_API b2LiquidId b2CreateLiquid( b2FluidId fluidId, const b2LiquidDef* def );

/// Remove a liquid and every particle of it. Call between steps.
///
/// This wakes every particle of every liquid in the world, as b2CreateLiquid does, also if the liquid had none. In a
/// large world keep the liquid and take out its particles with b2Fluid_Remove, which wakes only the liquid near them.
B2_API void b2DestroyLiquid( b2LiquidId liquidId );

/// Whether the id names a liquid that still exists
B2_API bool b2Liquid_IsValid( b2LiquidId liquidId );

/// Change a liquid's settings between steps. A change of adaptiveRatio regrades liquid that is already there, all at
/// once, and a settled pool bounces for many seconds. Set to one, particles over adaptiveLimit times the finest mass
/// split into finer ones and the rest keep their sizes. Once any liquid has had adaptive sizes, the fluid steps with
/// the slower passes that read each particle's size until it is made again. For a clean change, make the liquid again.
///
/// Setting springStiffness to zero drops the liquid's springs in the next step. Raised from zero, its particles form
/// springs in the next step as after a spawn, so jelly takes the shape it has then as its rest shape.
///
/// Every call wakes every particle of every liquid in the world, as b2CreateLiquid does, also with the same settings.
/// While it is called every step, as to fade a density, no liquid in the world sleeps. Still liquid falls asleep again
/// half a second or more after the last call.
B2_API void b2Liquid_SetDef( b2LiquidId liquidId, const b2LiquidDef* def );

/// A liquid's settings as they are now
B2_API b2LiquidDef b2Liquid_GetDef( b2LiquidId liquidId );

/// The number b2FluidParticles::liquids gives for particles of this liquid
B2_API int b2Liquid_GetIndex( b2LiquidId liquidId );

/// How many liquids the fluid holds
B2_API int b2Fluid_GetLiquidCount( b2FluidId fluidId );

/// Get the ids of the fluid's liquids, up to the provided capacity: the same ids their creation returned, or ids for
/// this world if it came from a snapshot. B2_MAX_LIQUIDS is always room enough. A destroyed liquid leaves a gap in the
/// numbers b2FluidParticles::liquids uses, so an id's place in this array is not its number: ask b2Liquid_GetIndex.
/// @returns the number of liquid ids stored in the user array
B2_API int b2Fluid_GetLiquids( b2FluidId fluidId, b2LiquidId* liquidArray, int capacity );

/// Pull between particles of two different liquids of one fluid, in the units of b2LiquidDef::cohesion. It starts
/// at zero, so liquids keep apart; a value near their own cohesion lets them cling to each other. A new value wakes all
/// the fluid's liquid, as b2Liquid_SetDef does; the same value again wakes none.
B2_API void b2Liquid_SetCohesionBetween( b2LiquidId liquidA, b2LiquidId liquidB, float cohesion );

/// Pull between particles of two liquids of one fluid, as b2Liquid_SetCohesionBetween last set it, in either order.
/// A liquid with itself gives its own b2LiquidDef::cohesion. A new liquid starts at zero with every other.
B2_API float b2Liquid_GetCohesionBetween( b2LiquidId liquidA, b2LiquidId liquidB );

/// Lets a liquid soak into sand with b2LiquidDef::porosity, at a speed: how fast it sinks through the sand, in length units
/// per second. It spreads sideways and up at about the same rate over a particle's width. It starts at zero, which keeps the
/// liquid out. 1 m/s suits water: real sand is far slower, too slow to see.
///
/// A particle of the liquid beside sand with room gives itself up to it, and is removed once it is all gone. A grain keeps
/// what it can hold, 0.4 of its room, and passes on the rest, mostly down, at the fastest of the speeds of the liquids that
/// soak into its sand. It gets heavier by what it took in. The liquid does not come out again. A grain has one wetness, whatever
/// it took in. The two have to collide (b2LiquidDef::categoryBits), and sand does not soak into sand. A new speed wakes all
/// the fluid's liquid, as b2Liquid_SetDef does; the same speed again wakes none.
B2_API void b2Liquid_SetSoaking( b2LiquidId sandId, b2LiquidId liquidId, float speed );

/// How fast a liquid soaks into sand, as b2Liquid_SetSoaking last set it
B2_API float b2Liquid_GetSoaking( b2LiquidId sandId, b2LiquidId liquidId );

/**@}*/

/**
 * @defgroup fluid_spawn Spawning
 * Spawning fills a shape with new particles of a liquid, all moving at the given velocity, and returns how many it
 * added; b2Liquid_SpawnParticles instead puts particles just where you say. In a shape, particles go on a triangular
 * lattice 0.97 particleSpacing apart, a little tighter than liquid at rest, so a pool settles to about the depth it was
 * spawned at. Lattice points inside a shape the liquid collides with, or within half a particleSpacing of one, are left
 * out, so a spawn over a body fills round it; sensors, and shapes the liquid's filter leaves out
 * (b2LiquidDef::categoryBits), do not count, and of a chain segment only its front side does. A spawn does not look at
 * liquid already there: particles put inside other liquid are pushed out hard on the next step, so keeping them clear
 * of it is the caller's business. When the fluid is full it grows (b2FluidDef::capacity); at b2FluidDef::maxCapacity a
 * spawn stops short, and b2Fluid_GetParticleCount then equals it. A spawn that adds nothing wakes nothing. Call between
 * steps.
 *
 * A box needs its lower corner below and left of its upper one, and a radius cannot be negative. Such input, or any that
 * is not finite, is refused as invalid by the spawns and their previews, which add nothing and return zero. So is an
 * outline whose lines cross.
 *
 * With adaptive sizes (b2LiquidTuning::adaptiveRatio) the particles a spawn fills a shape with start at the finest size
 * and take the sizes their depth asks for at the start of the next step, before they first move: sizes change pass
 * after pass with nothing moving until they stop, then the particles that merged settle into place under the solver
 * while the rest of the spawn, other liquid and bodies are held where they are. A step of no time, as while paused,
 * leaves the spawn waiting. Settling costs about one substep on one thread for each of up to 64 iterations, once, in the
 * step after the spawn: a pool 10 m wide took 35 ms when 2 m deep and 190 ms when 20 m deep. Emitted particles start fine
 * and coarsen as they move, since they enter at the surface.
 *
 * Each spawn into a shape has a preview, for an editor to show what it would add. It takes the shape as the spawn does,
 * writes where the particles would go to positionArray, in the order they would be added, and returns how many there
 * would be. That can be more than capacity, and only the first capacity positions are then written; NULL and 0 ask for
 * the number alone. A spawn made next, with nothing changed between, adds exactly those particles: round the same
 * shapes, and stopping short at the same b2FluidDef::maxCapacity. Like the spawn, a preview does not look at liquid
 * already there. It changes nothing: no liquid wakes, the fluid does not grow, and it is not recorded. Call between
 * steps. It takes about as long as the spawn call itself, near 0.1 ms for each thousand particles.
 *
 * The number times 0.866 particleSpacing^2 is the area the liquid fills at rest, as b2FluidAmount counts it. With
 * adaptive sizes a preview shows the finest size, as the spawn starts; the next step merges many of those particles into
 * fewer, larger ones, and keeps that area.
 * @{
 */

/// Fill a box between two corners with liquid, and return how many particles it added. The lattice is centred on the box and keeps the points inside it, edges included.
B2_API int b2Liquid_SpawnBox( b2LiquidId liquidId, b2Pos lowerBound, b2Pos upperBound, b2Vec2 velocity );

/// Fill a circle with liquid, and return how many particles it added
B2_API int b2Liquid_SpawnCircle( b2LiquidId liquidId, b2Pos center, float radius, b2Vec2 velocity );

/// Fill a capsule, the points within radius of the segment between two centres, and return how many particles it added
B2_API int b2Liquid_SpawnCapsule( b2LiquidId liquidId, b2Pos center1, b2Pos center2, float radius, b2Vec2 velocity );

/// Fill a convex polygon, as Box2D makes them, placed at origin with this rotation. Its radius rounds it. Returns how
/// many particles it added.
B2_API int b2Liquid_SpawnPolygon( b2LiquidId liquidId, b2Pos origin, b2Rot rotation, const b2Polygon* polygon, b2Vec2 velocity );

/// The most corners an outline can have
#define B2_MAX_OUTLINE_POINTS 16384

/// Fill an outline with liquid as one even fill, such as a pool drawn to fit a valley or a cave, and return how many
/// particles it added. The outline is closed and may have corners that go in. The lattice is centred on its bounds and
/// keeps the points inside it, edges included. It is the same whichever corner comes first and whether they go clockwise
/// or not.
///
/// The outline has to be valid, as b2IsValidOutline tells.
/// @param liquidId The liquid to add
/// @param points The corners in order, in world coordinates. The last joins the first.
/// @param count How many corners, from 3 to B2_MAX_OUTLINE_POINTS
/// @param velocity The velocity of the particles
B2_API int b2Liquid_SpawnOutline( b2LiquidId liquidId, const b2Pos* points, int count, b2Vec2 velocity );

/// Whether b2Liquid_SpawnOutline and its preview take this outline, for one still being drawn: they refuse any other as
/// invalid. It needs 3 to B2_MAX_OUTLINE_POINTS finite corners, some width and height, and lines that do not cross. Lines
/// may touch and run along each other, and a corner may come twice, so an outline can go in along a line, round an island
/// the other way, and back out along the same line to leave the island dry. Checking takes 0.4 ms for 500 corners and
/// grows as their square. The spawn and the preview check too.
B2_API bool b2IsValidOutline( const b2Pos* points, int count );

/// Where b2Liquid_SpawnBox would put particles, changing nothing
/// @param liquidId The liquid that would be spawned
/// @param lowerBound The box's lower corner
/// @param upperBound The box's upper corner
/// @param positionArray Gets the first capacity positions, or NULL to only count them
/// @param capacity How many positions the array has room for
/// @returns how many particles the spawn would add, which can be more than capacity
B2_API int b2Liquid_PreviewBox( b2LiquidId liquidId, b2Pos lowerBound, b2Pos upperBound, b2Pos* positionArray, int capacity );

/// Where b2Liquid_SpawnCircle would put particles, as b2Liquid_PreviewBox gives them
B2_API int b2Liquid_PreviewCircle( b2LiquidId liquidId, b2Pos center, float radius, b2Pos* positionArray, int capacity );

/// Where b2Liquid_SpawnCapsule would put particles, as b2Liquid_PreviewBox gives them
B2_API int b2Liquid_PreviewCapsule( b2LiquidId liquidId, b2Pos center1, b2Pos center2, float radius, b2Pos* positionArray, int capacity );

/// Where b2Liquid_SpawnPolygon would put particles, as b2Liquid_PreviewBox gives them
B2_API int b2Liquid_PreviewPolygon( b2LiquidId liquidId, b2Pos origin, b2Rot rotation, const b2Polygon* polygon, b2Pos* positionArray, int capacity );

/// Where b2Liquid_SpawnOutline would put particles, as b2Liquid_PreviewBox gives them
B2_API int b2Liquid_PreviewOutline( b2LiquidId liquidId, const b2Pos* points, int count, b2Pos* positionArray, int capacity );

/// A spring between two particles of an elastic liquid (b2LiquidDef::springStiffness). There is one for each pair it
/// joins.
typedef struct b2FluidSpring
{
	/// The particle at one end, by its id (b2FluidParticles::ids)
	int idA;
	/// The particle at the other end. Which end comes first means nothing.
	int idB;
	/// The length the spring pulls its ends back to, in length units
	float restLength;
} b2FluidSpring;

/// Particles to add with b2Liquid_SpawnParticles. The arrays are laid out as b2Fluid_GetParticles and b2Fluid_GetSprings
/// give them, under the same names. Only positions is needed. Make one with b2DefaultParticleSpawnDef.
typedef struct b2ParticleSpawnDef
{
	/// How many particles, zero or more, and entries in each array below but springs
	int count;
	/// World positions
	const b2Pos* positions;
	/// Velocities along x, or null for zero
	const float* velocitiesX;
	/// Velocities along y, or null for zero
	const float* velocitiesY;
	/// The spacing of each particle, as b2FluidParticles::sizes, or null for b2FluidDef::particleSpacing. With adaptive
	/// sizes it is from half particleSpacing, what is left of a particle merging away, to b2LiquidTuning::adaptiveRatio
	/// times it; with uniform sizes only particleSpacing. Both limits allow 0.01% for rounding. A liquid whose
	/// adaptiveRatio was lowered may hold particles over its limit.
	const float* sizes;
	/// The ids the particles had when they were read, which springs names them by, or null for fresh liquid. They need
	/// only differ from each other; the new particles get ids of their own.
	///
	/// With ids, the particles have the given springs and no others, so in a liquid with
	/// b2LiquidDef::formSpringsAfterSpawn off, such as jelly, those with no spring left stay loose, and one that was cut
	/// stays cut. Without, they form springs in their first substep, as after any spawn, and jelly takes the shape it is
	/// given as its rest shape. With formSpringsAfterSpawn on, they go on to form new springs either way.
	const int* ids;
	/// Whether each particle has formed its springs, as b2FluidParticles::springsFormed, or null if all have when there
	/// are ids and none has when there are not. Pass it on with ids: without it, jelly read before its first step has no
	/// springs and forms none.
	const bool* springsFormed;
	/// The shear stress each particle holds, as b2FluidParticles::shearStresses, or null for none. Without it settled
	/// sand slips a little until it holds itself again. Liquids that are not sand leave it out.
	const b2Vec2* shearStresses;
	/// How wet each particle is, as b2FluidParticles::wetness, or null for b2LiquidDef::wetness in sand with porosity and
	/// zero in other liquids
	const float* wetness;
	/// How many springs, zero or more. Springs need ids.
	int springCount;
	/// The springs, or null with a springCount of zero. The whole of b2FluidSprings::springs will do for a part of the
	/// particles or for one liquid of several: a spring is made only if both its ends are among ids, and the others are
	/// left out. None is made in a liquid with no springStiffness.
	const b2FluidSpring* springs;

	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2ParticleSpawnDef;

/// No particles
B2_API b2ParticleSpawnDef b2DefaultParticleSpawnDef( void );

/// Add particles exactly where given, such as liquid read with b2Fluid_GetParticles and b2Fluid_GetSprings and kept, and
/// return how many it added: the first ones, in the order given, when b2FluidDef::maxCapacity leaves no room for all.
/// Springs to those left out are not made. The arrays may be the ones this same fluid gave, which are no longer good
/// after the call. Those hold the particles of every liquid, so with several liquids pick out each one's by
/// b2FluidParticles::liquids, and give each call all the springs.
///
/// No particle is left out inside a shape or other liquid, though the liquid is pushed out of both in the next step.
/// They keep their sizes, which the start of the next step does not change or settle as it does those of the other
/// spawns, not even with such a spawn in the same liquid before that step. From then on they are sized like any liquid.
/// So liquid with adaptive sizes is best read after a step: read before its first one, it still has the finest size
/// throughout, and comes back that way. They start awake and with new ids.
///
/// Settled sand stays settled with its shear stresses.
///
/// Elastic liquid carries on with its springs, still pulling back to the shape it had before. In a liquid with
/// formSpringsAfterSpawn off, particles that have formed their springs join no others that have, not even the rest of a
/// body they were part of, but fresh liquid touching them joins them, as it would have before. b2World_GetSnapshot
/// keeps all of a liquid, its sleep and ids too, but only for a whole world.
///
/// Refused, adding nothing: a negative count or springCount, positions of null with a count above zero, springs of null
/// with a springCount above zero, springs without ids, values that are not finite, sizes the liquid's particles cannot
/// have, two particles with one id, a rest length below zero, a spring from a particle to itself, two springs for one
/// pair, and more than 16 springs at one particle. Springs read from a fluid are never refused. A rest length has no
/// upper limit: a spring at rest at or past the interaction radius does not pull, and goes in the next step, as in any
/// liquid.
B2_API int b2Liquid_SpawnParticles( b2LiquidId liquidId, const b2ParticleSpawnDef* def );

/**@}*/

/**
 * @defgroup fluid_region Regions
 * Parts of the world to remove, push or measure liquid in.
 * @{
 */

/// What a region is
typedef enum b2FluidRegionType
{
	/// An axis-aligned box between two corners
	b2_boxRegion,
	/// The outline of a Box2D shape where it is now
	b2_shapeRegion,
	/// A shape proxy placed at an origin, as b2World_OverlapShape takes one
	b2_proxyRegion,
} b2FluidRegionType;

/// A part of the world to remove, push or measure liquid in: the particles whose centres are inside it, edges included. Make
/// one with b2MakeBoxRegion, b2MakeShapeRegion or b2MakeProxyRegion. A region is only a place: its shape's filter, or
/// the liquids' filters, play no part.
typedef struct b2FluidRegion
{
	/// Which of the fields below are used
	b2FluidRegionType type;
	/// b2_boxRegion: the lower left corner
	b2Pos lowerBound;
	/// b2_boxRegion: the upper right corner
	b2Pos upperBound;
	/// b2_shapeRegion: a circle, capsule or polygon, which may be a sensor. Segments and chains have no inside, so a
	/// region of one holds nothing.
	b2ShapeId shapeId;
	/// b2_proxyRegion: where the proxy is placed
	b2Pos origin;
	/// b2_proxyRegion: the proxy, its points relative to the origin. One point with a radius is a circle, two a
	/// capsule, and more the rounded convex hull of the points, so a rotated box or any convex polygon. Points that
	/// all lie on a line are taken as the capsule between the two furthest apart.
	b2ShapeProxy proxy;
} b2FluidRegion;

/// The box between two corners
B2_API b2FluidRegion b2MakeBoxRegion( b2Pos lowerBound, b2Pos upperBound );

/// A shape's outline, wherever it is when the region is used: a drain or a fan can be a sensor shape on a body
B2_API b2FluidRegion b2MakeShapeRegion( b2ShapeId shapeId );

/// A shape proxy placed at an origin, such as b2MakeProxy or b2MakeOffsetProxy give. Near the origin of the world, pass
/// b2Pos_zero and world points.
B2_API b2FluidRegion b2MakeProxyRegion( b2Pos origin, const b2ShapeProxy* proxy );

/**@}*/

/// An amount of liquid
typedef struct b2FluidAmount
{
	/// Particles
	int count;
	/// The area they fill at rest, 0.866 s^2 for a particle of size s, in length units squared
	float area;
	/// That area times each particle's liquid's density
	float mass;
} b2FluidAmount;

/**
 * @defgroup fluid_push Removing and Pushing
 * Removing liquid and changing its velocity, from code rather than by bodies.
 *
 * b2Fluid_AddVelocity and b2Fluid_BlendVelocity change the velocity of the particles inside a region, of one liquid,
 * or of every liquid if liquidId is null, and return how many they changed. They act once, between steps, and the
 * next step moves the particles from their new velocities; there is no lasting force, so a fan or a current is a
 * call the caller makes before every step, often on a sensor shape. They push particles only, not bodies: a fan
 * blowing liquid at a crate moves the crate only through the liquid that reaches it. Call between steps.
 * @{
 */

/// Remove the particles inside a region, of one liquid, or of every liquid if liquidId is null, but no more than
/// maxArea of liquid: FLT_MAX for all, and none at zero or below, as when a pump's pipe is made smaller than what is in
/// it. The area is that at rest, as b2Fluid_Measure gives it. Returns what went. The others keep their ids, and springs
/// to a particle that went are dropped. A drain is a sensor shape the caller empties before each step. For a pump,
/// which puts back what it takes, see b2EmitterDef::supply.
///
/// When there is more, the first in the fluid's own order go: row by row up the world's y axis, then any added since the
/// last substep, by splits at the end of the step and by spawns after it. It stops at the first particle that would
/// take it past maxArea, so it never takes more, and usually a little less. It does not look for a smaller one instead,
/// which would leave the coarse particles behind. So a maxArea under the area of the next particle in line takes nothing,
/// however often it is asked. Particles get coarser with depth: at the default spacing the finest hold 0.0055 m^2 and
/// those under 2.5 m of water up to 0.09. To drain at a rate, carry what was not taken over to the next step:
/// @code
/// owed += rate * timeStep;
/// owed -= b2Fluid_Remove( fluidId, liquidId, region, owed ).area;
/// @endcode
/// Liquid near what went wakes. A call that takes nothing wakes none, so an idle pump or drain lets its liquid sleep.
/// Call between steps.
B2_API b2FluidAmount b2Fluid_Remove( b2FluidId fluidId, b2LiquidId liquidId, b2FluidRegion region, float maxArea );

/// Add a velocity to every particle in a region. Called once it is an impulse; called every step with an acceleration
/// times the step's time it is a steady force, such as wind.
B2_API int b2Fluid_AddVelocity( b2FluidId fluidId, b2LiquidId liquidId, b2FluidRegion region, b2Vec2 velocityChange );

/// Move the velocity of every particle in a region toward a velocity, by a share from 0, no change, to 1, which sets it.
/// A share below 1 called every step is a drag toward that velocity: a current, or still air. The share is per call,
/// so the same share at a different step time drags at a different rate.
B2_API int b2Fluid_BlendVelocity( b2FluidId fluidId, b2LiquidId liquidId, b2FluidRegion region, b2Vec2 velocity, float share );

/// Throw the liquid away from a point, as an explosion throws bodies. b2World_Explode calls this for the world's fluid,
/// so an explosion throws liquid and bodies with one call; call this to throw only the liquid. Every particle within
/// radius + falloff is pushed away from the centre, at full strength within radius and fading in a line to nothing
/// over falloff, and changes speed as a body as wide as the blast would: by impulsePerLength over its liquid's density
/// times L at full strength, where L = radius + falloff / 2, the distance at which the push has fallen to half. So the
/// push does not depend on particleSpacing or particle sizes, and a blob of liquid as wide as L is thrown as hard as a
/// body as wide as L of the same density; Box2D throws a narrower body harder, by L over its width, and a narrower blob
/// no harder. Summed over its area, liquid filling the blast takes 1.05 to 1.57 times the impulse a body filling it
/// takes, 1.22 for falloff equal to radius. With radius 0.3 and falloff 0.3, an impulsePerLength of 1 throws water at
/// 2.2 m/s.
///
/// Liquid casts no shadow, as bodies cast none in Box2D, so particles deep in a pool get the same push as those facing
/// the blast. The solver moves no particle more than 0.89 particleSpacing a substep of its own, about 17 m/s at 60 Hz
/// and 4 substeps with particles 0.08 apart, so a larger push throws the liquid at that speed and the rest of it is
/// lost. Only a body pushing a particle out of its shape moves it further. Only liquids whose
/// b2LiquidDef::categoryBits the explosion's maskBits includes are thrown, as Box2D throws only shapes whose category
/// it includes. Returns how many particles it pushed. Call between steps.
B2_API int b2Fluid_Explode( b2FluidId fluidId, const b2Explosion* def );

/**@}*/

/**
 * @defgroup fluid_emitter Emitters
 * Taps and hoses: mouths that liquid comes out of, stepped by the world.
 * @{
 */

/// The most emitters one fluid can hold
#define B2_MAX_EMITTERS 32

/// A mouth that liquid comes out of, fixed in the world or riding a body
typedef struct b2EmitterDef
{
	/// The body the mouth rides, or null for a mouth fixed in the world. With a body, point1, point2 and velocity are in
	/// the body's frame, so the mouth moves and turns with it, and the liquid leaves with the body's own velocity at
	/// each particle's point added: a hose on a moving cart, or a spinning sprinkler. The emitter ends when its body is
	/// destroyed.
	b2BodyId bodyId;
	/// One end of the mouth: liquid comes out across the segment to point2. In the world, or in the body's frame with
	/// a body.
	b2Pos point1;
	/// The other end of the mouth
	b2Pos point2;
	/// Velocity of the liquid as it leaves, relative to the mouth. Only the part across the mouth carries liquid out, so
	/// the flow, as area of liquid at rest per second, is that speed times the mouth's length, and a velocity along the
	/// mouth emits nothing. The stream is packed as a spawn is, a little tighter than at rest, and each row holds a whole
	/// number of particles: a mouth 0.5 long at 2 m/s, with particles 0.08 apart, gives 174 particles a second, where
	/// that area at rest holds 180. A mouth on a body moving along its own velocity emits the same rows, since the rows
	/// follow the liquid's speed across the mouth, not over the ground.
	b2Vec2 velocity;
	/// An emitter that is not enabled adds nothing and keeps its place in the stream
	bool enabled;
	/// The liquid it has left to pour, as area at rest, in length units squared. It falls by 0.866 particleSpacing^2 for
	/// each particle the emitter adds, and b2Emitter_GetDef gives what is left. FLT_MAX, the default, never runs out. Set
	/// to 2, it pours 2 m^2, short by less than one particle, and stops, and what is left stays under that. Add to it to
	/// pour more.
	///
	/// A pump is a drain that fills what an emitter pours from. Before each step, top the emitter up from the sump:
	/// @code
	/// b2EmitterDef outlet = b2Emitter_GetDef( outletId );
	/// outlet.supply += b2Fluid_Remove( fluidId, liquidId, sump, pipe - outlet.supply ).area;
	/// b2Emitter_SetDef( outletId, &outlet );
	/// @endcode
	/// where pipe is how much the pump holds, and the outlet's supply starts at zero. The mouth and velocity set the flow
	/// while the sump can feed it. No liquid is made or lost: what is out of the liquid is in outlet.supply. The pipe must
	/// hold more than the coarsest particle in the sump (see b2Fluid_Remove) and what the mouth pours in a step together,
	/// or the pump falls behind or stops.
	///
	/// A row across the mouth that there is not enough left for is made shorter, in the middle of the mouth, so the
	/// stream of a pump whose sump runs low gets thinner. With less than a particle left the stream stops, and with more
	/// it starts again at the mouth: no liquid is owed for the time between.
	float supply;

	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2EmitterDef;

/// A mouth fixed in the world from the origin to one metre along x, emitting nothing until given a velocity
B2_API b2EmitterDef b2DefaultEmitterDef( void );

/// Add an emitter to a liquid. Before each step the world adds as many rows of particles across its mouth as the
/// liquid has travelled since the last row, each where it would have got to by then, so the stream is as dense as a
/// spawn whatever the step time and speed. A mouth narrower than the spacing gets one particle a row. Particles start
/// at the finest size with the emitter's velocity. It stops quietly while the fluid is full at
/// b2FluidDef::maxCapacity or it has no b2EmitterDef::supply left, and ends when its liquid or its body is destroyed.
/// Returns b2_nullEmitterId if the fluid already has B2_MAX_EMITTERS. Call between steps.
B2_API b2EmitterId b2CreateEmitter( b2LiquidId liquidId, const b2EmitterDef* def );

/// Remove an emitter. The liquid it has given stays. Call between steps.
B2_API void b2DestroyEmitter( b2EmitterId emitterId );

/// Whether the id names an emitter that still exists. Destroying its liquid, its fluid or its body ends it.
B2_API bool b2Emitter_IsValid( b2EmitterId emitterId );

/// Change an emitter between steps, its body included. It keeps how far the liquid has gone since its last row. Start
/// from b2Emitter_GetDef: b2EmitterDef::supply falls as the emitter pours, and an older def would put it back.
B2_API void b2Emitter_SetDef( b2EmitterId emitterId, const b2EmitterDef* def );

/// An emitter's settings as they are now
B2_API b2EmitterDef b2Emitter_GetDef( b2EmitterId emitterId );

/// The liquid an emitter pours
B2_API b2LiquidId b2Emitter_GetLiquid( b2EmitterId emitterId );

/// How many emitters the fluid has, over all its liquids. One whose body was destroyed is not counted.
B2_API int b2Fluid_GetEmitterCount( b2FluidId fluidId );

/// Get the ids of the fluid's emitters, those b2Fluid_GetEmitterCount counts, up to the provided capacity: the same ids
/// their creation returned, or ids for this world if it came from a snapshot. B2_MAX_EMITTERS is always room enough.
/// @returns the number of emitter ids stored in the user array
B2_API int b2Fluid_GetEmitters( b2FluidId fluidId, b2EmitterId* emitterArray, int capacity );

/**@}*/

/**
 * @defgroup fluid_particles Particles
 * Reading the particles, to draw them or for your own use.
 * @{
 */

/// How many particles the fluid holds, over all its liquids
B2_API int b2Fluid_GetParticleCount( b2FluidId fluidId );

/// Every particle of a fluid, as arrays of count values each, one entry per particle at the same index in every array.
/// The arrays belong to the fluid. They are good until the next b2World_Step, or the next call that adds, moves or
/// removes particles or destroys a liquid or the fluid; read them again after any of those. Particles change order
/// every step, so an index names a particle only until then, and ids follow a particle across steps.
typedef struct b2FluidParticles
{
	/// How many particles there are, and entries in each array
	int count;
	/// World positions, in double when Box2D is built for large worlds
	const b2Pos* positions;
	/// Velocities along x. They are two arrays, x and y, rather than b2Vec2: that is how the solver keeps them, so reading them costs
	/// no copy. The split is deliberate and stays.
	const float* velocitiesX;
	/// Velocities along y
	const float* velocitiesY;
	/// The spacing of each particle, in the units of b2FluidDef::particleSpacing, so particleSpacing for a particle
	/// at the finest size. Mass is proportional to its square.
	const float* sizes;
	/// The liquid each particle belongs to, as the number b2Liquid_GetIndex gives
	const unsigned char* liquids;
	/// Kernel density of each particle from the last substep, in the units of restDensity. Sizes change after the last
	/// substep, so a particle that split then has its parent's density, and one that took mass keeps its own.
	const float* densities;
	/// A number for each particle, unique within the fluid and kept while the particle lasts, through every step.
	/// Particles get them in the order they are made, from zero, and a number is not given again. With adaptive sizes
	/// a particle that splits keeps its id on one of its parts, and the others get new ones; a particle that merges
	/// away gives its mass to neighbours, which keep their ids, and its own id is gone. Removing particles leaves the
	/// others' ids alone. Ids are ints, so they stay unique for the first 2^31 particles a fluid makes, splits and
	/// emitters included. Scenes of about 5000 particles make fewer than 7000 in 10 seconds; an emitter giving 200
	/// particles a second makes 2^31 in about 120 days.
	const int* ids;
	/// Nonzero for each particle that is asleep (b2FluidDef::enableSleep). An asleep particle holds still and reports
	/// a velocity of zero; its density is the one it had when it last worked it out.
	const unsigned char* asleep;
	/// Whether each particle has formed its springs, which it does in its first substep, for b2ParticleSpawnDef. Null
	/// while no liquid of the fluid has had any.
	const bool* springsFormed;
	/// The shear stress each particle of sand (b2LiquidDef::frictionAngle) holds, which keeps a slope up: x is half of
	/// what the push along x is over that along y, and y the shear between them, in the units of b2LiquidTuning::stiffness
	/// times density. It is zero for other liquids. Null while no liquid of the fluid has been sand.
	const b2Vec2* shearStresses;
	/// How wet each particle is, from 0 to 1. For sand with b2LiquidDef::porosity it is how full its room is. For liquid
	/// that soaks into sand it is how much of the particle has gone, which its size does not show. Null while no liquid of the
	/// fluid has been sand.
	const float* wetness;
	/// Kernel density of liquid at rest, which densities are compared with
	float restDensity;
} b2FluidParticles;

/// Every particle of the fluid, as it is now, without a copy
B2_API b2FluidParticles b2Fluid_GetParticles( b2FluidId fluidId );

/// A number that goes up whenever a particle may have moved, changed size or wetness, come or gone, and stays the same while
/// all the liquid sleeps. While it is what it was when you last drew the liquid, what you made then still holds. Compare it
/// only with others of the same world.
B2_API uint64_t b2Fluid_GetChangeCount( b2FluidId fluidId );

/// What drawing a particle needs, in 16 bytes, laid out to go to the GPU as it is: as an instance of a quad, a point, or a
/// row of a storage buffer. Keep how each liquid looks, such as sand's colours dry and wet, in a small table of your own, and look
/// it up by liquid.
typedef struct b2FluidDrawParticle
{
	/// Where it is, relative to b2FluidDrawDef::origin
	b2Vec2 position;
	/// How far across to draw it: its size, or that of what is left of liquid that sand has partly taken in
	float size;
	/// The liquid it belongs to, as the number b2Liquid_GetIndex gives
	uint8_t liquid;
	/// How wet sand with b2LiquidDef::porosity is, from 0, dry, to 255, full. 0 for other liquids.
	uint8_t wetness;
	/// How fast it moves, from 0, still, to 255 at b2FluidDrawDef::fullSpeed and over, for foam and streaks
	uint8_t speed;
	/// A number of its own from 0 to 255, spread evenly, which it keeps while it lasts, so that grains can differ in shade
	uint8_t grain;
} b2FluidDrawParticle;

/// Which particles b2Fluid_GetDrawParticles gives. Set only what you need on b2DefaultFluidDrawDef.
typedef struct b2FluidDrawDef
{
	/// The point of the world that positions are relative to, so that they fit floats in a large world: the camera's
	/// position, or zero, the default, for world positions
	b2Pos origin;
	/// The part of the world to draw, relative to origin. Particles more than their size outside it are left out.
	/// Everything by default.
	b2AABB view;
	/// The liquids to draw, liquidCount of them, or every liquid if liquidCount is zero, the default. To draw sand as
	/// grains and the rest with b2Fluid_BuildSurface, list the sand here and the rest there.
	const b2LiquidId* liquids;
	int liquidCount;
	/// The speed that is 255 in b2FluidDrawParticle::speed. 8 m/s by default.
	float fullSpeed;
	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2FluidDrawDef;

/// Every particle, in world positions
B2_API b2FluidDrawDef b2DefaultFluidDrawDef( void );

/// Writes what drawing needs of each particle into your array, such as a buffer the GPU reads, up to capacity of them, and
/// returns how many. b2Fluid_GetParticleCount is always room enough. The particles are in no order to rely on. For the whole
/// of what a particle has, without a copy, see b2Fluid_GetParticles.
B2_API int b2Fluid_GetDrawParticles( b2FluidId fluidId, const b2FluidDrawDef* def, b2FluidDrawParticle* particleArray, int capacity );

/// Every spring of a fluid, over all its liquids. The array belongs to the fluid and is good for as long as
/// b2FluidParticles is.
typedef struct b2FluidSprings
{
	/// How many springs there are
	int count;
	/// The springs, in no order to rely on. A spring outlasts a particle at its end that was removed, or that merged into
	/// others, until the next step moves liquid, so an id here may be of no particle; no later particle gets that id.
	/// Null while no spring has formed.
	const b2FluidSpring* springs;
} b2FluidSprings;

/// Every spring of the fluid, as it is now, without a copy. With b2Fluid_GetParticles this is all an elastic liquid
/// needs to be made again by b2Liquid_SpawnParticles.
B2_API b2FluidSprings b2Fluid_GetSprings( b2FluidId fluidId );

/**@}*/

/**
 * @defgroup fluid_surface Surface
 * The liquids as filled shapes, ready to draw with plain triangles or lines.
 * @{
 */

/// What b2Fluid_BuildSurface draws, and how finely. Set only what you need on b2DefaultFluidSurfaceDef.
typedef struct b2FluidSurfaceDef
{
	/// The point of the world that everything given back is relative to, so that it fits floats in a large world: the
	/// middle of the screen, or zero, the default, for world positions. Moving it does not change the surface's shape.
	b2Pos origin;
	/// The part of the world to draw, relative to origin. The surface is right inside it, and liquid out of reach of it is
	/// left out, which saves its time. Everything by default.
	b2AABB view;
	/// The liquids to draw, liquidCount of them, or every liquid if liquidCount is zero, the default. Those drawn together
	/// share their edges where they meet, with no gap and no overlap. Leave out sand, which looks better drawn as
	/// grains (b2Fluid_GetDrawParticles), and liquids that are drawn over each other, which take a call each.
	const b2LiquidId* liquids;
	int liquidCount;
	/// How long the sides of the grid's cells are that the surface is cut along. Smaller is smoother and takes longer, by the
	/// square of it. Zero, the default, leaves it to cellsPerParticle. Never less than a sixteenth of b2FluidDef::particleSpacing.
	float cellSize;
	/// How many cells go across the typical particle, to fit the cells to adaptive sizes: the median size of the particles
	/// in the view, in steps of the square root of two, and never under particleSpacing. Two is a good number. Zero, the
	/// default, is two across particleSpacing whatever sizes there are. That is slower where the liquid is coarse, but shows
	/// every drop at least particleSpacing across, where larger cells can miss the smallest drops, which then blink as they
	/// fly. Not used if cellSize is set.
	float cellsPerParticle;
	/// With cellsPerParticle, b2FluidSurface::cellSize of the last picture of the same liquids and view, or zero, the
	/// default, for none. The cells stay as they were until the typical particle is 1.3 times larger or smaller than they
	/// were for, so that the surface does not flicker between two steps.
	float lastCellSize;
	/// How much liquid counts as inside, with 1 in the middle of liquid at rest. At 0.35, the default, a particle on its own is
	/// about as large as its size, and a pool ends about a quarter of a particle past its outermost particles. Lower makes it
	/// fatter and joins drops sooner.
	float threshold;
	/// Whether to give triangles, and whether to give outlines. Both by default.
	bool triangles;
	bool outlines;
	/// Used internally to detect a valid definition. DO NOT SET.
	int internalValue;
} b2FluidSurfaceDef;

/// Every liquid together, all of it, as triangles and outlines in world positions
B2_API b2FluidSurfaceDef b2DefaultFluidSurfaceDef( void );

/// One liquid's part of a surface
typedef struct b2FluidSurfacePart
{
	b2LiquidId liquidId;
	/// Its triangles: vertexCount vertices from firstVertex on, three a triangle
	int firstVertex, vertexCount;
	/// Its outlines: loopCount loops from firstLoop on
	int firstLoop, loopCount;
} b2FluidSurfacePart;

/// A closed outline, pointCount points from firstPoint on, with a side from the last to the first. The liquid is on its left: it
/// goes counter-clockwise around liquid and clockwise around a hole in it.
typedef struct b2FluidSurfaceLoop
{
	int firstPoint, pointCount;
} b2FluidSurfaceLoop;

/// The liquids' surface, from b2Fluid_BuildSurface. The arrays belong to the fluid. They are good until the next call of
/// b2Fluid_BuildSurface for it, and until it is destroyed; a step does not change them.
typedef struct b2FluidSurface
{
	/// Each liquid that has any of it, by b2Liquid_GetIndex
	const b2FluidSurfacePart* parts;
	int partCount;
	/// The corners of the triangles, three each, counter-clockwise, relative to b2FluidSurfaceDef::origin
	const b2Vec2* vertices;
	int vertexCount;
	/// The outlines, and their points, relative to the same origin. Null if there are none.
	const b2FluidSurfaceLoop* loops;
	int loopCount;
	const b2Vec2* points;
	int pointCount;
	/// The length of a cell's side it was cut with
	float cellSize;
} b2FluidSurface;

/// Works out the surface of liquids as they are now: triangles to fill them with, and outlines, to draw a line along or
/// to make a solid's sides from. Liquid that sand has partly taken in is drawn as large as what is left of it.
///
/// The time goes by the area of liquid in the view over the area of a cell: about 0.05 ms for every 1000 particles at the finest
/// size on a desktop computer, and 0.1 ms in a browser on it. It runs on the thread that calls it. Call it between steps, once
/// for each picture; while b2Fluid_GetChangeCount stays the same the last one still holds.
B2_API b2FluidSurface b2Fluid_BuildSurface( b2FluidId fluidId, const b2FluidSurfaceDef* def );

/**@}*/

/**
 * @defgroup fluid_body Bodies and Events
 * What the liquid does to bodies and sensor shapes, and what began and ended.
 * @{
 */

/// How strongly liquid sticks to a shape: a factor on each liquid's adhesion (b2LiquidDef::adhesion) at this shape,
/// as each solid has its own adhesion coefficient in Akinci et al. 2013. Zero, no pull; 1, the liquid's own adhesion.
/// Until set, it is 1 on static and kinematic bodies and 0 on bodies moved by forces, and follows the body's type if
/// that changes. At a dynamic body the pull acts on the body too and draws it into the liquid: a light crate floats
/// deeper than its density alone gives. A new value wakes all the
/// fluid's liquid, as b2Liquid_SetDef does; the same value again wakes none. It may be set without a fluid.
B2_API void b2Shape_SetLiquidAdhesion( b2ShapeId shapeId, float adhesion );
/// The shape's factor on the liquids' adhesion, as set, or as its body's type gives it until set
B2_API float b2Shape_GetLiquidAdhesion( b2ShapeId shapeId );

/// What the liquid did to a body over the last step. It is worked out at the end of each b2World_Step and is good
/// until the next one.
///
/// Only bodies the solver moves this step feel the liquid: dynamic bodies, which the fluid keeps awake near liquid, and
/// kinematic bodies that are awake. Static bodies, and kinematic bodies Box2D has put to sleep, are never in liquid
/// here and report a zeroed state. A kinematic body reports the push the liquid gives it, though nothing moves it.
typedef struct b2FluidBodyState
{
	/// Whether liquid has been within reach of the body: within the interaction radius of its outline, 1.78 particle
	/// spacings for particles at the finest size. Only liquid that collides with the body's shapes counts
	/// (b2LiquidDef::categoryBits), and the fields below come from that liquid alone. It turns true in the step liquid
	/// comes in reach and false in the step none is left, as Box2D's sensor events follow overlap, so a drop that
	/// splashes past begins and ends it. The other fields are from the last step whatever this says.
	bool inLiquid;
	/// Share of the body's area under liquid, 0 to 1, averaged over the substeps of the last step, and 1 with liquid
	/// all the way round it. Its shapes are cut by the liquid's surface beside it: on each side, across gravity, the
	/// highest particle that is not spray (density under 0.4 of rest) just past the reach of the body, plus half its
	/// size, and the line through the two sides, or level with the one side found. Liquid over the body, such as a film
	/// or a splash lying on it, does not count, nor liquid behind a shape. With no liquid beside the body, as in a
	/// container barely wider than it, the cut is level with the highest particle against it that is not lying on a
	/// face looking more up than sideways. Holds for any shape and turn. Floating circles, boxes and capsules of 0.3-0.9
	/// read within 0.04 of their density on average, with particles 0.08 apart. Zero without gravity unless liquid is
	/// all round.
	float submerged;
	/// The liquid's push on the body, its impulse over the last step divided by the step's time, in Box2D's units of
	/// force. It counts the particles pushed out of the body and their pressure across its outline, and the buoyancy
	/// that b2LiquidTuning::buoyancyAssist makes up in gaps and around a still body. It leaves out what
	/// b2LiquidTuning::addedMass does, which shares each change of the body's motion with the liquid near it, so a
	/// light body speeding up accelerates by less than this force over its mass.
	b2Vec2 force;
	/// The turning effect of that push about the body's centre of mass, its angular impulse over the step's time
	float torque;
	/// The liquid most of the mass within reach of the body is, counted in the last substep of the last step that
	/// had liquid in reach at its end, or null if it has not been in liquid
	b2LiquidId liquidId;
} b2FluidBodyState;

/// The state of a body after the last step. A body that has not been near liquid, or that no longer exists, gives a
/// zeroed state with inLiquid false and a null liquid, and so does any body in a world without a fluid.
B2_API b2FluidBodyState b2Body_GetLiquidState( b2BodyId bodyId );

/// A body's inLiquid turned true in the last step
typedef struct b2FluidBodyBeginEvent
{
	/// The body liquid came within reach of
	b2BodyId bodyId;
	/// The liquid most of what is within reach of it is
	b2LiquidId liquidId;
} b2FluidBodyBeginEvent;

/// A body's inLiquid turned false in the last step, or a body that was in liquid was destroyed since the step before.
/// @warning the body may have been destroyed, so confirm it with b2Body_IsValid
typedef struct b2FluidBodyEndEvent
{
	/// The body no liquid is within reach of now. It may have been destroyed.
	b2BodyId bodyId;
} b2FluidBodyEndEvent;

/// A sensor shape went from holding none of a liquid to holding some in the last step. Each liquid begins and ends by
/// itself, as each visitor of a Box2D sensor does, so oil reaching a sensor with water in it begins too. A body begins
/// once, with the liquid it is mostly in (b2FluidBodyBeginEvent).
typedef struct b2FluidSensorBeginEvent
{
	/// The sensor shape that holds the liquid now
	b2ShapeId sensorShapeId;
	/// The liquid that reached it
	b2LiquidId liquidId;
} b2FluidSensorBeginEvent;

/// A sensor shape that held a liquid holds none of it after the last step. Destroying the sensor or the liquid, or
/// changing a filter so that the sensor no longer counts the liquid, ends it at the next step.
/// @warning the shape and the liquid may have been destroyed, so confirm them with b2Shape_IsValid and
/// b2Liquid_IsValid
typedef struct b2FluidSensorEndEvent
{
	/// The sensor shape that holds none of the liquid now. It may have been destroyed.
	b2ShapeId sensorShapeId;
	/// The liquid that left it. It may have been destroyed.
	b2LiquidId liquidId;
} b2FluidSensorEndEvent;

/// What changed in the last step, as Box2D gives sensor and contact events: arrays with counts, which belong to the
/// fluid and are good until the next b2World_Step.
///
/// Sensors count liquid in every sensor shape near the liquid, by whether each particle's centre is inside the
/// shape's outline, once a step after the substeps. A sensor counts only the liquids it would collide with were it not
/// a sensor, by b2LiquidDef::categoryBits and maskBits and the sensor shape's filter. Sensor shapes made from segments
/// hold nothing. A sensor that one drop passes through begins and ends with it.
///
/// Sensor events come in the order of their sensors' b2ShapeId::index1, and those of one sensor in the order of their
/// liquids' b2LiquidId::index1, at any worker count.
typedef struct b2FluidEvents
{
	/// Bodies that liquid came within reach of
	b2FluidBodyBeginEvent* bodyBeginEvents;
	/// Bodies that no liquid is within reach of any more
	b2FluidBodyEndEvent* bodyEndEvents;
	/// Sensor shapes that a liquid reached, one for each sensor and liquid
	b2FluidSensorBeginEvent* sensorBeginEvents;
	/// Sensor shapes that a liquid left, one for each sensor and liquid
	b2FluidSensorEndEvent* sensorEndEvents;
	/// How many bodyBeginEvents there are
	int bodyBeginCount;
	/// How many bodyEndEvents there are
	int bodyEndCount;
	/// How many sensorBeginEvents there are
	int sensorBeginCount;
	/// How many sensorEndEvents there are
	int sensorEndCount;
} b2FluidEvents;

/// What began and ended in the last step
B2_API b2FluidEvents b2Fluid_GetEvents( b2FluidId fluidId );

/// How much of one liquid, or of every liquid if liquidId is null, a sensor shape held after the last step, as the area
/// it fills at rest, in length units squared: a particle of size s, as b2FluidParticles::sizes gives it, fills
/// 0.866 s^2. Zero for a shape that is not a sensor or is far from the liquid, for a liquid that is not in it, and in a
/// world without a fluid. The step has counted it already, so asking costs no loop over the particles. What changes
/// between steps shows after the next one: until then a liquid made since reads zero, and the amount for every liquid
/// still has in it what was removed since, a destroyed liquid's too.
///
/// Liquid does not stand exactly at its rest packing, so a sensor under liquid reads near its own area but not on it.
/// Averaged over a second, with particles 0.08 apart: a band 9.6 by 0.5 in a pool 3 m deep read 0.93 of its area from
/// just under the surface to 2 m down, and 1.06 along the floor, where the particles are finest; with uniform sizes
/// (b2LiquidTuning::adaptiveRatio 1) it read 0.98 just under the surface and 1.23 at 2 m, as depth squeezes the liquid.
/// A box 1 by 0.3 read 0.79 to 1.24, holding a few coarse particles, and a box 0.8 by 0.3 in a pool 0.8 m deep 1.07 to
/// 1.11. Particles crossing its edges make it vary from step to step.
B2_API float b2Shape_GetLiquidArea( b2ShapeId sensorShapeId, b2LiquidId liquidId );

/**@}*/

/**
 * @defgroup fluid_query Queries
 * How much liquid there is in a place, and where its surface is.
 * @{
 */

/// The liquid inside a region, of one liquid, or of every liquid if liquidId is null, counted now with a loop over every
/// particle. Call it between steps.
B2_API b2FluidAmount b2Fluid_Measure( b2FluidId fluidId, b2LiquidId liquidId, b2FluidRegion region );

/// Where the liquid's surface is over a point, counted now with a loop over every particle. Among particles within two
/// particle spacings of the line through the point along gravity, it takes the highest, leaving out spray, whose
/// density is under 0.4 of rest, and gives the point on that line half that particle's size above it. So it is the
/// top of the liquid in that column, wherever the point is: over liquid resting on a shelf above a pool it finds the
/// top of that on the shelf. Returns false, and leaves surface alone, if there is no such particle. With no gravity,
/// up is +y. Call it between steps.
B2_API bool b2Fluid_FindSurface( b2FluidId fluidId, b2Pos point, b2Pos* surface );

/**@}*/

/**@}*/

#ifdef __cplusplus
}
#endif
