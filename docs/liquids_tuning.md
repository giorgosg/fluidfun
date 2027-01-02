# Tuning Liquids {#liquids_tuning}

Start from a ready-made liquid, and change one setting at a time. The samples app has sliders for most of
the settings, under **Fluid**, which is the quickest way to learn what they do.

## Ready-made liquids

Each starts from water and changes only what is listed. Water's own values are the defaults under
[Every setting](#settings).

| Liquid | What it is like | What it changes from water |
|---|---|---|
| **Water**<br>`b2DefaultLiquidDef` | The default | Nothing |
| **Oil**<br>`b2MakeOilDef` | Floats on water | `density`&nbsp;0.6, `cohesion`&nbsp;0.1, `adhesion`&nbsp;0.05, `spawnSpacing`&nbsp;1.045 |
| **Honey**<br>`b2MakeHoneyDef` | [Thick](#thick) and slow; pours as a thread that folds | `density`&nbsp;1.4, `viscosity`&nbsp;1, `cohesion`&nbsp;0.2, `adhesion`&nbsp;0.05, `friction`&nbsp;0.85, `adaptiveRatio`&nbsp;1, `spawnSpacing`&nbsp;0.99 |
| **Mercury**<br>`b2MakeMercuryDef` | Very heavy, beads up | `density`&nbsp;13.6, `cohesion`&nbsp;0.1, `adhesion`&nbsp;0.05, `spawnSpacing`&nbsp;1.045 |
| **Slime**<br>`b2MakeSlimeDef` | Sticky and slow, and holds together | `damping`&nbsp;10, `cohesion`&nbsp;0.25, `adhesion`&nbsp;0.05, `friction`&nbsp;0.5, `spawnSpacing`&nbsp;0.97 |
| **Jelly**<br>`b2MakeJellyDef` | Springs back to the shape it was spawned in | `springStiffness`&nbsp;10000, `plasticity`&nbsp;0, `formSpringsAfterSpawn`&nbsp;false, `adaptiveRatio`&nbsp;1 |
| **Dough**<br>`b2MakeDoughDef` | Gives way and keeps its new shape | `springStiffness`&nbsp;10000, `plasticity`&nbsp;1 |
| **Sand**<br>`b2MakeSandDef` | Piles up and carries heavy bodies | `density`&nbsp;1.6, `cohesion`&nbsp;0, `adhesion`&nbsp;0, `friction`&nbsp;0.6, `frictionAngle`&nbsp;35°, `soakedFrictionAngle`&nbsp;15°, `tensilePressure`&nbsp;1, `adaptiveRatio`&nbsp;5, `spawnSpacing`&nbsp;1.08 |

## What to change

| You want | Change |
|---|---|
| Something to float or sink | The shape's density against the liquid's `density` |
| Liquid as thick as syrup or honey | `viscosity` up; see [thick liquids](#thick) |
| Calmer splashes | `damping` up |
| Round drops, liquid that holds together | `cohesion` up, to about 0.1 |
| Liquid that clings to walls and floors | `adhesion` up |
| Liquid that slides off faster | `friction` down |
| Smoke or drops that hang in the air | `gravityScale` to 0 or below |
| Finer detail | `particleSpacing` down, at a cost |
| Less squash in deep liquid | `stiffness` and `nearStiffness` up together, a little |
| Two liquids that cling to each other | `b2Liquid_SetCohesionBetween` |
| Water that soaks into sand | `porosity` on the sand, and `b2Liquid_SetSoaking` |

Everything but `particleSpacing` and `capacity` can change while the liquid runs. Get the definition, change
it, and set it:

```c
b2LiquidDef def = b2Liquid_GetDef( waterId );
def.damping = 5.0f;
b2Liquid_SetDef( waterId, &def );
```

> [!note]
> Changing `adaptiveRatio` this way makes a settled pool bounce. Create the liquid again instead.

## Every setting {#settings}

The fields of `b2LiquidDef`, with their defaults. Its reference describes each one in full.

**The liquid**

| Setting | Default | What it does |
|---|--:|---|
| `density` | 1 | Mass per unit area. Shapes lighter than this float |
| `viscosity` | 0 | How [thick](#thick) it is, in m²/s: 0.1 is a thin syrup, 1 honey |
| `damping` | 0.5 | Takes the bounce out of splashes |
| `cohesion` | 0.02 | How hard it pulls itself together: surface tension |
| `adhesion` | 0.02 | How hard shapes pull on it |
| `friction` | 0.1 | How well shapes grip it, from 0 to 0.98 |
| `gravityScale` | 1 | Its gravity, as a multiple of the world's |
| `categoryBits`, `maskBits` | 1, all | What it collides with, as `b2Filter` has for shapes |

**[Springs](#springs)**, which make it elastic

| Setting | Default | What it does |
|---|--:|---|
| `springStiffness` | 0 | How stiff the springs are. 0 is no springs |
| `plasticity` | 0.5 | How fast it accepts a new shape. 0 never does |
| `yieldRatio` | 0.1 | How far a spring stretches before it gives |
| `formSpringsAfterSpawn` | true | Whether new springs form after it is spawned |

**[Sand](#sand)**

| Setting | Default | What it does |
|---|--:|---|
| `frictionAngle` | 0 | The slope it holds, in radians. 0 is a liquid, not sand |
| `porosity` | 0 | How much liquid it can soak up. 0 is none, real sand about 0.4 |
| `soakedFrictionAngle` | 0 | The slope it holds when soaked, in radians |
| `wetness` | 0 | How wet it is when spawned, from 0 to 1 |

**[The solver's settings](#solver)**, in `tuning`

| Setting | Default | What it does |
|---|--:|---|
| `stiffness` | 0.035 | How hard squeezed liquid pushes back |
| `nearStiffness` | 0.09 | The same between particles very close together |
| `tensilePressure` | 0.5 | How hard thinned-out liquid pulls back together, from 0 to 1 |
| `impactDamping` | 0 | `damping` for fast impacts only |
| `shearStiffness` | 0.3 | How fast sand stiffens as it is sheared |
| `buoyancyAssist` | 1 | Lift for bodies where the particles' push falls short, from 0 to 1 |
| `addedMass` | 1 | How much of the liquid near a body moves with it, from 0 to 1 |
| `spawnSpacing` | 1.09 | How far apart it is spawned. More cohesion needs less |
| `adaptiveRatio` | 10 | Size of the largest particles over the smallest. 1 is all the same |
| `adaptiveRate` | 1.5 | How fast sizes change |
| `adaptiveTolerance` | 0.3 | How far from its target size a particle is left alone |
| `adaptiveLimit` | 3 | How far from it a particle splits or merges |
| `adaptiveSpeed` | 0 | Speed that keeps particles small. 0 is off |

## The main settings

### Cohesion

Pull between neighbours: surface tension. At water's 0.02 a splash breaks up freely, and a drop without
gravity drifts apart. At 0.1 liquid forms round drops.

Cohesion also packs a liquid tighter, so a pool of it sinks after it is spawned. `tuning.spawnSpacing` makes
up for that by spawning it tighter to begin with. When you raise the cohesion of water yourself, take the
`spawnSpacing` of the ready-made liquid with the nearest cohesion:

```c
b2LiquidDef syrup = b2DefaultLiquidDef();
syrup.density = 1.3f;
syrup.viscosity = 0.3f;
syrup.tuning.adaptiveRatio = 1.0f;
syrup.cohesion = 0.2f;
syrup.tuning.spawnSpacing = b2MakeHoneyDef().tuning.spawnSpacing;
```

### Adhesion and friction

Adhesion near the liquid's own cohesion wets a surface lightly. Much higher, and thin films creep up walls
and bodies a little heavier than the liquid no longer settle on the floor: both start between 0.1 and 0.3.

Friction is the share of its sliding speed a particle loses in each 1/240 s it touches a shape, one sub-step of the usual
4, so even 0.1 is a firm grip. More sub-steps do not make it grip harder. At 0 liquid slides freely. Keep it at 0.98 or
below.

### Thick liquids {#thick}

`viscosity` makes a liquid thick: it stretches into threads, folds where it lands and drags on whatever moves
through it. It is viscosity as physics has it, in square metres a second, and any value is stable. Honey, at 1, is the
place to start:

```c
b2LiquidDef tar = b2MakeHoneyDef();
tar.viscosity = 10.0f;
```

- 0.1 is a thin syrup, 1 is honey, and at 10 it creeps out of a tank in one lump and draws a neck.
- Keep `tuning.adaptiveRatio` at 1, as honey has it. Coarse particles cannot settle into place in thick liquid, and a
  deep pool stands up to a sixth too high.
- Two thick liquids drag on each other. A thin one slides past a thick one.
- A step of thick liquid takes about twice as long as one of water with as many particles.
- `damping` adds nothing you would see to a liquid this thick.

Pour it from a container with a hole in it, as the *Honey Tank* sample does, with a hole about nine particles wide. An
emitter pours a whole thread with a mouth about eight particles wide at 2 m/s. Slower or narrower, the thread breaks up as it
falls: each row of particles drops out of reach of the one before it.

### Springs {#springs}

With `springStiffness` above 0, neighbours are tied by springs and the liquid becomes elastic. Two settings
choose what kind:

- `plasticity` is how quickly a spring accepts being stretched. At 0 it never does, and the material pulls
  back to its shape. Higher, it flows like dough or clay. `yieldRatio` is how far a spring gives before that
  starts.
- `formSpringsAfterSpawn` lets new springs form for as long as the material lives. With it on, the material
  heals when torn, and slowly keeps dents. With it off, it always returns to the shape it was spawned in,
  and a tear is for good.

Use uniform particles for elastic material that must keep its shape, `tuning.adaptiveRatio = 1`, as
`b2MakeJellyDef` does: particles that split or merge lose their springs.

Springs sag under their own weight. For a solid that keeps its shape, make a [soft body](@ref soft_bodies).

Springs that give way at any load, with a `yieldRatio` of 0, make a liquid that flows and still pulls back a little when
stretched. Start from honey with `viscosity` 0, `springStiffness` 40000 and `plasticity` 10:

- `plasticity` sets how thick it is. Lower it for a slower liquid that folds in larger loops.
- With a `yieldRatio` of 0.05 it stands like jelly until something pushes it harder than that.
- Keep `springStiffness` at 50000 or below at 4 sub-steps. At 60000 a pool 3 m deep never comes to rest.

### Sand {#sand}

With `frictionAngle` above 0 the liquid is sand. It holds a slope up to about that angle, carries bodies heavier than
itself, and flows once pushed past it. Start from `b2MakeSandDef`, whose grains neither pull on each other nor cling to
shapes.

- `frictionAngle` is in radians. Dry sand is about 0.6, 35 degrees. A slope stands at up to about this angle, but a
  tall column that falls ends up flatter, about 23 degrees from a 2 m square one, since it is still moving as it spreads.
- `friction` works differently for sand: it is Coulomb's coefficient against shapes, so the grip grows with how hard
  the sand is pressed. A slide holds the sand up to a few degrees below its arctangent, about 27 degrees at 0.6.
- `tuning.shearStiffness` is how fast the sand stiffens as it is sheared. Too low, and piles sag.
- `tuning.tensilePressure` never pulls grains together. It sets how tight they pack: at 1, as `b2MakeSandDef` has it,
  coarse sand stands about as tight as fine; at 0 a bed with adaptive sizes swells.

**Damp sand** is sand with `cohesion`. The pull presses the grains together, as the water between damp grains does, so
they grip each other with no weight on them. It stands as a wall, keeps a tunnel open, breaks in lumps and holds a
dent. The *Damp Sand* sample has a slider for it.

```c
b2LiquidDef damp = b2MakeSandDef();
damp.cohesion = 0.1f;
damp.tuning.spawnSpacing = 1.05f; // the pull packs the grains tighter
```

- At the default `particleSpacing` walls up to 4 m high stand, if they are not much taller than they are wide.
- Finer sand is weaker: at half the spacing the same `cohesion` holds about a quarter as much. Raise it, with more sub-steps.
- From about 0.15 at 4 sub-steps damp sand can keep shaking, and at 0.3 it throws itself apart.

**Soaking** makes sand take water in, so that it gets damp by itself. Give the sand `porosity`, how much it can hold, and
say which liquids soak into it and how fast:

```c
b2LiquidDef def = b2MakeSandDef();
def.porosity = 0.4f;
def.cohesion = 0.1f; // when damp
b2LiquidId sand = b2CreateLiquid( fluidId, &def );
b2Liquid_SetSoaking( sand, water, 1.0f ); // metres per second
```

- With `porosity`, `cohesion` is that of damp sand. Dry sand has none, and it goes again as the sand fills up: dry sand runs
  out in a heap, damp sand stands, and soaked sand slumps. The *Soaking Sand* sample shows all three.
- `soakedFrictionAngle` is the angle of soaked sand, 15 degrees in `b2MakeSandDef`, so it slumps flatter than dry sand. At
  zero it runs like a liquid, and at `frictionAngle` it heaps like dry sand but traps water under it.
- Each grain keeps 0.4 of what it can hold and passes on the rest, mostly down. A little water leaves a damp patch that
  stops; a lot fills the sand from the bottom up.
- A liquid soaks in only where you ask for it. Give a thick one, such as honey, a lower speed.
- Wet sand is heavier by the liquid it took in. `b2FluidParticles::wetness` tells how wet each particle is, to draw it darker.
- To start with wet sand, set `wetness`, after `b2Liquid_SetSoaking` so that it gets the right weight. 0.4 is damp and 1 soaked.
- The liquid does not come out again, and sand that took in two liquids does not keep them apart.
- Soaking sand takes about a quarter longer to step while it moves. It sleeps once the water in it is still.

Without `porosity` sand and a liquid in the same fluid push on each other but do not mix: water runs over sand, not into it.
Sand takes about 1.6 times as long to step as water with as many particles, until it falls asleep.

### The solver's settings {#solver}

The settings in `tuning` belong to the solver, and the defaults suit most liquids. The ones you may want:

- `stiffness` and `nearStiffness` are how hard squeezed liquid pushes back. Keep the second about 2.5 times
  the first. Too high, and the liquid shakes; see [below](#stability).
- `adaptiveRatio` is the size of the largest particles over the smallest. 1 makes them all the same size. Above 1 in
  any liquid, it [slows the whole fluid](@ref mixed-sizes), which pays once a third to half of the liquid has it.
- `adaptiveRate` is how fast sizes change. Particles change size once every `b2FluidDef::adaptiveSteps` steps, and the
  more mass moves each time, the coarser the liquid settles.
- `buoyancyAssist` and `addedMass` make floating bodies behave well where particles alone do not. Leave both
  at 1 unless you are studying the method.

## Several liquids

Liquids with different densities sort themselves, the lighter on top, and do not mix. If one will not rise
through another, see [small drops](#limitations).

`b2Liquid_SetCohesionBetween` lets two liquids pull on each other. It starts at 0. Near their own cohesion,
nothing keeps them apart, and they mingle. `b2Liquid_GetCohesionBetween` reads it back.

## Time steps and stability {#stability}

The settings are tuned for 60 steps a second with 4 sub-steps, which is also what Box2D recommends. More
sub-steps, or shorter steps, keep the liquid's behaviour nearly the same and make it more stable. Fewer make
it softer. As with bodies, use a fixed time step.

A liquid that shakes and never settles is being pushed too hard for the sub-step. Lower `cohesion`,
`stiffness` and `nearStiffness`, or use more sub-steps. Slime, the most cohesive of the ready-made liquids,
settles in pools up to about 1 m deep at 4 sub-steps, but not 2 m.

## Performance {#performance}

**Cost follows the number of awake particles**, and that follows `particleSpacing`. Uniform particles at the
default 0.08 m take about 180 for each square metre of liquid, and halving the spacing takes four times as
many. So use the coarsest spacing that looks right, but keep bodies that should float many particles wide.

As a guide, the Tank sample, a dam break with floating crates and about 4000 particles, takes 3.7 ms a step
with 1 worker and 1.6 ms with 6. [Performance](@ref liquids_performance) has more numbers, from 2,000 to 50,000
particles, and a comparison with LiquidFun.

What the library does to save time, and how to help it:

- **Adaptive sizes.** Particles are fine at the surface and around shapes, and grow with depth. Deep, wide
  pools gain the most. Small containers are nearly all surface and gain little. One liquid with adaptive sizes makes all
  the others in its fluid about 20% slower, so use them for about half of the liquid or more, or set `adaptiveRatio` to 1
  in every liquid: see [One adaptive liquid slows the others](@ref mixed-sizes).
- **Several steps a frame.** Particles change size once every `b2FluidDef::adaptiveSteps` steps, 2 by default. If you
  take several short steps a frame, make it larger: with four steps of 1/240 s, 8 takes about a quarter less time than
  2 and the liquid settles as fine. If the steps are not shorter, lower `adaptiveRate` as much as you raise it, or the
  liquid gets coarser.
- **Fewer searches.** With several substeps a step, the liquid finds its neighbours once every
  `b2FluidDef::searchSubSteps` of them, 4 by default, which saves about a fifth of the time. Springs, sand and thick
  liquid search in every substep, and so does liquid with 1 substep a step.
- **Sleep.** Still liquid falls asleep and costs almost nothing until something disturbs it. Emitters,
  drains and fans that you leave running keep the liquid near them awake. A drain
  or pump that takes nothing does not.
- **Workers.** Set `b2WorldDef::workerCount`. Scenes of a few thousand particles gain up to about 6 workers.
- **Compiler optimization.** Build the library in Release. A debug build is many times slower.

`b2Fluid_GetProfile` says where the time went in the last step.

### Memory

A fluid starts with room for `capacity` particles, and doubles it whenever it needs more, up to
`maxCapacity`. Each particle of room takes about 300 bytes. Growing causes a short hitch, so if you know you
will need 20,000 particles, set `capacity` to that. Set `maxCapacity` to the most your game can afford: spawns
and emitters stop there.

## Units

Lengths are in metres, as in the rest of Box2D. If you have called `b2SetLengthUnitsPerMeter`, the
defaults are scaled to your units. Call it first, before any of the functions that make a definition.

## Known limitations {#limitations}

These come from the method itself. Each has a way round it.

- **Small gaps stay dry.** Liquid does not fill a gap narrower than a few particles, such as the one under a
  crate resting on the floor. *Widen the gap, or use a finer spacing.*
- **Shapes that pass through each other squirt out the liquid between them.** Bodies joined by a joint do not collide,
  so a wheel's blades can sweep through the arm that carries it. Liquid caught there leaves at up to about 17 m/s.
  *Leave room between parts that move past each other, or let the liquid through one of them with its filter.*
- **Fast thin shapes let liquid through.** At the defaults, a wall 4 cm thick holds liquid up to about 50
  m/s. *Make it thicker or slower, or use more sub-steps.*
- **A shape that appears inside liquid throws it.** This happens when you create a body in a pool, move one
  there, or switch its filter on. *Clear the place first, with `b2Fluid_Remove` and a region of the body's
  shape.*
- **Small drops get stuck in other liquids.** A drop of a few particles does not rise or sink through a
  different liquid. *Use a finer spacing, larger drops, or less cohesion in the liquid around it.*
- **Deep uniform liquid never settles.** With `adaptiveRatio` 1, water deeper than about 12 m at the default
  spacing keeps churning. *Use adaptive sizes, which are the default, or a coarser spacing.*
- **Sand squeezed very hard shakes.** At the defaults, crates up to about 10 times as dense as the sand come to rest
  on a bed 2 m deep. Heavier ones do not, and nor does sand jammed between shapes that squeeze it. *Use 8 sub-steps.*
- **Sand is springy.** It gives back much of what lands on it: a crate twice as dense, dropped half a metre on a bed
  1 m deep, comes back up about 0.3 m, and a block of damp sand dropped as far about 0.2 m. *Use 8 sub-steps with
  `tuning.shearStiffness` at 1, for about half of that. At 4 sub-steps so high a stiffness keeps the sand shaking.*
- **Deep sand never settles.** A bed deeper than about 10 m at the default spacing keeps churning, and one of a single
  size (`adaptiveRatio` 1) deeper than about 8 m. *Set `adaptiveRatio` to 10, which settles a bed 20 m deep, or use a
  coarser spacing.*
- **Sand bridges narrow holes**, as real sand does, and coarse grains deep down bridge wider ones: under 4 m of it a hole
  0.3 m wide stops, one of 0.5 m runs. *Lower `adaptiveRatio` where sand runs out through the bottom.*
- **Water gets trapped under sand.** Sand that falls into water can close over some of it, and the water then holds the
  sand up. Sand that soaks traps little at the default spacing; dry sand, and finer spacing, trap more. *Let the sand
  soak, and lower `soakedFrictionAngle`, to 10 degrees.*
- **A damp wall in a pool is slow to fall.** It stands until most of it is full: about 16 seconds at 1 m/s for one 1.2 m
  wide, and over 40 for 2 m. *Raise the speed in `b2Liquid_SetSoaking`, or lower `cohesion`: 3 m/s, or half the
  cohesion, takes 5 seconds.*
- **Slow honey falls asleep.** Liquid slower than about 3 cm/s for half a second sleeps, so honey stops levelling out as a low
  mound, and a crate twice as dense as it stops sinking near the top. *Turn the liquid's sleep off with
  `b2Fluid_EnableSleep`, or lower `viscosity`.*
- **Crates on a tiled floor can sit unevenly in liquid**, where the tiles meet. *Use one shape, or a chain,
  for the floor.*
- **Bodies in tight containers report `submerged` loosely.** The surface is read from the liquid beside a
  body. *Leave about three particle spacings beside it if you rely on the value.*
- **Floating circles keep a slow spin**, since nothing slows the turn once they float. *Set `friction` to 0,
  or give the body some `angularDamping`.*
- **Liquid is a little springy and can lose height.** Deep liquid is squeezed by its own weight, and a
  spawned pool bobs before it rests. *Let a pool settle before the player sees it.*

## How it works

The method is double density relaxation (Clavet, Beaudoin and Poulin 2005, *Particle-based Viscoelastic Fluid
Simulation*, [doi:10.1145/1073368.1073400](https://doi.org/10.1145/1073368.1073400)), which also gives the
springs and the wet friction. Particle sizes follow Winchenbach, Hochstetter and Kolb 2017, *Infinite
Continuous Adaptivity for Incompressible SPH*,
[doi:10.1145/3072959.3073713](https://doi.org/10.1145/3072959.3073713), and adhesion follows Akinci, Akinci
and Teschner 2013, *Versatile Surface Tension and Adhesion for SPH Fluids*,
[doi:10.1145/2508363.2508395](https://doi.org/10.1145/2508363.2508395). fluidfun changes all three in places;
the comments in the source say where.
