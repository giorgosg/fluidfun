# Performance {#liquids_performance}

A liquid's cost follows the number of awake particles, and three things set it: how many particles the
liquid needs, how many workers step it, and how much of it is asleep. For the settings that change these,
see [Tuning Liquids](@ref liquids_tuning).

As a guide, the Tank sample, a dam break with floating crates and about 4000 particles, takes 3.7 ms a step
on one worker and 1.6 ms on six.

## How it scales

A column of water falls in a tank and spreads into a pool five times as wide as it is deep. The times are the
mean of the steps over the first 4 seconds, while the liquid is moving.

The library makes particles finer near the surface and near shapes, and coarser with depth. So "default
sizes" holds the same water in far fewer particles than "one size" does, which is `adaptiveRatio` set to 1. In
brackets is how many particles it has after 4 seconds.

![Step time against particles spawned](images/performance.svg)

| Particles spawned | One size, 1 worker | One size, 6 workers | Default sizes, 1 worker | Default sizes, 6 workers |
|---|---|---|---|---|
| 2,000 | 1.27 | 0.72 | 0.73 (605) | 0.60 |
| 5,000 | 3.13 | 1.17 | 1.18 (1,136) | 0.72 |
| 10,000 | 5.73 | 1.97 | 1.91 (1,862) | 0.97 |
| 20,000 | 11.89 | 3.29 | 2.96 (3,118) | 1.36 |
| 50,000 | 31.49 | 7.93 | 5.25 (5,510) | 1.98 |

Times are in ms a step. Default sizes gain the most in deep, wide pools. Small containers are nearly all
surface and gain little.

### One adaptive liquid slows the others {#mixed-sizes}

**As soon as one liquid in a fluid has an `adaptiveRatio` above 1, all the liquid in that fluid takes about 25% longer to
step**, also liquid of one size, since every pass then reads each particle's size. It does not matter how little of the
adaptive liquid there is, or if it has no particles yet. Destroying it or setting its ratio to 1 does not help: the fluid
stays slower until you make it again.

**All ready-made liquids have adaptive sizes, apart from honey and jelly.** So one drop of default water is enough.

A second liquid has a cost of its own, about 20%, whatever its sizes and also without particles, since each pair of
particles then looks up how their two liquids act on each other.

Adaptive sizes more than make up for their cost when enough of the liquid has them. Here 30 m of still water, 4 m deep
and all awake, is split between a pool of adaptive sizes and a pool of one size:

| Share with adaptive sizes | Particles | 1 worker | 6 workers |
|---|---|---|---|
| none, all one liquid | 22,745 | 11.6 | 3.1 |
| none, two liquids | 22,598 | 13.8 | 3.7 |
| 5% | 21,988 | 17.0 | 4.7 |
| 20% | 19,100 | 15.0 | 4.2 |
| 30% | 17,119 | 13.7 | 3.9 |
| 40% | 15,183 | 11.8 | 3.6 |
| 50% | 13,208 | 10.2 | 3.3 |
| 75% | 8,381 | 6.6 | 2.2 |
| all | 3,588 | 2.8 | 1.0 |

Times are in ms a step. Against two liquids of one size it breaks even at about a third. In pools 1 and 2 m deep that is
between 30% and half. So:

- **Use adaptive sizes when they cover about half of the liquid or more**, by area. Deep, wide pools gain the most.
- **With much less than that, set `tuning.adaptiveRatio` to 1 in every liquid of the fluid**, before you create it.

## Liquid at rest

Still liquid falls asleep and costs almost nothing. Once the pool of 10,000 above has settled, a step takes
0.21 ms on one worker and 0.16 ms on six. Anything that keeps the liquid moving, such as a running emitter or
a body pushing through it, keeps the liquid near it awake.

### Calls that wake the whole world {#waking-the-world}

Some calls wake **every particle of every liquid in the world**, however far away. If you keep most of a large world
asleep so that a step stays cheap, plan around them: after one such call, the steps cost what they would with all of
it moving. The more liquid you had asleep, the longer those steps take, and it needs at least half a second, often
much longer, to fall asleep again.

| Call | Wakes everything |
|---|---|
| `b2CreateLiquid`, `b2DestroyLiquid` | always, also for a liquid with no particles |
| `b2Liquid_SetDef` | always, also with the same settings |
| `b2Liquid_SetCohesionBetween`, `b2Liquid_SetSoaking` | when the value changes |
| `b2Shape_SetLiquidAdhesion` | when the value changes |
| `b2Fluid_SetAdaptiveDepth`, `b2Fluid_SetAdaptiveFullBox` | when the value changes |
| `b2World_SetGravity` | when the value changes |
| `b2Fluid_EnableSleep`, `b2World_EnableSleep` | when sleep is turned off |

For example, 60 pools with 43,000 particles in all, everything asleep, take 1.4 ms a step on four workers. After one
`b2CreateLiquid` a step takes 20 ms, and the last of the liquid falls asleep only 30 seconds later. Spawning a drop
into one of the pools instead wakes about 1,100 particles, and a step takes 4.4 ms.

So in a large world:

- **Create every liquid at the start**, with its settings, cohesion and soaking, also those you need only later. A
  liquid without particles costs next to nothing, apart from the second one and the first with
  [adaptive sizes](#mixed-sizes). A fluid holds up to 64.
- **Bring a liquid in by spawning it.** Spawning wakes only the liquid near the new particles.
- **Take a liquid out with `b2Fluid_Remove`**, and keep the empty liquid for the next time. It wakes the liquid in a
  box around all that one call removed, so remove liquid that lies in several places with a call for each.
- **Do not change settings every step**, as to fade a density. While the waxes of the *Lava Lamp* sample swap, no
  liquid in its world can sleep.

## Bodies in the liquid

Particles near a body stay fine, so bodies add particles. With 20 crates dropped into the pool of 10,000, the
default sizes keep 3,474 particles instead of 1,848, and a step takes 3.91 ms on one worker while it moves.
By 45 seconds it is all asleep, and a step takes 0.39 ms.

Floating bodies can keep a pool awake longer than it would be alone. Of 28 such pools, with 4 to 23 crates, 23 were
asleep after 45 seconds. In the others the liquid went on moving slowly under the crates, and a step costs as much as
while it moves.

## Against LiquidFun

[LiquidFun](https://github.com/google/liquidfun) is Google's particle liquid for Box2D 2.3. It runs on one
thread, and its SIMD code is written only for ARM's NEON, so on x86 it runs without SIMD. The scene above was
built in both. Both liquids rest 0.08 m apart, and LiquidFun takes 3 particle iterations, what its
`b2CalculateParticleIterations` recommends for this scene.

| Particles spawned | LiquidFun | fluidfun, one size, 1 worker | fluidfun, one size, 6 workers | fluidfun, default sizes, 1 worker | fluidfun, default sizes, 6 workers |
|---|---|---|---|---|---|
| 2,000 | 0.76 | 1.27 | 0.72 | 0.73 | 0.60 |
| 5,000 | 2.05 | 3.13 | 1.17 | 1.18 | 0.72 |
| 10,000 | 4.19 | 5.73 | 1.97 | 1.91 | 0.97 |
| 20,000 | 8.96 | 11.89 | 3.29 | 2.96 | 1.36 |
| 50,000 | 23.46 | 31.49 | 7.93 | 5.25 | 1.98 |

- **With the same particles on one thread, LiquidFun is faster**: fluidfun takes 1.3 to 1.7 times as
  long. Part of that is that fluidfun takes 4 substeps a step and LiquidFun 3 iterations. At 3 substeps, fluidfun
  takes 1.04 to 1.32 times as long.
- **With the same particles on six workers**, fluidfun is level with LiquidFun's one thread at 2,000 particles, 1.8 times
  as fast at 5,000 and 3 times as fast at 50,000.
- **With default sizes**, fluidfun on one worker is level with LiquidFun at 2,000 particles, and 4.5 times
  as fast at 50,000. On six workers it is 1.3 to 12 times as fast.
- **At rest**, LiquidFun has no sleep for particles, so the settled pool of 10,000 still takes 4.68 ms a
  step, against fluidfun's 0.21 ms.
- **With the 20 crates**, while the liquid moves, LiquidFun takes 5.13 ms a step and fluidfun's default
  sizes 3.91 ms.

The two are different methods and do not give the same liquid: they settle to different depths and push
bodies differently. So these compare the cost of the same scene, not of the same result.

## How it was measured

- **Versions:** fluidfun main on 27 December 2026 (commit b84dee9e, and for the crates also
  [#146](https://github.com/giorgosg/fluidfun/pull/146)), and LiquidFun's latest source (commit 7f20402).
- **Build:** both built with GCC 15.2 at `-O3 -DNDEBUG`, and fluidfun as a Release build. Building
  LiquidFun with `-march=native` gained it 0 to 3%.
- **Machine:** a six-core x86 desktop processor from 2018, with AVX2, on a Linux desktop. Runs during which
  other programs used more than 1.5 cores were repeated.
- **Timing:** 60 steps a second; fluidfun at its default 4 substeps. Each time is the median of three runs,
  run in turn, of the mean step over the first 4 seconds. The settled times are over seconds 28 to 30.
- **Adaptive beside one size:** with [#184](https://github.com/giorgosg/fluidfun/pull/184), over seconds 5 to 6.5 with
  sleep off, medians of five runs, on 1 January 2027.
- **Liquid:** LiquidFun's default particle flags (no viscous or tensile flags, which cost it 7 to 15% more),
  and fluidfun's default water.

A faster processor makes every number smaller. Compare the numbers with each other, not with your own timings.
