# Performance {#liquids_performance}

A liquid's cost follows the number of awake particles, and three things set it: how many particles the
liquid needs, how many workers step it, and how much of it is asleep. For the settings that change these,
see [Tuning Liquids](@ref liquids_tuning).

As a guide, the Tank sample, a dam break with floating crates and about 4000 particles, takes 4.3 ms a step
on one worker and 2.1 ms on six.

## How it scales

A column of water falls in a tank and spreads into a pool five times as wide as it is deep. The times are the
mean of the steps over the first 4 seconds, while the liquid is moving.

The library makes particles finer near the surface and near shapes, and coarser with depth. So "default
sizes" holds the same water in far fewer particles than "one size" does, which is `adaptiveRatio` set to 1. In
brackets is how many particles it has after 4 seconds.

![Step time against particles spawned](images/performance.svg)

| Particles spawned | One size, 1 worker | One size, 6 workers | Default sizes, 1 worker | Default sizes, 6 workers |
|---|---|---|---|---|
| 2,000 | 1.36 | 0.83 | 0.80 (603) | 0.65 |
| 5,000 | 3.19 | 1.24 | 1.33 (1,154) | 0.87 |
| 10,000 | 6.24 | 2.01 | 2.09 (1,854) | 1.20 |
| 20,000 | 12.41 | 3.51 | 3.32 (3,057) | 1.53 |
| 50,000 | 32.77 | 8.25 | 5.89 (5,477) | 2.39 |

Times are in ms a step. Default sizes gain the most in deep, wide pools. Small containers are nearly all
surface and gain little.

## Liquid at rest

Still liquid falls asleep and costs almost nothing. Once the pool of 10,000 above has settled, a step takes
0.19 ms on one worker and 0.14 ms on six. Anything that keeps the liquid moving, such as a running emitter or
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
| `b2Fluid_EnableSleep`, `b2World_EnableSleeping` | when sleep is turned off |

For example, 60 pools with 43,000 particles in all, everything asleep, take 1.4 ms a step on four workers. After one
`b2CreateLiquid` a step takes 20 ms, and the last of the liquid falls asleep only 30 seconds later. Spawning a drop
into one of the pools instead wakes about 1,100 particles, and a step takes 4.4 ms.

So in a large world:

- **Create every liquid at the start**, with its settings, cohesion and soaking, also those you need only later. A
  liquid without particles costs next to nothing. A fluid holds up to 16.
- **Bring a liquid in by spawning it.** Spawning wakes only the liquid near the new particles.
- **Take a liquid out with `b2Fluid_Remove`**, and keep the empty liquid for the next time. It wakes the liquid in a
  box around all that one call removed, so remove liquid that lies in several places with a call for each.
- **Do not change settings every step**, as to fade a density. While the waxes of the *Lava Lamp* sample swap, no
  liquid in its world can sleep.

## Bodies in the liquid

Particles near a body stay fine, so bodies add particles. With 20 crates dropped into the pool of 10,000, the
default sizes keep 3,522 particles instead of 1,854, and a step takes 4.34 ms on one worker while it moves.
Once settled, it takes 0.39 ms.

## Against LiquidFun

[LiquidFun](https://github.com/google/liquidfun) is Google's particle liquid for Box2D 2.3. It runs on one
thread, and its SIMD code is written only for ARM's NEON, so on x86 it runs without SIMD. The scene above was
built in both. Both liquids rest 0.08 m apart, and LiquidFun takes 3 particle iterations, what its
`b2CalculateParticleIterations` recommends for this scene.

| Particles spawned | LiquidFun | fluidfun, one size, 1 worker | fluidfun, default sizes, 1 worker | fluidfun, default sizes, 6 workers |
|---|---|---|---|---|
| 2,000 | 0.78 | 1.36 | 0.80 | 0.65 |
| 5,000 | 1.95 | 3.19 | 1.33 | 0.87 |
| 10,000 | 4.08 | 6.24 | 2.09 | 1.20 |
| 20,000 | 8.35 | 12.41 | 3.32 | 1.53 |
| 50,000 | 22.16 | 32.77 | 5.89 | 2.39 |

- **With the same particles on one thread, LiquidFun is faster**: fluidfun takes 1.5 to 1.7 times as
  long. Part of that is that fluidfun takes 4 substeps a step and LiquidFun 3 iterations. At 3 substeps, fluidfun
  takes 1.14 to 1.37 times as long.
- **With default sizes**, fluidfun on one worker is level with LiquidFun at 2,000 particles, and 3.8 times
  as fast at 50,000. On six workers it is 1.2 to 9.3 times as fast.
- **At rest**, LiquidFun has no sleep for particles, so the settled pool of 10,000 still takes 4.25 ms a
  step, against fluidfun's 0.19 ms.
- **With the 20 crates**, while the liquid moves, LiquidFun takes 4.82 ms a step and fluidfun's default
  sizes 4.34 ms.

The two are different methods and do not give the same liquid: they settle to different depths and push
bodies differently. So these compare the cost of the same scene, not of the same result.

## How it was measured

- **Versions:** fluidfun main in December 2026, after v3.3.0.0-beta.1, and LiquidFun's latest source
  (commit 7f20402).
- **Build:** both built with GCC 15.2 at `-O3 -DNDEBUG`, and fluidfun as a Release build. Building
  LiquidFun with `-march=native` gained it 0 to 3%.
- **Machine:** a six-core x86 desktop processor from 2018, with AVX2, on Linux, otherwise idle.
- **Timing:** 60 steps a second; fluidfun at its default 4 substeps. Each time is the median of three runs,
  run in turn, of the mean step over the first 4 seconds. The settled times are over seconds 28 to 30.
- **Liquid:** LiquidFun's default particle flags (no viscous or tensile flags, which cost it 7 to 15% more),
  and fluidfun's default water.

A faster processor makes every number smaller. Compare the numbers with each other, not with your own timings.
