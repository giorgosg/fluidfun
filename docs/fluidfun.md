# fluidfun

fluidfun is a fork of [Box2D](https://box2d.org) v3 with particle liquids. Liquids run inside the
world's step, on its worker threads. Bodies float, sink, push the liquid, and are pushed and dragged
by it.

> [!important]
> fluidfun is early: there is no release, and the API will still change. It is not part of Box2D and
> is not made by its author.

[Try the demos](https://giorgosg.github.io/fluidfun/) in your browser.

## A first pool

A world has one fluid, which holds all of its liquids. Create the fluid, add a liquid, and spawn
some of it. `b2World_Step` then steps it with the bodies.

```c
#include "box2d/fluidfun.h"

b2FluidDef fluidDef = b2DefaultFluidDef();
b2FluidId fluidId = b2CreateFluid( worldId, &fluidDef );

b2LiquidDef water = b2DefaultLiquidDef();
b2LiquidId waterId = b2CreateLiquid( fluidId, &water );
b2Liquid_SpawnBox( waterId, (b2Pos){ -4.0f, 0.1f }, (b2Pos){ 4.0f, 3.0f }, b2Vec2_zero );

b2World_Step( worldId, 1.0f / 60.0f, 4 );
```

The liquid does not draw itself. Read the particles after each step and draw them your way:

```c
b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
for ( int i = 0; i < particles.count; ++i )
{
	// draw a particle at particles.positions[i], particles.sizes[i] across
}
```

The pool needs walls and a floor to stand in, made from shapes as for bodies.

## The liquids manual

- [Liquids](@ref liquids): spawning, taps and drains, floating bodies, events, and drawing.
- [Tuning Liquids](@ref liquids_tuning): choosing a liquid, what each setting is for, performance, and
  known limitations.
- [Reference](@ref fluid): every function and setting.

## Building it into your project

Only the CMake build includes the liquids. The library builds and installs as `fluidfun`, so it can
sit next to a stock Box2D:

```cmake
include(FetchContent)
FetchContent_Declare(
	fluidfun
	GIT_REPOSITORY https://github.com/giorgosg/fluidfun.git
	GIT_TAG main
)
FetchContent_MakeAvailable(fluidfun)

target_link_libraries(your_target PRIVATE fluidfun::fluidfun)
```

Built this way the header is `box2d/fluidfun.h`. An installed copy, found with
`find_package(fluidfun)`, has it as `fluidfun/fluidfun.h`.

There is no release to name yet, so pin `GIT_TAG` to a commit to keep the API from changing under
you. An application links fluidfun in place of Box2D, not both: fluidfun contains all of Box2D.

## The Box2D manual

Everything in Box2D works as it does without liquid. Its manual is included here, starting with the
[overview](@ref overview), and is by Erin Catto. Where it says Box2D, the same holds for fluidfun,
except where to ask: please report problems with fluidfun, or with the liquids, to
[fluidfun's issues](https://github.com/giorgosg/fluidfun/issues) and not to Box2D's.

## License

MIT, as Box2D. Box2D is by Erin Catto.
