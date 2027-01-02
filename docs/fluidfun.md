# fluidfun

fluidfun is a fork of [Box2D](https://box2d.org) v3 with particle liquids. Liquids run inside the
world's step, on its worker threads. Bodies float, sink, push the liquid, and are pushed and dragged
by it.

> [!important]
> fluidfun is early: its releases are betas, and the API will still change. It is not part of Box2D and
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

Or let `b2Fluid_BuildSurface` turn them into smooth filled shapes, as triangles and outlines
([Drawing the liquid](@ref liquids)).

The pool needs walls and a floor to stand in, made from shapes as for bodies.

## The liquids manual

- [Liquids](@ref liquids): spawning, taps and drains, floating bodies, events, and drawing.
- [Soft bodies](@ref soft_bodies): elastic solids that come back to their shape.
- [Tuning Liquids](@ref liquids_tuning): choosing a liquid, what each setting is for, performance, and
  known limitations.
- [Performance](@ref liquids_performance): what a step costs, from 2,000 to 50,000 particles, and
  against LiquidFun.
- [Reference](@ref fluid): every function and setting.

## Building it into your project

The CMake, Zig and Swift builds all include the liquids, though the Zig module covers only
`box2d.h`: import `fluidfun.h` yourself there. With CMake the library builds and installs as `fluidfun`, so it can
sit next to a stock Box2D:

```cmake
include(FetchContent)
FetchContent_Declare(
	fluidfun
	GIT_REPOSITORY https://github.com/giorgosg/fluidfun.git
	GIT_TAG v3.3.0.0-beta.1
)
FetchContent_MakeAvailable(fluidfun)

target_link_libraries(your_target PRIVATE fluidfun::fluidfun)
```

Built this way the header is `box2d/fluidfun.h`. An installed copy, found with
`find_package(fluidfun)`, has it as `fluidfun/fluidfun.h`.

The API will still change between releases, so name one in `GIT_TAG` rather than `main`.

An application links fluidfun in place of Box2D, not both: fluidfun contains all of Box2D.

## Versions {#fluidfun-versions}

A fluidfun version is the Box2D version it is built on, then a number of its own: 3.3.0.0 is the first
fluidfun on Box2D 3.3.0, 3.3.0.1 the next. To move a project from Box2D to fluidfun, take the fluidfun
whose first three numbers are the Box2D you have.

A release ending in `-beta` is built on Box2D's `main` before that Box2D version is out, so it can lack
some of what the finished version has. Its release notes name the Box2D commit. `v3.3.0.0-beta.1` is the
first; 3.3.0.0 itself follows once Box2D 3.3.0 is out and merged.

`b2GetVersion()` gives the Box2D version, as it does in Box2D, and `B2_FLUIDFUN_VERSION` is the
fourth number:

```c
b2Version version = b2GetVersion();
printf("fluidfun %d.%d.%d.%d\n", version.major, version.minor, version.revision, B2_FLUIDFUN_VERSION);
```

A beta gives the same numbers as the release it leads to. The fourth number does not say how much changed: it can be a fix or a change to the liquids' API.
Zig and the Swift package manager only take versions of three numbers, so there name a commit instead.

## The Box2D manual

Everything in Box2D works as it does without liquid. Its manual is included here, starting with the
[overview](@ref overview), and is by Erin Catto. Where it says Box2D, the same holds for fluidfun,
except where to ask: please report problems with fluidfun, or with the liquids, to
[fluidfun's issues](https://github.com/giorgosg/fluidfun/issues) and not to Box2D's.

## License

MIT, as Box2D. Box2D is by Erin Catto.
