# Liquids {#liquids}

This chapter covers using liquids: filling a world with them, how they and bodies act on each other,
asking where they are, and drawing them. [Tuning Liquids](@ref liquids_tuning) covers making a liquid
behave the way you want, performance, and what the method cannot do. Every call is described in full in
the [reference](@ref fluid).

A liquid is a crowd of particles. Each one pushes on its neighbours when they crowd together, pulls a
little when they thin out, and is pushed out of the shapes it runs into. The fluid runs inside
`b2World_Step`, at the end of each of the solver's sub-steps, on the world's
[workers](@ref multi). The same scene gives the same result at any worker count.

## Fluid, liquids and particles

There are three levels:

- A **fluid** belongs to a world, and a world has at most one. It holds the settings that everything
  shares, above all the particle size.
- A **liquid** is one material in the fluid, such as water or oil. A fluid holds up to
  `B2_MAX_LIQUIDS` of them, 64.
- **Particles** belong to a liquid. You spawn them by the shapeful and never create one by itself.

As with everything in Box2D, you fill in a definition that a function has initialized, and get an id
back:

```c
b2FluidDef fluidDef = b2DefaultFluidDef();
fluidDef.particleSpacing = 0.08f;
b2FluidId fluidId = b2CreateFluid( worldId, &fluidDef );

b2LiquidDef water = b2DefaultLiquidDef();
b2LiquidId waterId = b2CreateLiquid( fluidId, &water );

b2LiquidDef oil = b2MakeOilDef();
b2LiquidId oilId = b2CreateLiquid( fluidId, &oil );
```

Destroying the world destroys its fluid, with every liquid, particle and emitter in it. You can also use
`b2DestroyFluid` and `b2DestroyLiquid`.

In a large world, create all the liquids at the start. Creating or destroying one later wakes all the liquid in the
world, which can make the next steps many times slower. See
[Calls that wake the whole world](@ref waking-the-world).

If you did not keep the ids, `b2World_GetFluid`, `b2Fluid_GetLiquids` and `b2Fluid_GetEmitters` give them
again, and `b2Emitter_GetLiquid` tells which liquid an emitter pours. You need them after
[loading a snapshot](@ref recording-fluid-ids).

> [!important]
> Call the functions that change the fluid between steps, not from a callback during
> `b2World_Step`.

The particle spacing is the one choice to make early, since it cannot change later. It is the size of the
smallest drop and the narrowest gap liquid can flow through, and the cost grows fast as it shrinks. See
[performance](#performance).

## Filling the world

### Spawning

The spawn functions fill a shape with particles, all moving at the velocity you give, and return how many
they added:

```c
b2Liquid_SpawnBox( waterId, (b2Pos){ -4.0f, 0.0f }, (b2Pos){ 4.0f, 2.0f }, b2Vec2_zero );
b2Liquid_SpawnBox( oilId, (b2Pos){ -4.0f, 2.0f }, (b2Pos){ 4.0f, 2.5f }, b2Vec2_zero );

// A ball of water thrown sideways
b2Liquid_SpawnCircle( waterId, (b2Pos){ -2.0f, 5.0f }, 0.4f, (b2Vec2){ 3.0f, 0.0f } );
```

There are also `b2Liquid_SpawnCapsule`, `b2Liquid_SpawnPolygon` for a convex polygon, and `b2Liquid_SpawnOutline` for
any closed outline, such as a pool drawn to fit a valley or a cave:

```c
b2Pos pool[] = { { -4.0f, 2.0f }, { -3.0f, 0.5f }, { 0.0f, 1.2f }, { 2.0f, 0.3f }, { 4.0f, 2.0f } };
b2Liquid_SpawnOutline( waterId, pool, 5, b2Vec2_zero );
```

The corners go in order, clockwise or not, and may go in. The lines must not cross: `b2IsValidOutline` tells whether an
outline can be filled, so an editor can ask while one is being drawn. To leave an island dry, go in to it along a line,
round it the other way, and back out along the same line. The sample *Draw A Pool* draws outlines with the mouse.

A few things to know:

- **Spawning goes round shapes.** Points inside a solid shape, or very close to one, are left out. So
  create the bodies first, then spawn the pool over them. A chain has no inside, so liquid spawned beyond
  its front stays behind it: keep a pool's outline from reaching through one.
- **Spawning does not go round liquid.** Liquid spawned inside other liquid is crammed in, and bursts out
  in the next step. Spawn where there is none.
- **A large spawn costs time once**, in the next step, while its particles find their sizes. Spawn big
  pools while loading.

An editor can show what a spawn would add before it happens. Each spawn has a preview that takes the same shape,
changes nothing, and gives the positions the particles would get, with the gaps round bodies:

```c
b2Pos lower = { -4.0f, 0.0f }, upper = { 4.0f, 2.0f };
int count = b2Liquid_PreviewBox( waterId, lower, upper, NULL, 0 );
b2Pos* positions = malloc( count * sizeof( b2Pos ) );
b2Liquid_PreviewBox( waterId, lower, upper, positions, count );
// Draw a dot at each position. If the user agrees:
b2Liquid_SpawnBox( waterId, lower, upper, b2Vec2_zero );
```

The others are `b2Liquid_PreviewCircle`, `b2Liquid_PreviewCapsule`, `b2Liquid_PreviewPolygon` and
`b2Liquid_PreviewOutline`. They return how many particles the spawn would add, even when the array has room for
fewer. That number times 0.866 particleSpacing² is the area the liquid fills at rest. The next step after a
spawn merges particles away from the surface into fewer, larger ones, so the liquid soon has fewer particles
than the preview showed, but the same area.

To save liquid and make it again, in another world or a level file, read the particles and hand them to
`b2Liquid_SpawnParticles`:

```c
b2FluidParticles p = b2Fluid_GetParticles( fluidId );
b2FluidSprings s = b2Fluid_GetSprings( fluidId );
// Copy or save the arrays, then later:
b2ParticleSpawnDef def = b2DefaultParticleSpawnDef();
def.count = p.count;
def.positions = p.positions;
def.velocitiesX = p.velocitiesX;
def.velocitiesY = p.velocitiesY;
def.sizes = p.sizes;
// For sand
def.shearStresses = p.shearStresses;
def.wetness = p.wetness;
// For jelly, dough and other elastic liquids
def.ids = p.ids;
def.springsFormed = p.springsFormed;
def.springCount = s.count;
def.springs = s.springs;
b2Liquid_SpawnParticles( newJellyId, &def );
```

It puts the particles exactly where you say, inside shapes too, and keeps their sizes, so a settled pool comes
back settled. Pass null for the velocities to start at rest, and null for the sizes to use the particle
spacing. Give the new fluid the same particle spacing and the liquid the same settings: sizes the liquid
cannot have are refused. With several liquids, `p.liquids` says which particle belongs to which, and each
liquid takes its own call. Give each call all the springs: those between other particles are left out.

Sand holds its slopes by the shear stress in each particle. With it a settled pile comes back settled; without it
the pile slips a little before it holds again.

With their ids and springs, squeezed jelly still pulls back to the shape it had, dough keeps its own, and what
was cut stays cut. Leave the ids out and the particles are fresh liquid: they tie new springs where they are,
so jelly takes the shape it is given as its rest shape. To save a whole world, with bodies and ids, take a
[snapshot](@ref snapshots) instead.

### Emitters

An emitter is a tap: a line that liquid comes out of. The world steps it, so there is nothing to call each
frame.

```c
b2EmitterDef tap = b2DefaultEmitterDef();
tap.point1 = (b2Pos){ 2.0f, 6.0f };
tap.point2 = (b2Pos){ 2.5f, 6.0f };
tap.velocity = (b2Vec2){ 0.0f, -2.0f };
b2EmitterId tapId = b2CreateEmitter( waterId, &tap );
```

Only the part of the velocity that crosses the line carries liquid out. The flow, as area per second, is
that speed times the line's length: 1 m² a second here. Set `bodyId` to make the emitter ride a body, with
the points and velocity in the body's frame, for a hose or a sprinkler.

To turn a tap off and on, change its definition:

```c
b2EmitterDef closed = b2Emitter_GetDef( tapId );
closed.enabled = false;
b2Emitter_SetDef( tapId, &closed );
```

An emitter runs until you stop it. To pour a fixed amount, set `area`, in square metres: with 2 it pours 2 m²
and stops, short by less than one particle. `b2Emitter_GetDef` tells how much is left.

### Removing liquid

`b2Fluid_Remove` takes away the liquid inside a *region*: a box, a shape or a shape proxy. A drain is a
sensor shape that you empty before each step. Without one, a tap fills the world until the fluid reaches
`maxCapacity`.

```c
b2ShapeDef drainDef = b2DefaultShapeDef();
drainDef.isSensor = true;
b2Polygon drainBox = b2MakeOffsetBox( 0.5f, 0.25f, (b2Vec2){ 3.5f, 0.25f }, b2Rot_identity );
b2ShapeId drainId = b2CreatePolygonShape( groundId, &drainDef, &drainBox );

// Each frame, before b2World_Step. The null liquid id means every liquid.
b2Fluid_Remove( fluidId, b2_nullLiquidId, b2MakeShapeRegion( drainId ), FLT_MAX );
```

The last argument is the most to remove, as area, and it returns what went: particles, area and mass. Count
liquid by area, not by particles, since one deep in a pool can hold ten times as much as one at the surface.

It never takes more than you ask for, and it stops at the first particle too big for what is left. So to
drain slowly, carry what was not taken over to the next step, or a coarse particle can stop the drain for
good:

```c
owed += 0.5f * timeStep; // half a square metre a second
owed -= b2Fluid_Remove( fluidId, waterId, b2MakeShapeRegion( drainId ), owed ).area;
```

### Pumps

A pump is a drain that fills what an emitter pours from. Make the outlet with nothing in it:

```c
b2EmitterDef outlet = b2DefaultEmitterDef();
outlet.point1 = (b2Pos){ -4.0f, 8.0f };
outlet.point2 = (b2Pos){ -3.0f, 8.0f };
outlet.velocity = (b2Vec2){ 0.0f, -2.0f };
outlet.area = 0.0f;
b2EmitterId outletId = b2CreateEmitter( waterId, &outlet );
```

Then top it up from the sump before each step:

```c
const float pipe = 0.5f; // the most the pump holds, in square metres
b2EmitterDef outlet = b2Emitter_GetDef( outletId );
outlet.area += b2Fluid_Remove( fluidId, waterId, b2MakeShapeRegion( sumpId ), pipe - outlet.area ).area;
b2Emitter_SetDef( outletId, &outlet );
```

The outlet's length and velocity set the flow, 2 m² a second here. If the sump cannot keep up the stream
gets thinner, and stops when the sump is empty. No liquid is made or lost: what is missing from the world is
in the pipe. Make the pipe bigger than what the outlet pours in one step plus the coarsest particle in the
sump, or the pump falls behind or stops. The coarsest in the samples' sumps, up to 2.5 m deep, hold 0.09 m²
at the default spacing.

## Liquids and bodies

You do not have to do anything for bodies and liquid to act on each other. A body floats if its density is
below the liquid's and sinks if it is above: water's is 1, so a shape with a density of 0.5 floats about
half under. Liquid drags the bodies it flows past, and moving bodies push it aside.

### Which shapes and liquids collide

Liquids have category and mask bits, as shapes have in `b2Filter`, and the rule is the same: two things
collide when each one's mask includes the other's category. By default everything collides with everything.
This makes a grate that stops crates and lets liquid through:

```c
enum { liquidBit = 0x2 };
b2LiquidDef sludge = b2MakeSlimeDef();
sludge.categoryBits = liquidBit;
b2LiquidId sludgeId = b2CreateLiquid( fluidId, &sludge );

b2ShapeDef grateDef = b2DefaultShapeDef();
grateDef.filter.maskBits = B2_DEFAULT_MASK_BITS & ~(uint64_t)liquidBit;
b2Polygon grateBox = b2MakeOffsetBox( 1.0f, 0.05f, (b2Vec2){ 0.0f, 4.0f }, b2Rot_identity );
b2CreatePolygonShape( groundId, &grateDef, &grateBox );
```

Two liquids that do not collide pass through each other. Liquids have no group index.

### How surfaces hold liquid

Each liquid has `friction`, which slows it along every surface, and `adhesion`, which draws it to surfaces.
`b2Shape_SetLiquidAdhesion` scales the second for one shape. It starts at 1 for shapes on static and
kinematic bodies and at 0 for shapes on dynamic ones, since liquid that clings to a body also pulls on it.

### What the liquid did to a body

`b2Fluid_GetBodyState` tells you about the last step. Use it to slow a swimming character, or to play a
sound:

```c
b2FluidBodyState state = b2Fluid_GetBodyState( fluidId, crateId );
if ( state.inLiquid && state.submerged > 0.8f )
{
	// Mostly under. state.liquidId is the liquid it is in, and state.force how hard that pushes it.
}
```

`inLiquid` means liquid is within reach of the body, so it can be true a little before they touch.

### Water without particles {#flat-water}

Box2D can also float a shape without any liquid. `b2Shape_ApplyBuoyancy` pushes it up as if there were still
water below a flat surface that you describe. Nothing is simulated but the body, so it is very cheap, but the
water does not splash, flow or make way. Call it before every step:

```c
b2Vec2 up = { 0.0f, 1.0f };
b2Pos surface = { 0.0f, 2.0f };
b2Vec2 current = { 0.0f, 0.0f };
b2Shape_ApplyBuoyancy( crateShapeId, up, surface, 1.0f, current, 1.0f, 1.0f, false );
```

Use it for calm water, or water far from the player. Use a liquid where water should splash, pour or be
pushed around.

Do not use both on the same body in the same water. The liquid already lifts the body, so it would be lifted
twice. The function does not know about the liquid, and the liquid does not feel its push.

## Events

Liquid reaching or leaving a body, or a sensor shape, gives an event. They work like
[Box2D's other events](@ref events): read them after the step, and before the next one.

```c
b2FluidEvents events = b2Fluid_GetEvents( fluidId );
for ( int i = 0; i < events.bodyBeginCount; ++i )
{
	b2BodyId bodyId = events.bodyBeginEvents[i].bodyId;
	// splash!
}

for ( int i = 0; i < events.sensorBeginCount; ++i )
{
	b2ShapeId sensorId = events.sensorBeginEvents[i].sensorShapeId;
	b2LiquidId liquidId = events.sensorBeginEvents[i].liquidId;
	// this liquid reached this sensor
}
```

There are end events to match. The body, shape or liquid in an end event may have been destroyed, so check it with
`b2Body_IsValid`, `b2Shape_IsValid` or `b2Liquid_IsValid`.

A sensor begins and ends once for each liquid, so oil reaching a sensor that already holds water is an event too.
A body begins once, however many liquids it touches, and its event names the one it is mostly in.

A sensor begins with the first drop that enters it. To know when a bucket is full, ask how much it holds. This
bucket wants water, not oil:

```c
// The area each liquid in the sensor fills when still, in square metres
float water = b2Fluid_GetSensorArea( fluidId, bucketSensorId, waterId );
float oil = b2Fluid_GetSensorArea( fluidId, bucketSensorId, oilId );
if ( water > 0.9f * bucketArea && oil < 0.05f * water )
{
	// filled with water
}
```

The null liquid id gives all of them together. The step has already counted them, so ask as often as you like.

## Asking where the liquid is

These look through every particle, so call them a few times a frame, not hundreds:

```c
// How much water is in a box. The null liquid id counts every liquid.
b2FluidRegion box = b2MakeBoxRegion( (b2Pos){ -4.0f, 0.0f }, (b2Pos){ 0.0f, 3.0f } );
b2FluidAmount amount = b2Fluid_Measure( fluidId, waterId, box );
// amount.count, amount.area, amount.mass

// How high the liquid stands at x = 1
b2Pos surface;
if ( b2Fluid_GetSurfaceHeight( fluidId, (b2Pos){ 1.0f, 1.0f }, &surface ) )
{
	// the surface is at surface.y
}
```

Ray casts and overlap tests do not see liquid.

## Pushing the liquid

Three calls change the liquid's velocity directly. Each acts once, so a steady wind is a call before every
step. They push only the liquid: bodies feel it through the liquid that reaches them.

```c
// A fan: accelerate the liquid in a box upward at 20 m/s^2
float timeStep = 1.0f / 60.0f;
b2FluidRegion fan = b2MakeBoxRegion( (b2Pos){ -1.0f, 0.0f }, (b2Pos){ 1.0f, 3.0f } );
b2Fluid_Accelerate( fluidId, b2_nullLiquidId, fan, (b2Vec2){ 0.0f, 20.0f * timeStep } );

// A current: each step, move the liquid's velocity a tenth of the way to 2 m/s
b2Fluid_BlendVelocity( fluidId, b2_nullLiquidId, box, (b2Vec2){ 2.0f, 0.0f }, 0.1f );
```

`b2World_Explode` throws liquid as well as bodies. `b2Fluid_Explode` throws only the liquid. An explosion
throws the liquids whose category is in its `maskBits`.

## Drawing the liquid

fluidfun draws nothing. It gives you the liquid as filled shapes, ready for plain triangles, or as particles.

### As shapes

`b2Fluid_BuildSurface` joins the particles into smooth shapes, with no shader needed:

```c
b2FluidSurfaceDef def = b2DefaultFluidSurfaceDef();
b2FluidSurface surface = b2Fluid_BuildSurface( fluidId, &def );
for ( int i = 0; i < surface.partCount; ++i )
{
	// One part for each liquid
	b2FluidSurfacePart part = surface.parts[i];
	bool isOil = B2_ID_EQUALS( part.liquidId, oilId );
	DrawTriangles( surface.vertices + part.firstVertex, part.vertexCount, isOil );

	for ( int k = part.firstLoop; k < part.firstLoop + part.loopCount; ++k )
	{
		b2FluidSurfaceLoop loop = surface.loops[k];
		DrawClosedLine( surface.points + loop.firstPoint, loop.pointCount );
	}
}
```

The vertices of all liquids are one array, so they can go to the GPU in one copy. The outlines go
counter-clockwise around the liquid and clockwise around holes in it. Draw a line along them, shade the edge, or
pull them back into the screen to make the sides of a solid.

- **Give it the view.** Set `def.view` to what the camera sees, and liquid outside it costs next to nothing. In a
  large world set `def.origin` to the camera's position too: what comes back is relative to it.
- **Liquids drawn together share their edges**, with no gap between them. To draw liquids over each other, list
  each group in `def.liquids` and call once a group.
- **Leave sand out.** Its grains look better drawn one by one: see the next part.
- **`def.cellSize` trades smoothness for time.** Twice as large takes about a quarter of the time. The default is half
  of `particleSpacing`, the finest size.
- **For pools with adaptive sizes, set `def.cellsPerParticle` to 2.** Most of a deep pool's particles are coarser than
  `particleSpacing`, and this fits the cells to the typical one in the view, two across it. A pool of 12,500 particles
  took a third of the time, and looked the same. Pass the last surface's `cellSize` back in `def.lastCellSize`, one for
  each surface you draw, so that the cells do not flicker between two sizes:

  ```c
  def.cellsPerParticle = 2.0f;
  def.lastCellSize = m_cellSize; // zero at first
  b2FluidSurface surface = b2Fluid_BuildSurface( fluidId, &def );
  m_cellSize = surface.cellSize;
  ```

  Keep the default where single drops matter, as in spray: cells much larger than the finest drops miss some of them,
  which then blink as they fly. With uniform sizes it changes nothing.
- **Turn off what you do not use**, with `def.triangles` or `def.outlines`.
- **It lasts until the next call.** A step does not change it.

### As grains

Sand looks best drawn grain by grain. `b2Fluid_GetDrawParticles` writes what that needs into your buffer, 16 bytes a
particle, ready for the GPU as it is:

```c
b2FluidDrawDef def = b2DefaultFluidDrawDef();
def.origin = cameraPosition;
def.view = cameraView;
def.liquids = &sandId;
def.liquidCount = 1;
int count = b2Fluid_GetDrawParticles( fluidId, &def, mappedBuffer, capacity );
// draw count quads, each from one b2FluidDrawParticle
```

Each has a position, a size, and four numbers from 0 to 255: its liquid, its wetness, its speed, and `grain`, a random
number of its own that it keeps. How they look is up to you. A table with a row for each liquid holds what differs between
them, such as a dry and a wet colour:

```glsl
Look look = looks[liquid];
vec3 color = mix( look.dry, look.wet, wetness );
color *= 1.0 + look.graininess * ( grain - 0.5 );
color = mix( color, vec3( 1.0 ), look.foam * speed );
```

The same works for water, for foam or drops over the shapes above.

### Only when it changes

Liquid at rest sleeps, and its picture stays the same. `b2Fluid_GetChangeCount` tells you when it does not:

```c
uint64_t changes = b2Fluid_GetChangeCount( fluidId );
if ( changes != drawnChanges )
{
	drawnChanges = changes;
	// build the surface or fill the buffer again
}
```

If you give a view, do it again when the view changes too.

### As particles

For everything else a particle has, `b2Fluid_GetParticles` gives you the fluid's own arrays, with no copy:

```c
b2FluidParticles particles = b2Fluid_GetParticles( fluidId );
for ( int i = 0; i < particles.count; ++i )
{
	b2Pos center = particles.positions[i];
	float diameter = particles.sizes[i];
	bool isOil = particles.liquids[i] == b2Liquid_GetIndex( oilId );
	DrawParticle( center, diameter, isOil );
}
```

`liquids[i]` is a number, not an id, and a destroyed liquid leaves a gap in the numbers until another takes
its place. So the liquids `b2Fluid_GetLiquids` lists are not numbered by their place in the list. To go from
a particle to its liquid, fill a table:

```c
b2LiquidId list[B2_MAX_LIQUIDS], byIndex[B2_MAX_LIQUIDS] = { 0 };
int liquidCount = b2Fluid_GetLiquids( fluidId, list, B2_MAX_LIQUIDS );
for ( int i = 0; i < liquidCount; ++i )
{
	byIndex[b2Liquid_GetIndex( list[i] )] = list[i];
}
// Particle i belongs to byIndex[particles.liquids[i]]
```

- **Use each particle's size.** Particles deep in a pool are several times larger than those at the
  surface. Drawn all the same size, deep liquid looks full of holes.
- **Circles leave gaps.** Circles of exactly `sizes[i]` only touch. For a solid look, draw the liquid as shapes, as
  above. With a shader you can do the same on the GPU: draw each particle as a soft blob larger than its size, add the blobs
  up in a texture, and cut the result off at a threshold.
- **The arrays last until the next step**, or until a call that changes the fluid. Read them again after
  either.
- **Indices do not last.** Particles change order every step. To follow one, for a trail or to smooth its
  motion between steps, use `ids[i]`. Particles also split and merge, so an id can appear or go.

## Recording

[Recordings](@ref recording) and snapshots include the fluid, and the replay viewer draws it. A recording is
the best thing to attach to a bug report.
