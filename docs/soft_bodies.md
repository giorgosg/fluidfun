# Soft bodies {#soft_bodies}

A soft body is an elastic solid: it bends and squashes, and comes back to the shape it was made in. It is a dynamic body whose
shapes are triangles that move on their own, so it collides with Box2D's shapes, with other soft bodies and with
[liquid](@ref liquids), and needs no fluid in the world.

```c
#include "box2d/soft_body.h"

b2Pos corners[] = { { 0.0f, 3.0f }, { 1.0f, 3.0f }, { 1.0f, 4.0f }, { 0.0f, 4.0f } };
b2SoftBodyDef def = b2DefaultSoftBodyDef();
def.points = corners;
def.count = 4;
b2BodyId softId = b2CreateSoftBody( worldId, &def );
```

The outline can be of any shape whose lines do not cross. `b2CreateSoftBody` cuts it into triangles of about `triangleSize`.

## How it bends {#soft-bodies-settings}

- `stiffness` pulls the whole body back to its shape. Lower it for one that bends from end to end: a long beam needs less
  than 100 to bend at all.
- `firmness` pulls each triangle back to its own shape, and twenty times as hard to its own area. Lower it for one that
  dents where it is touched.
- `damping` is how soon a wobble dies out. It does not slow the body's motion, which
  `b2Body_SetLinearDamping` and `b2Body_SetAngularDamping` do, as for any body.
- `triangleSize` is how finely it bends. Smaller triangles cost more.

Change the first three later with `b2SoftBody_SetElasticity`. The samples under *Soft Body* show what they do, in water, as
beams, on joints, as a car's tires and as elastics.

## It is a body {#soft-bodies-body}

The id is a `b2BodyId`, and Box2D's calls work on it: forces and impulses, gravity scale, transform, velocity,
joints, mass, sleep, user data, queries, and `b2DestroyBody`. Filters, friction and density are its shapes', which
`b2Body_GetShapes` lists. Liquid carries it and it pushes on liquid
as any body. Liquid that ends up inside leaves by the nearest point of the outline.

Its transform is the best fit of its undeformed shape to where its corners are now. Use it to attach what should not bend, such as a face:

```c
b2WorldTransform place = b2Body_GetTransform( softId );
```

A hinge (`b2RevoluteJoint`) holds the spot it is anchored at, which bends and stretches with the rest. So a long thin soft body
between two hinges is an elastic, or a rope if it is firmer, and can carry many times its own weight. The hinge's motor, limits
and spring go by the best fit, and so does a hinge anchored outside the outline, such as in the hollow of a C. Every other joint
holds the whole body by its best fit, as a tire on a wheel joint.

## Drawing it {#soft-bodies-drawing}

```c
int count = b2SoftBody_GetOutline( softId, NULL, 0 ); // stays the same while the soft body lives
b2SoftBody_GetOutline( softId, points, count );
```

To put a texture on it, draw its triangles. Their corners keep their order, so what `b2SoftBody_GetPoints` gives right
after `b2CreateSoftBody` can be the texture's coordinates:

```c
int pointCount = b2SoftBody_GetPoints( softId, points, pointCapacity );
int indexCount = b2SoftBody_GetTriangles( softId, indices, indexCapacity );
```

## What to know {#soft-bodies-limits}

- **Soft bodies report no contacts.** There are no contact or hit events, and custom filter, pre-solve and restitution
  callbacks are not called. Sensors and queries see them.
- **They have no restitution or rolling resistance.** What bounces is their elasticity.
- **Motion locks act on the body alone,** so its corners can still move along a locked axis.
- **It stays dynamic.** `b2Body_SetType` does nothing to a soft body.
- **One that is very soft can be pulled into a wall.** Triangles that are pressed flat or turned inside out touch nothing until
  they turn back, as contacts would hold them so. At a tenth of the default firmness or less, a mouse joint that pulls
  with a hundred times its weight can drag corners through. *Limit the joint's force, or raise `firmness`.*
- **Too soft, it cannot carry itself.** With a `firmness` under about 1000 it folds up under its own weight, and in a
  pile sooner. The same firmness carries less with smaller triangles. *Raise `firmness` for one that is taller or finer.*
- **A heavy body can press one through a thin shelf,** thinner than its triangles. *Make the shelf thicker.*
- **Hooked on a thin bar, one can jump off it at 20 m/s.** *Use a thicker bar, or smaller triangles.*
- **A round one can roll a little by itself.** It sags more at some angles than at others, and rolls to where it lies lowest:
  a disc 70 cm across, about half a metre in five seconds, and then it sleeps.

- **How far one stretches goes by its mass.** A soft body's pulls are in proportion to its mass, so at the same `firmness` a
  thicker or denser elastic stretches less under the same load. *For a light body that carries a lot, raise `firmness`, and
  after about 100,000 the number of sub-steps.*

## Where it comes from {#soft-bodies-papers}

Pulling points to a rigid fit of their shape is from Müller, Heidelberger, Teschner and Gross 2005, *Meshless Deformations
Based on Shape Matching*, [doi:10.1145/1073204.1073216](https://doi.org/10.1145/1073204.1073216). The step that restores a
triangle's area, and the damping, are from Müller, Heidelberger, Hennix and Ratcliff 2007, *Position Based Dynamics*,
[doi:10.1016/j.jvcir.2007.01.005](https://doi.org/10.1016/j.jvcir.2007.01.005). The rest, and how soft bodies meet other things,
is fluidfun's own; the comments in `src/soft_body.c` say how.
