// SPDX-License-Identifier: MIT
// Creating a liquid, its settings, what it reports, and the order of passes in each substep.
#include "fluid_internal.h"

#include "bitset.h"
#include "body.h"

#include "core.h"
#include "fluid.h"
#include "physics_world.h"
#include "platform.h"
#include "recording.h"
#include "shape.h"

b2LiquidDef b2DefaultLiquidDef( void )
{
	b2LiquidDef def = { 0 };
	def.density = 1.0f;
	def.tuning.stiffness = 0.035f;
	def.tuning.nearStiffness = 0.09f;
	def.tuning.tensilePressure = 0.5f;
	def.cohesion = 0.02f;
	def.adhesion = 0.02f;
	def.viscosity = 0.5f;
	def.friction = 0.1f;
	def.gravityScale = 1.0f;
	def.tuning.buoyancyAssist = 1.0f;
	def.tuning.addedMass = 1.0f;
	def.springStiffness = 0.0f;
	def.plasticity = 0.5f;
	def.yieldRatio = 0.1f;
	def.formSpringsAfterSpawn = true;
	def.tuning.adaptiveRatio = 10.0f;
	def.tuning.adaptiveSpeed = 0.0f;
	def.tuning.adaptiveTolerance = 0.3f;
	def.tuning.adaptiveLimit = 3.0f;
	def.tuning.adaptiveRate = 1.5f;
	def.tuning.spawnSpacing = 1.09f;
	def.tuning.shearStiffness = 0.3f;
	def.categoryBits = B2_DEFAULT_CATEGORY_BITS;
	def.maskBits = B2_DEFAULT_MASK_BITS;
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

// The values the sample scenes use for these liquids. Those with cohesion of their own keep adhesion 0.05, water's
// until 2026-11-30, when water's was halved with its cohesion at 0.02 (findings section 90). Both were half these
// until adhesion's scale was derived, at half the old one (box2d-fluids findings section 106).
// Cohesion packs a liquid tighter at rest, so each spawns at the spacing that keeps a 1, 3 and 10 m pool's level within
// about 1.5%; at water's 1.09 oil and mercury sank 7-8%, honey 14-18% and slime 16-22% as they settled (box2d-fluids
// findings section 104)
b2LiquidDef b2MakeOilDef( void )
{
	b2LiquidDef def = b2DefaultLiquidDef();
	def.density = 0.6f;
	def.cohesion = 0.1f;
	def.adhesion = 0.05f;
	def.tuning.spawnSpacing = 1.045f;
	return def;
}

b2LiquidDef b2MakeHoneyDef( void )
{
	b2LiquidDef def = b2DefaultLiquidDef();
	def.density = 1.4f;
	def.cohesion = 0.2f;
	def.adhesion = 0.05f;
	def.friction = 0.85f;
	def.kinematicViscosity = 1.0f * b2_lengthUnitsPerMeter * b2_lengthUnitsPerMeter;
	// Uniform sizes: coarse particles cannot settle into place in liquid this thick, and a 3 m pool stood 15% too high
	// (box2d-fluids findings section 165)
	def.tuning.adaptiveRatio = 1.0f;
	def.tuning.spawnSpacing = 0.99f;
	return def;
}

b2LiquidDef b2MakeMercuryDef( void )
{
	b2LiquidDef def = b2DefaultLiquidDef();
	def.density = 13.6f;
	def.cohesion = 0.1f;
	def.adhesion = 0.05f;
	def.tuning.spawnSpacing = 1.045f;
	return def;
}

b2LiquidDef b2MakeSlimeDef( void )
{
	b2LiquidDef def = b2DefaultLiquidDef();
	def.cohesion = 0.25f;
	def.adhesion = 0.05f;
	def.viscosity = 10.0f;
	def.friction = 0.5f;
	def.tuning.spawnSpacing = 0.97f;
	return def;
}

b2LiquidDef b2MakeJellyDef( void )
{
	b2LiquidDef def = b2DefaultLiquidDef();
	def.springStiffness = 10000.0f;
	def.plasticity = 0.0f;
	// Springs only from the spawn, so it pulls back to the shape it spawned with: forming new springs while a crate
	// squeezed it left a dent 0.17 m deep (findings section 58)
	def.formSpringsAfterSpawn = false;
	// Uniform sizes: a particle that splits starts with no springs and forms them where it is, so splits while it is
	// squeezed would record the squeeze again
	def.tuning.adaptiveRatio = 1.0f;
	return def;
}

b2LiquidDef b2MakeDoughDef( void )
{
	// Forms springs after spawn, as the default does: without, springs that stretch to the interaction radius go for good, and in 30 s
	// half the dough's were gone and it spread like a liquid (findings section 58)
	b2LiquidDef def = b2DefaultLiquidDef();
	def.springStiffness = 10000.0f;
	def.plasticity = 1.0f;
	def.yieldRatio = 0.1f;
	return def;
}

b2LiquidDef b2MakeSandDef( void )
{
	b2LiquidDef def = b2DefaultLiquidDef();
	def.density = 1.6f;
	// Grains push and rub but do not pull
	def.cohesion = 0.0f;
	def.adhesion = 0.0f;
	// Not a pull, in a liquid with a friction angle: the whole of it packs the grains at every size, where without it coarse
	// ones stood a fifth looser than fine ones
	def.tuning.tensilePressure = 1.0f;
	def.frictionAngle = 35.0f * B2_PI / 180.0f;
	// Soaked sand at 35 degrees held arches over the water under it: 15 leaves a quarter of that water and still a mound
	def.soakedFrictionAngle = 15.0f * B2_PI / 180.0f;
	def.friction = 0.6f;
	// Coarse grains are the stiffer, so they hold a bed 10 m deep still, where fine ones alone churn, but they also bridge
	// holes: at water's ratio of 10 a bed 4 m deep stopped over a hole half a metre wide, and at 5 it runs out
	def.tuning.adaptiveRatio = 5.0f;
	def.tuning.spawnSpacing = 1.08f;
	return def;
}

b2FluidDef b2DefaultFluidDef( void )
{
	b2FluidDef def = { 0 };
	// Lengths are in the caller's units, as b2SetLengthUnitsPerMeter sets them, as Box2D's own defaults are
	def.particleSpacing = 0.08f * b2_lengthUnitsPerMeter;
	def.adaptiveDepth = 12.0f * b2_lengthUnitsPerMeter;
	def.adaptiveFullBox = 0.9f;
	def.adaptiveSteps = 2;
	def.searchSubSteps = 4;
	def.capacity = 4096;
	def.maxCapacity = 1000000;
	def.enableSleep = true;
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

// The defs are checked as Box2D checks its own: an assert, and a log and a refusal in builds without asserts. Each
// range is what the field's documentation allows; docs/liquids_tuning.md has what the main ones do.
static bool IsValidFluidDef( const b2FluidDef* def )
{
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->particleSpacing ) && def->particleSpacing > 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->adaptiveDepth ) && def->adaptiveDepth > 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->adaptiveFullBox ) && def->adaptiveFullBox > 0.0f, false );
	B2_CHECK_INPUT_RETURN( def->adaptiveSteps >= 1, false );
	B2_CHECK_INPUT_RETURN( def->searchSubSteps >= 1, false );
	B2_CHECK_INPUT_RETURN( def->capacity >= 0 && def->maxCapacity >= 0, false );
	return true;
}

static bool IsValidLiquidDef( const b2LiquidDef* def )
{
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->density ) && def->density > 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->viscosity ) && def->viscosity >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->kinematicViscosity ) && def->kinematicViscosity >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->cohesion ) && def->cohesion >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->adhesion ) && def->adhesion >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->friction ) && 0.0f <= def->friction && def->friction <= 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->frictionAngle ) && 0.0f <= def->frictionAngle && def->frictionAngle < 0.5f * B2_PI, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->porosity ) && 0.0f <= def->porosity && def->porosity <= 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->soakedFrictionAngle ) && 0.0f <= def->soakedFrictionAngle && def->soakedFrictionAngle < 0.5f * B2_PI, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->wetness ) && 0.0f <= def->wetness && def->wetness <= 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->gravityScale ), false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->springStiffness ) && def->springStiffness >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->plasticity ) && def->plasticity >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->yieldRatio ) && def->yieldRatio >= 0.0f, false );

	const b2LiquidTuning* t = &def->tuning;
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->stiffness ) && t->stiffness >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->nearStiffness ) && t->nearStiffness >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->tensilePressure ) && 0.0f <= t->tensilePressure && t->tensilePressure <= 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->quadraticViscosity ) && t->quadraticViscosity >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->buoyancyAssist ) && t->buoyancyAssist >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->addedMass ) && 0.0f <= t->addedMass && t->addedMass <= 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->adaptiveRatio ) && t->adaptiveRatio >= 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->adaptiveSpeed ) && t->adaptiveSpeed >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->adaptiveTolerance ) && 0.0f <= t->adaptiveTolerance && t->adaptiveTolerance < 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->adaptiveLimit ) && t->adaptiveLimit > 1.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->adaptiveRate ) && t->adaptiveRate >= 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->spawnSpacing ) && t->spawnSpacing > 0.0f, false );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( t->shearStiffness ) && t->shearStiffness >= 0.0f, false );
	return true;
}

// The large per-particle arrays start at different offsets in a 4 KB page. The L1 data cache picks a set by address
// bits 6-11, the offset in a page, and glibc gives each allocation over its mmap threshold (128 KB at first, rising
// once a large mapping is freed) a mapping of its own starting at byte 64 of a page, so every array made that way
// had particle i in the same set. The sort and the predict pass touch some tens of arrays at a particle, more than
// the cache's ways, and evicted each other's lines: 2.6 times the L1 misses and steps 8-14% slower (findings 76). So
// each array of at least B2F_STAGGER_MIN bytes is made a page larger and starts one cache line further into a page
// than the fluid's previous such array, wrapping after 64; the line before it keeps the start of its block, for
// freeing. Smaller arrays come from the heap at mixed offsets and are allocated as they are, so the page costs at
// most 1/16 of an array. An allocator that starts every large block at one offset in a page would do the same as
// glibc, and this lays the large arrays out the same way whatever it does.
#define B2F_STAGGER_MIN ( 16 * B2F_PAGE )

static void* AllocArray( b2fFluid* f, size_t size )
{
	if ( size < B2F_STAGGER_MIN )
	{
		return b2Alloc( size );
	}
	char* block = b2Alloc( size + B2F_PAGE );
	uintptr_t offset = (uintptr_t)( f->arraysMade++ % ( B2F_PAGE / B2_ALIGNMENT ) ) * B2_ALIGNMENT;
	uintptr_t first = (uintptr_t)block + B2_ALIGNMENT;
	char* array = block + B2_ALIGNMENT + ( ( offset - first ) & ( B2F_PAGE - 1 ) );
	( (char**)array )[-1] = block;
	return array;
}

static void* AllocArrayZero( b2fFluid* f, size_t size )
{
	void* array = AllocArray( f, size );
	memset( array, 0, size );
	return array;
}

// Frees an array AllocArray made with this size
static void FreeArray( void* array, size_t size )
{
	if ( array == NULL )
	{
		return;
	}
	if ( size < B2F_STAGGER_MIN )
	{
		b2Free( array, size );
		return;
	}
	char* block = ( (char**)array )[-1];
	B2_ASSERT( B2_ALIGNMENT <= (char*)array - block && (char*)array - block <= B2F_PAGE );
	b2Free( block, size + B2F_PAGE );
}

// The id table b2fRelaxSprings fills: a power of two at least twice the room for particles
static size_t IdMapSlots( int capacity )
{
	size_t n = (size_t)capacity + 1, slots = 1;
	while ( slots < 2 * n )
	{
		slots *= 2;
	}
	return slots;
}

// Fields only adaptive sizes, adaptiveSpeed and springs use are made the first time some liquid needs them, zeroed, as
// they would have been at the start, and kept from then on
void b2fAllocateOptional( b2fFluid* f, bool adapt, bool speed, bool springs, bool grains, bool thick )
{
	size_t n = (size_t)f->capacity + 1;
	if ( adapt && f->adaptMass == NULL )
	{
#define B2F_ALLOC_FIELD( type, name ) f->name = AllocArrayZero( f, n * sizeof( type ) );
#define B2F_ALLOC_SORTED( type, name ) f->sorted.name = AllocArrayZero( f, n * sizeof( type ) );
		B2F_CARRIED_FIELDS( B2F_ALLOC_FIELD )
		B2F_ADAPT_FIELDS( B2F_ALLOC_FIELD )
		B2F_DEPTH_FIELDS( B2F_ALLOC_FIELD )
		B2F_DEPTH_FIELDS( B2F_ALLOC_SORTED )
#undef B2F_ALLOC_FIELD
#undef B2F_ALLOC_SORTED
	}
	if ( speed && f->speedMemory == NULL )
	{
#define B2F_ALLOC_FIELD( type, name ) f->name = AllocArrayZero( f, n * sizeof( type ) );
#define B2F_ALLOC_SORTED( type, name ) f->sorted.name = AllocArrayZero( f, n * sizeof( type ) );
		B2F_SPEED_FIELDS( B2F_ALLOC_FIELD )
		B2F_SPEED_FIELDS( B2F_ALLOC_SORTED )
#undef B2F_ALLOC_FIELD
#undef B2F_ALLOC_SORTED
	}

	if ( grains && f->shear == NULL )
	{
#define B2F_ALLOC_FIELD( type, name ) f->name = AllocArrayZero( f, n * sizeof( type ) );
#define B2F_ALLOC_SORTED( type, name ) f->sorted.name = AllocArrayZero( f, n * sizeof( type ) );
		B2F_GRAIN_FIELDS( B2F_ALLOC_FIELD )
		B2F_GRAIN_FIELDS( B2F_ALLOC_SORTED )
#undef B2F_ALLOC_FIELD
#undef B2F_ALLOC_SORTED
	}

	if ( thick && f->viscousChange == NULL )
	{
#define B2F_ALLOC_FIELD( type, name ) f->name = AllocArrayZero( f, n * sizeof( type ) );
#define B2F_ALLOC_SORTED( type, name ) f->sorted.name = AllocArrayZero( f, n * sizeof( type ) );
		B2F_THICK_FIELDS( B2F_ALLOC_FIELD )
		B2F_THICK_FIELDS( B2F_ALLOC_SORTED )
#undef B2F_ALLOC_FIELD
#undef B2F_ALLOC_SORTED
	}

	// The spring table and its scratch are arrays of their own, which grow with the springs
	if ( springs && f->springFormed == NULL )
	{
#define B2F_ALLOC_FIELD( type, name ) f->name = AllocArrayZero( f, n * sizeof( type ) );
#define B2F_ALLOC_SORTED( type, name ) f->sorted.name = AllocArrayZero( f, n * sizeof( type ) );
		B2F_SPRING_FIELDS( B2F_ALLOC_FIELD )
		B2F_SPRING_FIELDS( B2F_ALLOC_SORTED )
#undef B2F_ALLOC_FIELD
#undef B2F_ALLOC_SORTED
		f->springCount = AllocArray( f, n * sizeof( unsigned char ) );
		f->springOffers = AllocArray( f, n * sizeof( uint32_t ) );
		f->idMap = b2Alloc( IdMapSlots( f->capacity ) * sizeof( b2fIdSlot ) );
		f->springParent = AllocArray( f, n * sizeof( int ) );
		f->springGroup = AllocArray( f, n * sizeof( unsigned char ) );
	}
}

// Rebuilds what the passes read from the liquids' settings. A destroyed liquid's slot keeps its last settings, which
// nothing reads since no particle is of it.
void b2fUpdateLiquids( b2fFluid* f )
{
	float spacing = f->spacing;
	f->adaptive = false;
	f->springy = false;
	f->springLiquids = 0;
	f->grainLiquids = 0;
	f->porousLiquids = 0;
	f->thick = false;
	f->soakingLiquids = 0;
	bool fastSpeed = false;
	for ( int a = 0; a < f->liquidCount; ++a )
	{
		b2fLiquid* liquid = f->liquids + a;
		liquid->mass = liquid->def.density * 0.8660254f * spacing * spacing / B2F_REST_FILL;
		f->cohesionBetween[a][a] = liquid->def.cohesion;
		if ( liquid->alive )
		{
			bool adaptive = liquid->def.tuning.adaptiveRatio > 1.0f;
			f->adaptive = f->adaptive || adaptive;
			fastSpeed = fastSpeed || ( adaptive && liquid->def.tuning.adaptiveSpeed > 0.0f );
			f->springy = f->springy || liquid->def.springStiffness > 0.0f;
			f->thick = f->thick || liquid->def.kinematicViscosity > 0.0f;
			f->springLiquids |= liquid->def.springStiffness > 0.0f ? b2fLiquidBit( a ) : 0u;
			f->grainLiquids |= liquid->def.frictionAngle > 0.0f ? b2fLiquidBit( a ) : 0u;
			f->grainSine[a] = b2ComputeCosSin( liquid->def.frictionAngle ).sine;
			f->soakedSine[a] = b2ComputeCosSin( liquid->def.soakedFrictionAngle ).sine;
			f->porousLiquids |=
				liquid->def.frictionAngle > 0.0f && liquid->def.porosity > 0.0f ? b2fLiquidBit( a ) : 0u;
		}
	}

	for ( int a = 0; a < f->liquidCount; ++a )
	{
		f->passSpeed[a] = 0.0f;
		for ( int b = 0; b < f->liquidCount && ( f->porousLiquids >> a & 1u ) != 0; ++b )
		{
			if ( f->liquids[b].alive && ( f->grainLiquids >> b & 1u ) == 0 && f->soakSpeed[a][b] > 0.0f )
			{
				f->soakingLiquids |= b2fLiquidBit( b );
				f->passSpeed[a] = b2MaxFloat( f->passSpeed[a], f->soakSpeed[a][b] );
			}
		}
	}

	// Once some liquid has had adaptive sizes the fluid keeps the passes that read each particle's size, and the size
	// pass, until it is made again. A liquid given uniform sizes at run time, as the samples' Adaptive ratio slider
	// did, leaves its particles at the sizes they were graded to: read as the finest by the uniform passes, a 10 m pool
	// of them lay 1.3 m deep. With every target at the finest, the size pass splits those over adaptiveLimit times its
	// mass, and the rest keep their sizes. Whether the optional arrays have been made is in a snapshot, so a restored
	// fluid runs the same passes.
	f->adaptiveLiquids = f->adaptive;
	b2fAllocateOptional( f, f->adaptiveLiquids, fastSpeed, f->springy, f->grainLiquids != 0, f->thick );
	f->adaptive = f->adaptiveLiquids || f->adaptMass != NULL;
	// With no liquid that has springs, no spring is worked out, so none is kept to come back if one is given springs
	// again
	if ( f->springy == false )
	{
		f->springs.count = 0;
	}

	for ( int a = 0; a < f->liquidCount; ++a )
	{
		const b2LiquidDef* da = &f->liquids[a].def;
		for ( int b = 0; b < f->liquidCount; ++b )
		{
			const b2LiquidDef* db = &f->liquids[b].def;
			float sum = da->density + db->density;
			f->liquidPairs[a][b] = ( b2fLiquidPair ){
				.cohesion = f->cohesionBetween[a][b],
				.weight = sum > 0.0f ? 2.0f * db->density / sum : 1.0f,
				.viscosity = 0.5f * ( da->viscosity + db->viscosity ),
				.quadraticViscosity = 0.5f * ( da->tuning.quadraticViscosity + db->tuning.quadraticViscosity ),
			};
		}
	}

	// Which liquids push on which. A destroyed slot sees everything, which nothing reads since no particle is of it.
	f->liveLiquids = 0;
	f->liquidsFiltered = false;
	for ( int a = 0; a < B2F_MAX_LIQUIDS; ++a )
	{
		f->liquidSees[a] = B2F_ALL_LIQUIDS;
		if ( a < f->liquidCount && f->liquids[a].alive )
		{
			f->liveLiquids |= b2fLiquidBit( a );
		}
	}
	for ( int a = 0; a < f->liquidCount; ++a )
	{
		const b2LiquidDef* da = &f->liquids[a].def;
		for ( int b = 0; b < f->liquidCount; ++b )
		{
			const b2LiquidDef* db = &f->liquids[b].def;
			bool live = f->liquids[a].alive && f->liquids[b].alive;
			if ( live && a != b && ( ( da->maskBits & db->categoryBits ) == 0 || ( da->categoryBits & db->maskBits ) == 0 ) )
			{
				f->liquidSees[a] &= ~b2fLiquidBit( b );
				f->liquidsFiltered = true;
			}
		}
	}
}

b2fLiquidSet b2fLiquidsCollidingWith( const b2fFluid* f, b2Filter filter )
{
	b2fLiquidSet liquids = 0;
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		const b2LiquidDef* def = &f->liquids[l].def;
		if ( f->liquids[l].alive && ( def->maskBits & filter.categoryBits ) != 0 && ( def->categoryBits & filter.maskBits ) != 0 )
		{
			liquids |= b2fLiquidBit( l );
		}
	}
	return liquids;
}

static float LatticeDensity( float spacing, float radius )
{
	float sum = 0.0f;
	float rowSpacing = 0.8660254f * spacing;
	for ( int row = -32; row <= 32; ++row )
	{
		for ( int column = -32; column <= 32; ++column )
		{
			float dx = ( (float)column + ( row & 1 ? 0.5f : 0.0f ) ) * spacing;
			float dy = (float)row * rowSpacing;
			float d = sqrtf( dx * dx + dy * dy );
			if ( d > 0.0f && d < radius )
			{
				float q = 1.0f - d / radius;
				sum += q * q;
			}
		}
	}
	return sum;
}

// The world holds its one fluid. An id is good while the world is and until the fluid is destroyed.
b2fFluid* b2fGetFluid( b2FluidId fluidId )
{
	b2World* world = b2GetWorld( fluidId.world0 );
	B2_ASSERT( world->fluid != NULL && fluidId.index1 == world->fluidSerial && fluidId.generation == world->generation );
	return world->fluid;
}

b2FluidId b2CreateFluid( b2WorldId worldId, const b2FluidDef* def )
{
	if ( IsValidFluidDef( def ) == false )
	{
		return b2_nullFluidId;
	}

	b2World* world = b2GetWorldFromId( worldId );
	B2_ASSERT( world->locked == false );
	if ( world->locked || world->fluid != NULL )
	{
		return b2_nullFluidId;
	}

	b2FluidDef clamped = *def;
	clamped.capacity = def->capacity > 0 ? def->capacity : 0;
	// Never below the room the fluid starts with, so the def holds the limit growing goes by
	clamped.maxCapacity = def->maxCapacity > clamped.capacity ? def->maxCapacity : clamped.capacity;
	world->fluid = b2fMakeFluid( world, &clamped, clamped.capacity );
	world->fluidSerial += 1;
	b2FluidId id = { world->fluidSerial, world->worldId, world->generation };
	B2_REC_CREATE( world, CreateFluid, id, worldId, *def );
	return id;
}

b2FluidId b2World_GetFluid( b2WorldId worldId )
{
	b2World* world = b2GetWorldFromId( worldId );
	if ( world == NULL || world->fluid == NULL )
	{
		return b2_nullFluidId;
	}
	return ( b2FluidId ){ world->fluidSerial, world->worldId, world->generation };
}

// A fluid with room for capacity particles and no liquids, as b2CreateFluid makes one, and as a snapshot restores one
b2fFluid* b2fMakeFluid( b2World* world, const b2FluidDef* def, int capacity )
{
	b2fFluid* f = b2AllocZero( sizeof( b2fFluid ) );
	f->world = world;
	world->fluidChanges += 1;
	f->def = *def;
	// Each grid's axes have a stretch from the start, as its corner and cell do, until the first sort lays them out
	b2fPlainAxis( &f->grid.ax, 0.0f, 1.0f );
	b2fPlainAxis( &f->grid.ay, 0.0f, 1.0f );
	b2fPlainAxis( &f->sleepGrid.ax, 0.0f, 1.0f );
	b2fPlainAxis( &f->sleepGrid.ay, 0.0f, 1.0f );
	f->capacity = capacity;
	f->spacing = b2fLatticeSize( def->particleSpacing );
	f->radius = 2.0f * f->spacing;
	f->cellSize = 1.1f * f->radius;
	f->fineArea = 0.8660254f * f->spacing * f->spacing / B2F_REST_FILL;
	b2fUpdateLiquids( f );
	f->restDensity = LatticeDensity( f->spacing, f->radius );
	f->maxRadius = f->radius;
	f->gridStale = true;
	f->springAsleep = -1;

	size_t n = (size_t)f->capacity + 1;
#define B2F_ALLOC_FIELD( type, name ) f->name = AllocArrayZero( f, n * sizeof( type ) );
#define B2F_ALLOC_SORTED( type, name ) f->sorted.name = AllocArrayZero( f, n * sizeof( type ) );
	B2F_PARTICLE_FIELDS( B2F_ALLOC_FIELD )
	B2F_PARTICLE_FIELDS( B2F_ALLOC_SORTED )
	B2F_WORK_FIELDS( B2F_ALLOC_FIELD )
#undef B2F_ALLOC_FIELD
#undef B2F_ALLOC_SORTED
	f->contacts = AllocArrayZero( f, n * B2F_CONTACTS_PER_PARTICLE * sizeof( b2fContact ) );
	f->marked = b2CreateBitSet( (uint32_t)n );
	f->axisBits[0] = b2CreateBitSet( 1024 );
	f->axisBits[1] = b2CreateBitSet( 1024 );
	return f;
}

void b2DestroyFluid( b2FluidId fluidId )
{
	b2World* world = b2GetWorld( fluidId.world0 );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return;
	}

	b2FreeFluid( b2fGetFluid( fluidId ) );
	world->fluid = NULL;
	B2_REC( world, DestroyFluid, fluidId );
}

void b2FreeFluid( b2fFluid* f )
{
	size_t n = (size_t)f->capacity + 1;
#define B2F_FREE_FIELD( type, name ) FreeArray( f->name, n * sizeof( type ) );
#define B2F_FREE_SORTED( type, name ) FreeArray( f->sorted.name, n * sizeof( type ) );
	B2F_PARTICLE_FIELDS( B2F_FREE_FIELD )
	B2F_PARTICLE_FIELDS( B2F_FREE_SORTED )
	B2F_WORK_FIELDS( B2F_FREE_FIELD )
	if ( f->adaptMass != NULL )
	{
		B2F_CARRIED_FIELDS( B2F_FREE_FIELD )
		B2F_ADAPT_FIELDS( B2F_FREE_FIELD )
		B2F_DEPTH_FIELDS( B2F_FREE_FIELD )
		B2F_DEPTH_FIELDS( B2F_FREE_SORTED )
	}
	if ( f->speedMemory != NULL )
	{
		B2F_SPEED_FIELDS( B2F_FREE_FIELD )
		B2F_SPEED_FIELDS( B2F_FREE_SORTED )
	}
	if ( f->springFormed != NULL )
	{
		B2F_SPRING_FIELDS( B2F_FREE_FIELD )
		B2F_SPRING_FIELDS( B2F_FREE_SORTED )
	}
	if ( f->shear != NULL )
	{
		B2F_GRAIN_FIELDS( B2F_FREE_FIELD )
		B2F_GRAIN_FIELDS( B2F_FREE_SORTED )
	}
	if ( f->viscousChange != NULL )
	{
		B2F_THICK_FIELDS( B2F_FREE_FIELD )
		B2F_THICK_FIELDS( B2F_FREE_SORTED )
	}
#undef B2F_FREE_FIELD
#undef B2F_FREE_SORTED
	FreeArray( f->contacts, n * B2F_CONTACTS_PER_PARTICLE * sizeof( b2fContact ) );
	b2DestroyBitSet( &f->marked );
	if ( f->springFormed != NULL )
	{
		FreeArray( f->springCount, n * sizeof( unsigned char ) );
		FreeArray( f->springOffers, n * sizeof( uint32_t ) );
		b2Free( f->idMap, IdMapSlots( f->capacity ) * sizeof( b2fIdSlot ) );
		FreeArray( f->springParent, n * sizeof( int ) );
		FreeArray( f->springGroup, n * sizeof( unsigned char ) );
	}
	b2Array_Destroy( f->coarsenNot );
	b2Array_Destroy( f->springs );
	b2Array_Destroy( f->springWork );
	b2Array_Destroy( f->springStart );
	b2Array_Destroy( f->springList );
	b2fGrid* grids[2] = { &f->grid, &f->sleepGrid };
	for ( int i = 0; i < 2; ++i )
	{
		b2Array_Destroy( grids[i]->start );
		b2Array_Destroy( grids[i]->blockSize );
		b2Array_Destroy( grids[i]->blockReach );
		b2Array_Destroy( grids[i]->blockLiquids );
		b2fFreeAxis( &grids[i]->ax );
		b2fFreeAxis( &grids[i]->ay );
	}
	b2Array_Destroy( f->cellAwake );
	b2Array_Destroy( f->closingCells );
	b2Array_Destroy( f->blockSpeeds );
	b2Array_Destroy( f->pairs );
	b2fFreePairs( f );
	b2Array_Destroy( f->shapes );
	b2Array_Destroy( f->gatherMark );
	b2Array_Destroy( f->bodies );
	b2Array_Destroy( f->bodyOfIndex );
	b2Array_Destroy( f->gradedBodies );
	b2Array_Destroy( f->reactions );
	b2Array_Destroy( f->reactionStamps );
	b2Array_Destroy( f->reactionBodies );
	b2Array_Destroy( f->patches );
	b2Array_Destroy( f->cellHold );
	b2Array_Destroy( f->cellHoldLiquids );
	b2fShapeBins* bins[3] = { &f->shapeBins, &f->fixedBins, &f->sleepBins };
	for ( int i = 0; i < 3; ++i )
	{
		b2Array_Destroy( bins[i]->start );
		b2Array_Destroy( bins[i]->shapes );
	}
	b2Array_Destroy( f->bodyShapes );
	b2Array_Destroy( f->shapeMark );
	b2Array_Destroy( f->candidates );
	size_t boxes = (size_t)f->boxCapacity;
	b2Free( f->boxMass, boxes * sizeof( double ) );
	b2Free( f->boxPx, boxes * sizeof( double ) );
	b2Free( f->boxPy, boxes * sizeof( double ) );
	b2Free( f->boxMixed, boxes * sizeof( double ) );
	b2Free( f->boxLiquid, boxes );
	b2Free( f->boxNeeded, boxes );
	b2Free( f->boxDepth, boxes * sizeof( float ) );
	b2Free( f->boxFlow, boxes * sizeof( float ) );
	b2Array_Destroy( f->boxRank );
	b2Array_Destroy( f->boxLines );
	b2Array_Destroy( f->boxBounds );
	b2Array_Destroy( f->partList );
	b2Array_Destroy( f->partOf );
	b2Array_Destroy( f->sizeNear );
	b2Array_Destroy( f->mergeCandidates );
	b2Array_Destroy( f->mergeCandidateCount );
	b2Array_Destroy( f->graders );
	b2Array_Destroy( f->gradeNear );
	b2Array_Destroy( f->gradeStart );
	b2Array_Destroy( f->gradeList );
	b2Array_Destroy( f->partStart );
	b2Array_Destroy( f->gridChunks );
	b2Array_Destroy( f->gridRows );
	b2Array_Destroy( f->gridRowOf );
	b2Array_Destroy( f->gridRowOrder );
	b2Array_Destroy( f->gridRowLargest );
	for ( int i = 0; i < 2; ++i )
	{
		b2fFreeAxis( f->partAxes + i );
		b2DestroyBitSet( f->axisBits + i );
	}
	b2fFreeSurface( f );
	b2fFreeState( f );
	b2Free( f, sizeof( b2fFluid ) );
}

void b2Fluid_SetAdaptiveDepth( b2FluidId fluidId, float adaptiveDepth )
{
	B2_CHECK_INPUT( b2IsValidFloat( adaptiveDepth ) && adaptiveDepth > 0.0f );
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return;
	}
	if ( f->def.adaptiveDepth == adaptiveDepth )
	{
		// The same value again changes nothing, so it wakes nothing, as b2Shape_SetDensity returns early
		return;
	}
	f->def.adaptiveDepth = adaptiveDepth;
	b2fWakeAll( f );
	B2_REC( f->world, FluidSetAdaptiveDepth, fluidId, adaptiveDepth );
}

float b2Fluid_GetAdaptiveDepth( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.adaptiveDepth;
}

void b2Fluid_SetAdaptiveFullBox( b2FluidId fluidId, float adaptiveFullBox )
{
	B2_CHECK_INPUT( b2IsValidFloat( adaptiveFullBox ) && adaptiveFullBox > 0.0f );
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return;
	}
	if ( f->def.adaptiveFullBox == adaptiveFullBox )
	{
		// The same value again changes nothing, so it wakes nothing, as b2Shape_SetDensity returns early
		return;
	}
	f->def.adaptiveFullBox = adaptiveFullBox;
	b2fWakeAll( f );
	B2_REC( f->world, FluidSetAdaptiveFullBox, fluidId, adaptiveFullBox );
}

float b2Fluid_GetAdaptiveFullBox( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.adaptiveFullBox;
}

// Asleep particles keep their sizes however often the others change theirs, so this wakes none
void b2Fluid_SetAdaptiveSteps( b2FluidId fluidId, int adaptiveSteps )
{
	B2_CHECK_INPUT( adaptiveSteps >= 1 );
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return;
	}
	f->def.adaptiveSteps = adaptiveSteps;
	B2_REC( f->world, FluidSetAdaptiveSteps, fluidId, adaptiveSteps );
}

int b2Fluid_GetAdaptiveSteps( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.adaptiveSteps;
}

// How often the liquid searches changes nothing for the asleep, so this wakes none
void b2Fluid_SetSearchSubSteps( b2FluidId fluidId, int searchSubSteps )
{
	B2_CHECK_INPUT( searchSubSteps >= 1 );
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return;
	}
	f->def.searchSubSteps = searchSubSteps;
	B2_REC( f->world, FluidSetSearchSubSteps, fluidId, searchSubSteps );
}

int b2Fluid_GetSearchSubSteps( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.searchSubSteps;
}

void b2Fluid_EnableSleep( b2FluidId fluidId, bool flag )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return;
	}
	f->def.enableSleep = flag;
	if ( flag == false )
	{
		b2fWakeAll( f );
	}
	B2_REC( f->world, FluidEnableSleep, fluidId, flag );
}

bool b2Fluid_IsSleepEnabled( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.enableSleep;
}

float b2fShapeAdhesion( b2World* world, const b2Shape* shape )
{
	if ( shape->liquidAdhesion >= 0.0f )
	{
		return shape->liquidAdhesion;
	}
	const b2Body* body = b2Array_Get( world->bodies, shape->bodyId );
	return body->type == b2_dynamicBody ? 0.0f : 1.0f;
}

// As shape.c's b2GetShape
static b2Shape* GetShape( b2World* world, b2ShapeId shapeId )
{
	b2Shape* shape = b2Array_Get( world->shapes, shapeId.index1 - 1 );
	B2_ASSERT( shape->id == shapeId.index1 - 1 && shape->generation == shapeId.generation );
	return shape;
}

void b2Shape_SetLiquidAdhesion( b2ShapeId shapeId, float adhesion )
{
	B2_CHECK_INPUT( b2IsValidFloat( adhesion ) && adhesion >= 0.0f );
	b2World* world = b2GetWorld( shapeId.world0 );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return;
	}

	B2_REC( world, ShapeSetLiquidAdhesion, shapeId, adhesion );
	b2Shape* shape = GetShape( world, shapeId );
	// Asleep liquid against the shape wakes to feel the change; the same value again changes nothing
	if ( world->fluid != NULL && b2fShapeAdhesion( world, shape ) != adhesion )
	{
		b2fWakeAll( world->fluid );
	}
	shape->liquidAdhesion = adhesion;
}

float b2Shape_GetLiquidAdhesion( b2ShapeId shapeId )
{
	b2World* world = b2GetWorld( shapeId.world0 );
	return b2fShapeAdhesion( world, GetShape( world, shapeId ) );
}

void b2Fluid_SetMaxCapacity( b2FluidId fluidId, int maxCapacity )
{
	B2_CHECK_INPUT( maxCapacity >= 0 );
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return;
	}
	f->def.maxCapacity = maxCapacity > f->capacity ? maxCapacity : f->capacity;
	B2_REC( f->world, FluidSetMaxCapacity, fluidId, maxCapacity );
}

int b2Fluid_GetMaxCapacity( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.maxCapacity;
}

float b2Fluid_GetParticleSpacing( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->def.particleSpacing;
}

int b2Fluid_GetCapacity( b2FluidId fluidId )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	return f->capacity;
}

// Resizes an array of count + 1 values to newCount + 1, zeroing the new part when the array started zeroed
static void* Resize( b2fFluid* f, void* array, int count, int newCount, size_t size, bool zero )
{
	char* p = AllocArray( f, ( (size_t)newCount + 1 ) * size );
	memcpy( p, array, ( (size_t)count + 1 ) * size );
	FreeArray( array, ( (size_t)count + 1 ) * size );
	if ( zero )
	{
		memset( p + ( (size_t)count + 1 ) * size, 0, (size_t)( newCount - count ) * size );
	}
	return p;
}

// Every per-particle array is carried at the new size with what it holds, and the new room is as b2CreateFluid
// leaves it, so a fluid that grew is the same as one made that large. Nothing reads capacity in the passes, so the
// liquid moves the same.
bool b2fGrow( b2fFluid* f, int needed )
{
	if ( needed <= f->capacity )
	{
		return true;
	}
	if ( needed > f->def.maxCapacity )
	{
		return false;
	}

	int64_t grown = f->capacity > 0 ? f->capacity : 64;
	while ( grown < needed )
	{
		grown *= 2;
	}
	int old = f->capacity, capacity = grown < f->def.maxCapacity ? (int)grown : f->def.maxCapacity;

#define B2F_GROW_FIELD( type, name ) f->name = Resize( f, f->name, old, capacity, sizeof( type ), true );
#define B2F_GROW_SORTED( type, name ) f->sorted.name = Resize( f, f->sorted.name, old, capacity, sizeof( type ), true );
	B2F_PARTICLE_FIELDS( B2F_GROW_FIELD )
	B2F_PARTICLE_FIELDS( B2F_GROW_SORTED )
	B2F_WORK_FIELDS( B2F_GROW_FIELD )
	if ( f->adaptMass != NULL )
	{
		B2F_CARRIED_FIELDS( B2F_GROW_FIELD )
		B2F_ADAPT_FIELDS( B2F_GROW_FIELD )
		B2F_DEPTH_FIELDS( B2F_GROW_FIELD )
		B2F_DEPTH_FIELDS( B2F_GROW_SORTED )
	}
	if ( f->speedMemory != NULL )
	{
		B2F_SPEED_FIELDS( B2F_GROW_FIELD )
		B2F_SPEED_FIELDS( B2F_GROW_SORTED )
	}
	// The spring fields, with the spring arrays per particle below
	if ( f->springFormed != NULL )
	{
		B2F_SPRING_FIELDS( B2F_GROW_FIELD )
		B2F_SPRING_FIELDS( B2F_GROW_SORTED )
	}
	if ( f->shear != NULL )
	{
		B2F_GRAIN_FIELDS( B2F_GROW_FIELD )
		B2F_GRAIN_FIELDS( B2F_GROW_SORTED )
	}
	if ( f->viscousChange != NULL )
	{
		B2F_THICK_FIELDS( B2F_GROW_FIELD )
		B2F_THICK_FIELDS( B2F_GROW_SORTED )
	}
#undef B2F_GROW_FIELD
#undef B2F_GROW_SORTED
	f->contacts = Resize( f, f->contacts, old, capacity, B2F_CONTACTS_PER_PARTICLE * sizeof( b2fContact ), true );

	// The spring arrays per particle, made once some liquid has springs, and the id table, which is cleared before each
	// use. The spring table goes by springs, not particles, and grows by itself.
	if ( f->springFormed != NULL )
	{
		f->springCount = Resize( f, f->springCount, old, capacity, sizeof( unsigned char ), false );
		f->springOffers = Resize( f, f->springOffers, old, capacity, sizeof( uint32_t ), false );
		b2Free( f->idMap, IdMapSlots( old ) * sizeof( b2fIdSlot ) );
		f->idMap = b2Alloc( IdMapSlots( capacity ) * sizeof( b2fIdSlot ) );
		f->springParent = Resize( f, f->springParent, old, capacity, sizeof( int ), false );
		f->springGroup = Resize( f, f->springGroup, old, capacity, sizeof( unsigned char ), false );
	}

	f->capacity = capacity;
	return true;
}

void b2fClearMarks( b2fFluid* f )
{
	b2SetBitCountAndClear( &f->marked, (uint32_t)f->count );
}

// Compaction keeps the order. The size pass, which removes particles itself, runs right after a substep's sort, so
// no grid has to outlast a removal; what B2F_CARRIED_FIELDS lists is read across one, so it goes with each particle.
int b2fRemoveMarked( b2fFluid* f )
{
	const b2BitSet* marked = &f->marked;
	int n = f->count;
	B2_ASSERT( (uint32_t)n <= 64 * marked->blockCount );

	// The particles before the first mark stay where they are
	int first = n;
	for ( uint32_t block = 0; block < marked->blockCount; ++block )
	{
		if ( marked->bits[block] != 0 )
		{
			int bit = (int)( 64 * block + b2CTZ64( marked->bits[block] ) );
			first = bit < n ? bit : n;
			break;
		}
	}

	// The awake particles still come first, fewer by those removed among them, and they and the asleep ones are filed
	// again before the next substep
	int active = f->activeCount < n ? f->activeCount : n, removed = 0, kept = first;
	for ( int i = first; i < n; ++i )
	{
		if ( b2GetBit( marked, (uint32_t)i ) )
		{
			removed += i < active ? 1 : 0;
			continue;
		}
		b2fCopyParticle( f, kept, i );
		if ( f->adaptMass != NULL )
		{
#define B2F_CARRY_FIELD( type, name ) f->name[kept] = f->name[i];
			B2F_CARRIED_FIELDS( B2F_CARRY_FIELD )
#undef B2F_CARRY_FIELD
		}
		kept += 1;
	}

	for ( int i = kept; i < n; ++i )
	{
		b2fClearParticle( f, i );
	}
	f->count = kept;
	f->world->fluidChanges += kept < n ? 1 : 0;
	f->gridStale = f->gridStale || kept < n;
	f->activeCount = active - removed;
	f->settledCount = kept - f->activeCount < f->settledCount ? kept - f->activeCount : f->settledCount;
	return n - kept;
}

bool b2fWorldLocked( b2FluidId fluidId )
{
	b2World* world = b2GetWorld( fluidId.world0 );
	B2_ASSERT( world->locked == false );
	return world->locked;
}

int b2fPickLiquid( b2fFluid* f, b2LiquidId liquidId )
{
	if ( B2_IS_NULL( liquidId ) )
	{
		return -1;
	}
	b2fFluid* other;
	int liquid = b2fGetLiquid( liquidId, &other );
	B2_ASSERT( other == f );
	(void)f;
	return liquid;
}

// Marks the particles a call picks, the first in the fluid's order, up to the first that would take them past maxArea,
// and clears the mark on the rest; and wakes every particle of a liquid they push on within grow of the bounds of those
// it marked. Returns what it marked, summed as b2Fluid_Measure sums it, so a cap that call gave takes all it counted.
static b2FluidAmount MarkInside( b2fFluid* f, int liquid, const b2fOutline* outline, float maxArea, float grow )
{
	b2fClearMarks( f );
	b2Pos lower = { 0 }, upper = { 0 };
	int count = 0;
	double area = 0.0, mass = 0.0;
	b2fLiquidSet wakes = 0;
	for ( int i = 0; i < f->count; ++i )
	{
		if ( b2fPicks( f, liquid, outline, i ) == false )
		{
			continue;
		}

		double a = b2fAreaLeft( f, i );
		if ( (float)( area + a ) > maxArea )
		{
			break;
		}
		b2SetBit( &f->marked, (uint32_t)i );
		wakes |= f->liquidSees[f->liquid[i]];
		b2Pos p = f->pos[i];
		lower.x = count == 0 || p.x < lower.x ? p.x : lower.x;
		lower.y = count == 0 || p.y < lower.y ? p.y : lower.y;
		upper.x = count == 0 || p.x > upper.x ? p.x : upper.x;
		upper.y = count == 0 || p.y > upper.y ? p.y : upper.y;
		count += 1;
		area += a;
		mass += a * b2fDensity( f, i );
	}
	if ( count > 0 )
	{
		b2fWakeBox( f, wakes, lower.x - grow, lower.y - grow, upper.x + grow, upper.y + grow );
	}
	return ( b2FluidAmount ){ count, (float)area, (float)mass };
}

b2FluidAmount b2Fluid_Remove( b2FluidId fluidId, b2LiquidId liquidId, b2FluidRegion region, float maxArea )
{
	b2FluidAmount removed = { 0 };
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( b2fWorldLocked( fluidId ) )
	{
		return removed;
	}
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( maxArea ), removed );

	int liquid = b2fPickLiquid( f, liquidId );
	b2fOutline outline;
	if ( b2fMakeRegionOutline( &region, &outline ) == false )
	{
		return removed;
	}

	// What is left around the gap wakes to fill it: every particle within the coarsest reach of those that went. A call
	// that takes nothing, as a full pump's each step, wakes nothing.
	removed = MarkInside( f, liquid, &outline, maxArea, 2.0f * f->maxRadius );
	b2fRemoveMarked( f );
	B2_REC_CREATE( f->world, FluidRemove, removed, fluidId, liquidId, region, maxArea );
	return removed;
}

b2LiquidId b2fMakeLiquidId( const b2fFluid* f, int index )
{
	return ( b2LiquidId ){ index + 1, f->world->worldId, f->liquids[index].generation };
}

int b2fGetLiquid( b2LiquidId liquidId, b2fFluid** fluid )
{
	b2World* world = b2GetWorld( liquidId.world0 );
	b2fFluid* f = world->fluid;
	int index = liquidId.index1 - 1;
	B2_ASSERT( f != NULL && 0 <= index && index < f->liquidCount );
	B2_ASSERT( f->liquids[index].alive && liquidId.generation == f->liquids[index].generation );
	*fluid = f;
	return index;
}

bool b2Liquid_IsValid( b2LiquidId liquidId )
{
	const b2World* world = b2FindWorld( liquidId.world0 );
	if ( world == NULL || world->fluid == NULL )
	{
		return false;
	}

	const b2fFluid* f = world->fluid;
	int index = liquidId.index1 - 1;
	return 0 <= index && index < f->liquidCount && f->liquids[index].alive &&
		   liquidId.generation == f->liquids[index].generation;
}

b2LiquidId b2CreateLiquid( b2FluidId fluidId, const b2LiquidDef* def )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	if ( IsValidLiquidDef( def ) == false )
	{
		return b2_nullLiquidId;
	}

	b2World* world = b2GetWorld( fluidId.world0 );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return b2_nullLiquidId;
	}

	// The lowest free slot, so that a fluid can go on making and destroying liquids within B2_MAX_LIQUIDS. The lowest
	// also keeps the first liquid of a fluid the one the uniform density pass reads.
	int index = 0;
	while ( index < f->liquidCount && f->liquids[index].alive )
	{
		index += 1;
	}
	if ( index == B2F_MAX_LIQUIDS )
	{
		return b2_nullLiquidId;
	}

	f->liquidCount = index < f->liquidCount ? f->liquidCount : index + 1;
	f->liquids[index].def = *def;
	f->liquids[index].alive = true;
	world->liquidSerial += 1;
	f->liquids[index].generation = world->liquidSerial;
	for ( int other = 0; other < B2F_MAX_LIQUIDS; ++other )
	{
		f->cohesionBetween[index][other] = 0.0f;
		f->cohesionBetween[other][index] = 0.0f;
		f->soakSpeed[index][other] = 0.0f;
		f->soakSpeed[other][index] = 0.0f;
	}
	b2fUpdateLiquids( f );
	b2fWakeAll( f );
	b2LiquidId id = { index + 1, fluidId.world0, f->liquids[index].generation };
	B2_REC_CREATE( world, CreateLiquid, id, fluidId, *def );
	return id;
}

void b2DestroyLiquid( b2LiquidId liquidId )
{
	b2fFluid* f;
	int index = b2fGetLiquid( liquidId, &f );
	b2World* world = b2GetWorld( liquidId.world0 );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return;
	}

	b2fClearMarks( f );
	for ( int i = 0; i < f->count; ++i )
	{
		if ( f->liquid[i] == index )
		{
			b2SetBit( &f->marked, (uint32_t)i );
		}
	}
	b2fRemoveMarked( f );
	b2fDestroyEmitters( f, index );
	// A spawn waiting to coarsen goes with it, or the next liquid in the slot would coarsen all its own particles
	f->coarsenLiquids &= ~b2fLiquidBit( index );

	f->liquids[index].alive = false;
	while ( f->liquidCount > 0 && f->liquids[f->liquidCount - 1].alive == false )
	{
		f->liquidCount -= 1;
	}
	b2fUpdateLiquids( f );
	b2fWakeAll( f );
	B2_REC( world, DestroyLiquid, liquidId );
}

void b2Liquid_SetDef( b2LiquidId liquidId, const b2LiquidDef* def )
{
	b2fFluid* f;
	int index = b2fGetLiquid( liquidId, &f );
	if ( IsValidLiquidDef( def ) == false )
	{
		return;
	}
	b2World* world = b2GetWorld( liquidId.world0 );
	B2_ASSERT( world->locked == false );
	if ( world->locked )
	{
		return;
	}
	bool springsOn = f->liquids[index].def.springStiffness <= 0.0f && def->springStiffness > 0.0f;
	f->liquids[index].def = *def;
	// Without adaptive sizes a spawn waiting to coarsen stays as it is
	if ( def->tuning.adaptiveRatio <= 1.0f )
	{
		f->coarsenLiquids &= ~b2fLiquidBit( index );
	}
	b2fUpdateLiquids( f );
	// Every particle a fluid with springs steps counts as having formed its own, in liquids without springs too. Given
	// springs, this one's particles form them in the next substep, as after a spawn: without formSpringsAfterSpawn they
	// would have none for good.
	if ( springsOn )
	{
		for ( int i = 0; i < f->count; ++i )
		{
			f->springFormed[i] = f->springFormed[i] && f->liquid[i] != index;
		}
	}
	b2fWakeAll( f );
	B2_REC( world, LiquidSetDef, liquidId, *def );
}

b2LiquidDef b2Liquid_GetDef( b2LiquidId liquidId )
{
	b2fFluid* f;
	int index = b2fGetLiquid( liquidId, &f );
	return f->liquids[index].def;
}

int b2Liquid_GetIndex( b2LiquidId liquidId )
{
	b2fFluid* f;
	return b2fGetLiquid( liquidId, &f );
}

int b2Fluid_GetLiquidCount( b2FluidId fluidId )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	int count = 0;
	for ( int i = 0; i < f->liquidCount; ++i )
	{
		count += f->liquids[i].alive ? 1 : 0;
	}
	return count;
}

int b2Fluid_GetLiquids( b2FluidId fluidId, b2LiquidId* liquidArray, int capacity )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	int count = 0;
	for ( int i = 0; i < f->liquidCount && count < capacity; ++i )
	{
		if ( f->liquids[i].alive )
		{
			liquidArray[count] = b2fMakeLiquidId( f, i );
			count += 1;
		}
	}
	return count;
}

void b2Liquid_SetCohesionBetween( b2LiquidId liquidA, b2LiquidId liquidB, float cohesion )
{
	b2fFluid *f, *other;
	int a = b2fGetLiquid( liquidA, &f ), b = b2fGetLiquid( liquidB, &other );
	B2_ASSERT( f == other );
	if ( b2GetWorldLocked( liquidA.world0 ) == NULL )
	{
		return;
	}
	B2_CHECK_INPUT( b2IsValidFloat( cohesion ) && cohesion >= 0.0f );
	// The same value again changes nothing, so it wakes nothing: a caller that sets it every step, as the Three Liquids
	// scene does, would otherwise keep the liquid from ever falling asleep (findings 99)
	if ( f == other && a != b && f->cohesionBetween[a][b] != cohesion )
	{
		f->cohesionBetween[a][b] = cohesion;
		f->cohesionBetween[b][a] = cohesion;
		b2fUpdateLiquids( f );
		b2fWakeAll( f );
		B2_REC( f->world, LiquidSetCohesionBetween, liquidA, liquidB, cohesion );
	}
}

float b2Liquid_GetCohesionBetween( b2LiquidId liquidA, b2LiquidId liquidB )
{
	b2fFluid *f, *other;
	int a = b2fGetLiquid( liquidA, &f ), b = b2fGetLiquid( liquidB, &other );
	B2_ASSERT( f == other );
	if ( f != other )
	{
		return 0.0f;
	}
	// The table's diagonal is filled in only as the liquids update, so a liquid's own cohesion comes from its def
	return a == b ? f->liquids[a].def.cohesion : f->cohesionBetween[a][b];
}

void b2Liquid_SetSoaking( b2LiquidId sandId, b2LiquidId liquidId, float speed )
{
	b2fFluid *f, *other;
	int a = b2fGetLiquid( sandId, &f ), b = b2fGetLiquid( liquidId, &other );
	B2_ASSERT( f == other );
	if ( b2GetWorldLocked( sandId.world0 ) == NULL )
	{
		return;
	}
	B2_CHECK_INPUT( b2IsValidFloat( speed ) && speed >= 0.0f );
	// The same value again wakes nothing, as with b2Liquid_SetCohesionBetween
	if ( f == other && a != b && f->soakSpeed[a][b] != speed )
	{
		f->soakSpeed[a][b] = speed;
		b2fUpdateLiquids( f );
		b2fWakeAll( f );
		B2_REC( f->world, LiquidSetSoaking, sandId, liquidId, speed );
	}
}

float b2Liquid_GetSoaking( b2LiquidId sandId, b2LiquidId liquidId )
{
	b2fFluid *f, *other;
	int a = b2fGetLiquid( sandId, &f ), b = b2fGetLiquid( liquidId, &other );
	B2_ASSERT( f == other );
	return f == other ? f->soakSpeed[a][b] : 0.0f;
}

int b2Fluid_GetParticleCount( b2FluidId fluidId )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	return f->count;
}

b2FluidParticles b2Fluid_GetParticles( b2FluidId fluidId )
{
	b2fFluid* f = b2fGetFluid( fluidId );

	return ( b2FluidParticles ){
		.count = f->count,
		.positions = f->pos,
		.velocitiesX = f->vx,
		.velocitiesY = f->vy,
		.sizes = f->size,
		.liquids = f->liquid,
		.densities = f->rho,
		.ids = f->id,
		.asleep = f->asleep,
		.springsFormed = f->springFormed,
		.shearStresses = f->shear,
		.wetness = f->wetness,
		.restDensity = f->restDensity,
	};
}

uint64_t b2Fluid_GetChangeCount( b2FluidId fluidId )
{
	return b2fGetFluid( fluidId )->world->fluidChanges;
}

// Counts a change if some particle is awake, before and after a step: those awake at either end may have moved in it. The
// calls that add and remove particles count their own.
static void CountMoves( b2fFluid* f )
{
	f->world->fluidChanges += f->count > 0 && memchr( f->asleep, 0, (size_t)f->count ) != NULL ? 1 : 0;
}

bool b2fLiquidMask( const b2fFluid* f, const b2LiquidId* liquids, int count, b2fLiquidSet* mask )
{
	B2_CHECK_INPUT_RETURN( count >= 0 && ( count == 0 || liquids != NULL ), false );
	*mask = count == 0 ? B2F_ALL_LIQUIDS : 0;
	for ( int i = 0; i < count; ++i )
	{
		b2fFluid* owner;
		int l = b2fGetLiquid( liquids[i], &owner );
		B2_CHECK_INPUT_RETURN( owner == f, false );
		*mask |= b2fLiquidBit( l );
	}
	return true;
}

b2FluidDrawDef b2DefaultFluidDrawDef( void )
{
	b2FluidDrawDef def = { 0 };
	def.view = (b2AABB){ { -FLT_MAX, -FLT_MAX }, { FLT_MAX, FLT_MAX } };
	def.fullSpeed = 8.0f * b2_lengthUnitsPerMeter;
	def.internalValue = B2_SECRET_COOKIE;
	return def;
}

int b2Fluid_GetDrawParticles( b2FluidId fluidId, const b2FluidDrawDef* def, b2FluidDrawParticle* particleArray, int capacity )
{
	B2_CHECK_DEF( def );
	B2_CHECK_INPUT_RETURN( b2IsValidAABB( def->view ), 0 );
	B2_CHECK_INPUT_RETURN( b2IsValidFloat( def->fullSpeed ) && def->fullSpeed > 0.0f, 0 );
	b2fFluid* f = b2fGetFluid( fluidId );
	b2fLiquidSet liquids;
	if ( b2fLiquidMask( f, def->liquids, def->liquidCount, &liquids ) == false )
	{
		return 0;
	}

	const b2AABB view = def->view;
	const float speedScale = 255.0f / def->fullSpeed;
	int count = 0;
	for ( int i = 0; i < f->count && count < capacity; ++i )
	{
		int l = f->liquid[i];
		float size = b2fDrawnSize( f, i );
		b2Vec2 p = b2SubPos( f->pos[i], def->origin );
		// Its size on each side, twice what its own circle needs, so that one drawn larger is there too
		if ( ( liquids >> l & 1u ) == 0 || size <= 0.0f || p.x + size < view.lowerBound.x || p.x - size > view.upperBound.x ||
			 p.y + size < view.lowerBound.y || p.y - size > view.upperBound.y )
		{
			continue;
		}

		float speed = speedScale * sqrtf( f->vx[i] * f->vx[i] + f->vy[i] * f->vy[i] );
		float wetness = f->wetness != NULL && ( f->porousLiquids >> l & 1u ) != 0 ? 255.0f * f->wetness[i] : 0.0f;
		particleArray[count++] = (b2FluidDrawParticle){
			.position = p,
			.size = size,
			.liquid = (uint8_t)l,
			.wetness = (uint8_t)( wetness < 255.0f ? wetness + 0.5f : 255.0f ),
			.speed = (uint8_t)( speed < 255.0f ? speed : 255.0f ),
			// Neighbours have ids in a row, which a multiply by 2^32 over the golden ratio spreads evenly
			.grain = (uint8_t)( (uint32_t)f->id[i] * 2654435769u >> 24 ),
		};
	}
	return count;
}

b2FluidSprings b2Fluid_GetSprings( b2FluidId fluidId )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	return ( b2FluidSprings ){ .count = f->springs.count, .springs = f->springs.data };
}

b2FluidProfile b2Fluid_GetProfile( b2FluidId fluidId )
{
	b2fFluid* f = b2fGetFluid( fluidId );
	return f->profile;
}

bool b2PrepareFluid( b2fFluid* f, float timeStep, int subStepCount )
{
	f->prepareTicks = b2GetTicks();
	CountMoves( f );
	memset( &f->profile, 0, sizeof( f->profile ) );
	f->stepSubStepCount = subStepCount;
	f->pairsListed = false;

	// The last substep's push on the bodies, which the last step left for Box2D to take before it integrates again
	b2fApplyPending( f );

	// Spawned particles waiting for their sizes get them next, at this step's substep, and settle into place, which
	// gathers the shapes itself, where they are now. Sleep comes first: a change of gravity wakes everything.
	uint64_t sleepTicks = b2GetTicks();
	b2fPrepareSleep( f, f->world->gravity );
	f->profile.sleep += b2GetMilliseconds( sleepTicks );
	f->worldGravity = f->world->gravity;
	f->prepareH = timeStep > 0.0f ? timeStep / (float)( subStepCount > 1 ? subStepCount : 1 ) : 0.0f;
	for ( int l = 0; l < f->liquidCount; ++l )
	{
		f->wetFriction[l] = b2fWetFriction( f->liquids[l].def.friction, f->prepareH );
	}
	return b2fSpawnsWaiting( f, f->prepareH );
}

void b2SettleFluidSpawns( b2SubStepContext* context, b2fFluid* f )
{
	b2fCoarsenSpawned( f, context, f->prepareH );
}

void b2FinishFluidPrepare( b2fFluid* f, float timeStep )
{
	b2fStepEmitters( f, timeStep );
	// What woke between steps wakes the rest of its spring group before the first substep predicts anything
	if ( f->springy && ( f->sleepOn || f->springAsleep != 0 ) )
	{
		uint64_t sleepTicks = b2GetTicks();
		b2fBuildIdMap( f );
		b2fSpringGroups( f, false );
		b2fCountAsleep( f );
		f->profile.sleep += b2GetMilliseconds( sleepTicks );
	}
	b2fKeepViscousBodies( f );
	b2fGatherShapes( f );
	b2fReturnViscousBodies( f );

	f->stepTime = 0.0f;
	f->stepSubSteps = 0;
	f->subStepTime = 0.0f;
	f->profile.total = b2GetMilliseconds( f->prepareTicks );
	f->profile.prepare = f->profile.total - f->profile.sleep;
}

// Sizes change once the step is done, reading the grid, densities, shapes and bodies of its last substep, so nothing
// the caller does between steps comes between the pass and what it reads, and the caller sees the sizes the next step
// moves. The step's reports come first, from the particles as the last substep left them.
void b2FinishFluid( b2fFluid* f )
{
	uint64_t start = b2GetTicks();
	b2fWakeReached( f );
	f->profile.sleep += b2GetMilliseconds( start );
	b2fFinishStep( f );

	uint64_t ticks = b2GetTicks();
	if ( b2fAdaptSizes( f ) )
	{
		f->profile.sizes = b2GetMilliseconds( ticks ) + f->targetsTime;
		f->profile.sizeChanges = f->sizeChanges;
		f->profile.measure = f->measureTime;
	}
	b2fRemoveSoaked( f );
	CountMoves( f );

	// The world's profile: the step timer starts after the prepare and stops before this, and the substeps ran inside
	// solve and its constraints (or in solve alone while no body is awake), so the prepare and the end of the step go
	// into step and the substeps come out of those two, which leaves them to the bodies. Step then covers the fluid's
	// total, and step less fluid is Box2D's own time.
	float finish = b2GetMilliseconds( start );
	float subSteps = f->subStepTime;
	f->profile.total += finish;
	b2Profile* p = &f->world->profile;
	p->step += f->profile.total - subSteps;
	p->solve = p->solve > subSteps ? p->solve - subSteps : 0.0f;
	p->constraints = p->constraints > subSteps ? p->constraints - subSteps : 0.0f;
	p->fluid = f->profile.total;
	p->fluidPrepare = f->profile.prepare;
	p->fluidSort = f->profile.sort;
	p->fluidDensity = f->profile.density;
	p->fluidCollide = f->profile.collide;
	p->fluidSleep = f->profile.sleep;
	p->fluidSizes = f->profile.sizes;
}

void b2FluidBeforeSubStep( b2fFluid* f )
{
	b2fApplyPending( f );
}

// Whether this substep sorts the awake particles and searches for their pairs, or goes by an earlier one's order and
// lists (b2FluidDef::searchSubSteps). The step's first substep always does, since anything may have changed between
// steps, and so does one after some particle fell asleep or woke, which changes the awake ones. Springs, thick liquid
// and sand read the lists in passes of their own, which take each pair listed to be within reach, so with any of those
// every substep searches.
static bool PlanSearch( b2fFluid* f, int subStepIndex )
{
	int round = f->def.searchSubSteps, place = subStepIndex % round;
	bool keeps = f->springy == false && f->thick == false && f->grainLiquids == 0;
	int later = keeps ? b2MinInt( round - 1 - place, f->stepSubStepCount - 1 - subStepIndex ) : 0;
	b2fSetSearch( f, keeps && place > 0 && f->pairsListed, later > 0 ? (float)later * f->h : 0.0f );
	return f->pairSettings.again == false;
}

void b2FluidSubStep( b2SubStepContext* context, int subStepIndex, float h, b2fFluid* f )
{
	f->stepTime += h;
	f->stepSubSteps += 1;
	if ( f->count == 0 )
	{
		return;
	}

	uint64_t start = b2GetTicks();
	uint64_t ticks = start;
	float sleepStart = f->profile.sleep;

	// Gravity cannot change during a step, so it is still the one b2PrepareFluid read
	f->h = h;

	b2fUpdateBodies( f );
	bool awakeBody = false;
	for ( int i = 0; i < f->bodies.count && awakeBody == false; ++i )
	{
		awakeBody = f->bodies.data[i].awake;
	}

	// Asleep particles are filed apart from the awake ones once some fall asleep or wake, and those near an awake body
	// wake before anything moves, and are filed with the awake ones (fluid_sleep.c)
	if ( b2fNeedsFiling( f ) )
	{
		b2fFileAsleep( f, context );
	}
	if ( awakeBody && f->settledCount > 0 )
	{
		uint64_t sleepTicks = b2GetTicks();
		bool woke = b2fWakeHeld( f );
		f->profile.sleep += b2GetMilliseconds( sleepTicks );
		if ( woke )
		{
			b2fFileAsleep( f, context );
		}
	}

	if ( f->activeCount == 0 )
	{
		b2fSortAwake( f, context );
		// All asleep, and nothing has moved since they were filed. Only shapes and bodies can wake the liquid, and they
		// change only between steps, apart from awake bodies, which move in every substep. So the first substep of a
		// step looks for them, and the rest only while some body near the liquid is awake.
		if ( subStepIndex > 0 && awakeBody == false )
		{
			float time = b2GetMilliseconds( start );
			f->profile.total += time;
			f->profile.sort += time - ( f->profile.sleep - sleepStart );
			f->subStepTime += time;
			return;
		}
	}
	else
	{
		b2fPredict( f, context );
		if ( PlanSearch( f, subStepIndex ) )
		{
			b2fSortAwake( f, context );
			b2fFindClosing( f, context, f->pairSettings.ahead );
		}
		else
		{
			b2fFindSleepCells( f, context );
		}
	}
	f->profile.sort += b2GetMillisecondsAndReset( &ticks ) - ( f->profile.sleep - sleepStart );

	// The sleep passes inside density and collide (b2fFindShell, b2fSpringGroups) time themselves into sleep
	float sleepBefore = f->profile.sleep;
	b2fFindContacts( f, context, subStepIndex == 0 );
	if ( f->springy )
	{
		b2fRelaxSprings( f, context );
	}
	b2fRelaxDensity( f, context );
	f->profile.density += b2GetMillisecondsAndReset( &ticks ) - ( f->profile.sleep - sleepBefore );

	sleepBefore = f->profile.sleep;
	b2fCollide( f, context );
	b2fUpdateVelocities( f, context );
	f->profile.collide += b2GetMillisecondsAndReset( &ticks ) - ( f->profile.sleep - sleepBefore );

	// What the size pass can do on the workers, once the last substep has moved the particles
	if ( f->stepSubSteps == f->stepSubStepCount )
	{
		b2fSoak( f, context );
		b2fSizeTargets( f, context );
	}
	float time = b2GetMilliseconds( start );
	f->profile.total += time;
	f->subStepTime += time;
}
