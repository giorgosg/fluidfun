// SPDX-License-Identifier: MIT
// The density and pair passes' loops, and the surface's, at width 8, AVX2, built as contact_solver_w8.c is and picked at run time
#define B2_SIMD_WIDTH 8

#include "core.h"

#if defined( B2_SIMD_AVX2 )

#if defined( _MSC_VER ) && !defined( __clang__ ) && !defined( __AVX2__ )
#error "MSVC must compile this file with /arch:AVX2, or define BOX2D_DISABLE_SIMD"
#endif

#include <immintrin.h>

B2_AVX2_BEGIN

#include "fluid_wide.inl"
#include "fluid_density_wide.inl"
#include "fluid_pairs_wide.inl"
#include "fluid_surface_wide.inl"
#include "fluid_viscous_wide.inl"

B2_AVX2_END

#endif
