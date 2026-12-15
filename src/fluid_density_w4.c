// SPDX-License-Identifier: MIT
// The density pass's neighbour loop at width 4: SSE2 (wasm: SIMD128) or NEON, or scalar where there is no SIMD
#define B2_SIMD_WIDTH 4
#include "fluid_density_wide.inl"
