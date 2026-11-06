#pragma once

#include "ndspan/core/ndtools.hpp"
#include <ndspan/ndspan.hpp>
#include <xdiff/xdiff.hpp>

namespace grel{

XDIFF_USING_MATH

using ndspan::for_each, ndspan::Fastest;

// Allow compile time sizes
using ndspan::CArray2D, ndspan::FArray2D;

// ========== For large dynamic-size arrays ==========

// -------- Array aliases --------
template<typename T>
using FArray3D = ndspan::FArrayND<T, 3>;

template<typename T>
using FArray4D = ndspan::FArrayND<T, 4>;

template<typename T>
using FArray5D = ndspan::FArrayND<T, 5>;

// -------- View aliases ---------
template<typename T>
using FView3D = ndspan::FView3D<T, 0, 0, 0>;

template<typename T>
using FView4D = ndspan::FView4D<T, 0, 0, 0, 0>;

template<typename T>
using FView5D = ndspan::FView5D<T, 0, 0, 0, 0, 0>;

// -------------- xdiff --------------

template<typename T, size_t N>
using SD = xdiff::StaticState<N>;

template<typename T, size_t N>
using Array = xdiff::state_t<T, xdiff::StaticState<N>>;

template<typename T, size_t N>
using Dual = xdiff::Dual<T, SD<T, N>, 1>;

template<typename T, size_t N>
using Seed = xdiff::Seed<T, SD<T, N>, 1>;

template<typename T, size_t N>
using SeedVec = xdiff::SeedState<T, SD<T, N>, 1>;

// ===================================================

} // namespace grel