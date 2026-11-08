#pragma once

#include "ndspan/core/ndtools.hpp"
#include "odecraft/Toolkit/Tools.hpp"
#include <ndspan/ndspan.hpp>
#include <xdiff/xdiff.hpp>

namespace grel{

XDIFF_USING_MATH

using ndspan::for_each, ndspan::Fastest;

// Allow compile time sizes
using ndspan::CArray2D, ndspan::FArray2D, ndspan::CView2D, ndspan::FView2D;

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


// ------ Constants to optimize working with Duals ------

namespace detail {

template<typename T>
struct constant_type_getter{
    using type = T;
};

template<typename T, typename GD, int Order>
struct constant_type_getter<xdiff::Dual<T, GD, Order>>{
    using type = T;
};

template<typename T, typename GD, int Order>
struct constant_type_getter<xdiff::Seed<T, GD, Order>>{
    using type = T;
};

} // namespace grel::detail

template<typename T>
using param_t = detail::constant_type_getter<T>::type;

// ------- optimize for heap-allocated scalar types ------

using ode::cache_t;

} // namespace grel