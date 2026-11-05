#pragma once


#include "ndspan/core/ndview.hpp"
#include "odecraft/Contracts/DenseDescriptor.hpp"
#include "xdiff/dual/dual_decls.hpp"
#include <odecraft/odecraft.hpp>

using ndspan::CArray2D, ndspan::FArray2D;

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

// -------------- xdiff - contracts --------------

template<typename T, size_t N>
using SD = ode::contracts::common::SD<N>;

template<typename T, size_t N>
using Array = ode::contracts::common::State<T, N>;

template<typename T, size_t N>
using Dual = xdiff::Dual<T, ode::contracts::common::SD<N>, 1>;

template<typename T, size_t N>
using Seed = xdiff::Seed<T, ode::contracts::common::SD<N>, 1>;

template<typename T, size_t N>
using SeedVec = xdiff::SeedState<T, ode::contracts::common::SD<N>, 1>;