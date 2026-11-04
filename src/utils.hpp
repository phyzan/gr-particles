#pragma once


#include "odecraft/Contracts/DenseDescriptor.hpp"
#include "xdiff/dual/dual_decls.hpp"
#include <odecraft/odecraft.hpp>

using ndspan::CArray2D, ndspan::FArray2D;

template<typename T>
using FArray3D = ndspan::FArrayND<T, 3>;

template<typename T>
using FArray5D = ndspan::FArrayND<T, 5>;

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