#pragma once


#include <odecraft/odecraft.hpp>

using ndspan::CArray2D, ndspan::FArray2D;

template<typename T>
using FArray3D = ndspan::FArrayND<T, 3>;

template<typename T>
using FArray5D = ndspan::FArrayND<T, 5>;

template<typename T, size_t N>
using Dual = xdiff::Dual<T, N, 1, xdiff::Layout::Nested>;

template<typename T, size_t N>
using SeedVec = xdiff::SeedVector<T, N, 1, xdiff::Layout::Nested>;

