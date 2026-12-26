#pragma once


#include <ndspan/ndspan.hpp>
#include <xdiff/xdiff.hpp>

// Lets clang warn when a returned view outlives the object it points into. Other compilers ignore it.
#ifdef __has_cpp_attribute
#  if __has_cpp_attribute(clang::lifetimebound)
#    define LIFETIMEBOUND [[clang::lifetimebound]]
#  endif
#endif
#ifndef LIFETIMEBOUND
#  define LIFETIMEBOUND
#endif



using Real = double;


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
