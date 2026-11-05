#pragma once


#include <utils.hpp>
#include "linalg.hpp"
#include "xdiff/dual/dual_decls.hpp"

namespace grel{

ODECRAFT_USING_MATH;
/*
Derive from this struct for various types of coordinate systems,
with a template parameter for the scalar type, and an empty body.
For example:


template<typename T>
struct CartesianCoords : BaseCoordSys<CartesianCoords<T>, T, 3>{};

This seems redundant, but the coordinate system struct name
serves as an identifier of the coordinate system,
and can be passed around as a template parameter in the metric
or coordinate transformations
*/
template<typename Derived, typename T, size_t NDIM>
struct BaseCoordSys{
    static constexpr size_t N = NDIM;
    std::array<T, N> coords;
};

template<typename Derived, size_t NDIM, template<typename T> typename CoordSys>
class BaseMetric{
public:

    template<typename T>
    using Coords = CoordSys<T>;

    static constexpr size_t N = NDIM;

    // =========== MUST OVERRIDDE ===========
    template<typename T>
    static void fill_gcov(FArray2D<T, N, N>& out, const CoordSys<T>& coords){
        Derived::template fill_gcov<T>(out, coords);
    }
    // ======================================

    template<typename T>
    static void fill_gcont(FArray2D<T, N, N>& out, const CoordSys<T>& coords){
        FArray2D<T, N, N> gcov;
        fill_gcov(gcov, coords);
        invert_mat(out, gcov);
    }

    template<typename T>
    static T gcov_det(const CoordSys<T>& coords){
        FArray2D<T, N, N> out;
        fill_gcov(out, coords);
        return detLU(out);
    }

};

template<typename Derived, size_t NDIM, template<typename T> typename CoordSys, template<typename T> typename NewCoordSys>
class BaseCoordTransform{
public:
    static constexpr size_t N = NDIM;
    // CoordSys<T>::N must be equal to NewCoordSys<T>::N

    // =========== MUST OVERRIDDE ===========
    /// @brief Compute x(x')
    template<typename T>
    static void fill_x(CoordSys<T>& x, const NewCoordSys<T>& xprime){
        Derived::fill_x(x, xprime);
    }

    ///@brief Compute x'(x)
    template<typename T>
    static void fill_xprime(NewCoordSys<T>& xprime, const CoordSys<T>& x){
        Derived::fill_xprime(xprime, x);
    }
    // ======================================

    ///@brief fills J = dx/dx'
    template<typename T>
    static void fill_jac(CArray2D<T, N, N>& jac, const NewCoordSys<T>& xprime){
        CoordSys<Dual<T, N>> x;
        NewCoordSys<Dual<T, N>> xp;
        Array<T, N> coords(xprime.coords.data());
        const SeedVec<T, N> seeds = xdiff::make_seeds<T, SD<T, N>, 1>(coords);

        for (size_t i = 0; i < N; ++i){
            xp.coords[i] = seeds[i];
        }
        fill_x(x, xp);

        for (size_t i = 0; i < N; ++i){
            for (size_t j = 0; j < N; ++j){
                jac(i, j) = x.coords[i].grad()[j];
            }
        }
    }

    ///@brief fills J' = dx'/dx, should produce be the inverse of fill_jac
    template<typename T>
    static void fill_jac_prime(CArray2D<T, N, N>& jac, const CoordSys<T>& x){
        NewCoordSys<Dual<T, N>> xprime;
        CoordSys<Dual<T, N>> y;
        Array<T, N> coords(x.coords.data());
        SeedVec<T, N> seeds = xdiff::make_seeds<T, SD<T, N>, 1>(coords);

        for (size_t i = 0; i < N; ++i){
            y.coords[i] = seeds[i];
        }
        fill_xprime(xprime, y);

        for (size_t i = 0; i < N; ++i){
            for (size_t j = 0; j < N; ++j){
                jac(i, j) = xprime.coords[i].grad()[j];
            }
        }
    }

};

/*
Perform template instantiations for various
transformation formulas. This is independent of the metric tensor,
only describes coordinate transformations.

template<>
class CooordTransform<Cartesian, Spherical>
    : public BaseCoordTransform<CooordTransform<Cartesian, Spherical>, 3>
{
    ...    
}
*/
template<template<typename T> typename CoordSys, template<typename T> typename NewCoordSys>
class CoordTransform;

namespace detail{

/*
CoordTransform<CoordSys, NewCoordSys>, where CoordsType = CoordSys<T>. Deducing CoordSys from a type
gives the class template itself, which matches the CoordTransform specializations. An alias template
of it (like LocalMetric::Coords) does not, in either g++ or clang++.
*/
template<typename CoordsType, template<typename> typename NewCoordSys>
struct getter_coord_transform;

template<template<typename> typename CoordSys, typename T, template<typename> typename NewCoordSys>
struct getter_coord_transform<CoordSys<T>, NewCoordSys>{
    using type = CoordTransform<CoordSys, NewCoordSys>;
};

} // namespace detail


template<typename T, typename Metric>
class LocalMetric{
public:
    static constexpr size_t N = Metric::N;

    template<typename U>
    using Coords = Metric::template Coords<U>;

    LocalMetric(const Coords<T>& coords) : coords_(coords) {
        Metric::fill_gcov(g_cov, coords);
    }

    template<template<typename> typename NewCoordSys>
    void get_gcov(FArray2D<T, N, N>& out, NewCoordSys<T> /**/) const {
        using Transform = detail::getter_coord_transform<Coords<T>, NewCoordSys>::type;
        NewCoordSys<T> xprime;
        Transform::fill_xprime(xprime, coords_);

        CArray2D<T, N, N> jac;
        Transform::fill_jac(jac, xprime);

        out.fill(0);
        ndspan::for_each([&](size_t mu, size_t nu, size_t a, size_t b){
            out(mu, nu) += jac(a, mu) * g_cov(a, b) * jac(b, nu);
       }, N, N, N, N);
    }

private:
    Coords<T> coords_;
    FArray2D<T, N, N> g_cov;
};

} // namespace grel