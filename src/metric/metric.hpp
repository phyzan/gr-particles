#pragma once


#include <utils.hpp>
#include "linalg.hpp"
#include "ndspan/core/arrays.hpp"
#include "ndspan/core/ndtools.hpp"
#include "xdiff/dual/dual_decls.hpp"

namespace grel{

ODECRAFT_USING_MATH;

using ndspan::for_each;
using ndspan::Fastest;
/*
Derive from this struct for various types of coordinate systems,
with an empty body. For example:


struct Cartesian3D : BaseCoordSys<3> {};

This seems redundant, but the coordinate system struct name
serves as an identifier of the coordinate system,
and can be passed around as a template parameter in the metric
or coordinate transformations. The coordinates themselves, for a scalar
type T, are Coordinates<CoordSys, T>, which can be specialized to add
named accessors (see coordsys.hpp).
*/
template<size_t NDIM>
struct BaseCoordSys{
    static constexpr size_t N = NDIM;
};

template<typename CoordSys, typename T>
struct BaseCoordinates{

    using CoordinateSystem = CoordSys;

    template<std::integral Int>
    inline const T& operator[](Int i) const {
        return data[i];
    }

    template<std::integral Int>
    inline T& operator[](Int i) {
        return data[i];
    }

    std::array<T, CoordSys::N> data;
};


template<typename CoordSys, typename T>
struct Coordinates : BaseCoordinates<CoordSys, T> {};

template<typename Derived, typename CoordSystem>
struct BaseMetric{

    using CoordSys = CoordSystem;

    template<typename T>
    using Coords = Coordinates<CoordSys, T>;

    static constexpr size_t N = CoordSys::N;

    // =========== MUST OVERRIDDE ===========
    template<typename T>
    static void fill_gcov(FArray2D<T, N, N>& out, const Coords<T>& coords){
        static_assert(sizeof(T)==0, "Must override fill_gcov");
    }
    // ======================================

    template<typename T>
    static void fill_gcont(FArray2D<T, N, N>& out, const Coords<T>& coords){
        FArray2D<T, N, N> gcov;
        Derived::fill_gcov(gcov, coords);
        invert_mat(out, gcov);
    }

    template<typename T>
    static T gcov_det(const Coords<T>& coords){
        FArray2D<T, N, N> out;
        Derived::fill_gcov(out, coords);
        return detLU(out);
    }

};

/*
Specialize this for various transformation formulas.
This is independent of the metric tensor, only describes coordinate transformations.

template<>
class CoordTransform<Cartesian, Spherical>
    : public BaseCoordTransform<Cartesian, Spherical>
{
    ...
}
*/
template<typename CoordSys, typename NewCoordSys>
class CoordTransform;


template<typename CoordSys, typename NewCoordSys>
class BaseCoordTransform{

    using Derived = CoordTransform<CoordSys, NewCoordSys>;

public:
    static constexpr size_t N = CoordSys::N;
    static_assert(CoordSys::N == NewCoordSys::N, "Cannot transform to coordinates of different dimension");

    template<typename T>
    using Coords = Coordinates<CoordSys, T>;

    template<typename T>
    using NewCoords = Coordinates<NewCoordSys, T>;

    // =========== MUST OVERRIDDE ===========
    // Compute x(x')
    template<typename T>
    static void fill_x(Coords<T>& x, const NewCoords<T>& xprime){
        static_assert(sizeof(T)==0, "Must override fill_x");
    }

    // Compute x'(x)
    template<typename T>
    static void fill_xprime(NewCoords<T>& xprime, const Coords<T>& x){
        static_assert(sizeof(T)==0, "Must override fill_xprime");
    }
    // ======================================

    ///@brief fills J = dx/dx'
    template<typename T>
    static void fill_jac(FArray2D<T, N, N>& jac, const NewCoords<T>& xprime){
        Coords<Dual<T, N>> x;
        NewCoords<Dual<T, N>> xp;
        Array<T, N> coords(xprime.data.data());
        const SeedVec<T, N> seeds = xdiff::make_seeds<T, SD<T, N>, 1>(coords);

        for (size_t i = 0; i < N; ++i){
            xp[i] = seeds[i];
        }
        Derived::fill_x(x, xp);

        for_each<Fastest::Right>([&](size_t i, size_t j){
            jac(i, j) = x[i].grad()[j];
        }, N, N);
    }

    ///@brief fills J' = dx'/dx, should produce be the inverse of fill_jac
    template<typename T>
    static void fill_jac_prime(FArray2D<T, N, N>& jac, const Coords<T>& x){
        NewCoords<Dual<T, N>> xprime;
        Coords<Dual<T, N>> y;
        Array<T, N> coords(x.data.data());
        SeedVec<T, N> seeds = xdiff::make_seeds<T, SD<T, N>, 1>(coords);

        for (size_t i = 0; i < N; ++i){
            y[i] = seeds[i];
        }
        Derived::fill_xprime(xprime, y);

        for_each<Fastest::Right>([&](size_t i, size_t j){
            jac(i, j) = xprime[i].grad()[j];
        }, N, N);
    }

};

template<typename T, typename Metric>
class LocalMetric{
public:
    static constexpr size_t N = Metric::N;

    using CoordSys = Metric::CoordSys;

    template<typename U>
    using Coords = Coordinates<CoordSys, U>;

    LocalMetric(const Coords<T>& coords) : coords_(coords) {
        Metric::fill_gcov(g_cov, coords);
    }

    template<typename NewCoordSys>
    void get_gcov(FArray2D<T, N, N>& out) const {
        using Transform = CoordTransform<CoordSys, NewCoordSys>;

        Coordinates<NewCoordSys, T> xprime;
        Transform::fill_xprime(xprime, coords_);

        FArray2D<T, N, N> jac;
        Transform::fill_jac(jac, xprime);

        // out = J^T g J, in two N^3 steps. Every array is column-major, so the innermost loops only
        // walk contiguous columns: first tmp = g J, then out(mu, nu) = J(:, mu) . tmp(:, nu).
        FArray2D<T, N, N> tmp;
        tmp.fill(T(0));
        for (size_t nu = 0; nu < N; ++nu){
            for (size_t b = 0; b < N; ++b){
                const T r = jac(b, nu);
                for (size_t a = 0; a < N; ++a){
                    tmp(a, nu) += g_cov(a, b) * r;
                }
            }
        }

        for (size_t nu = 0; nu < N; ++nu){
            for (size_t mu = 0; mu < N; ++mu){
                T s{0};
                for (size_t a = 0; a < N; ++a){
                    s += jac(a, mu) * tmp(a, nu);
                }
                out(mu, nu) = s;
            }
        }
    }

private:
    Coords<T> coords_;
    FArray2D<T, N, N> g_cov;
};

} // namespace grel