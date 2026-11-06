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
template<typename Derived, size_t NDIM>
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
class BaseMetric{
public:

    using CoordSys = CoordSystem;

    template<typename T>
    using Coords = Coordinates<CoordSys, T>;

    static constexpr size_t N = CoordSys::N;

    // =========== MUST OVERRIDDE ===========
    template<typename T>
    static void fill_gcov(FArray2D<T, N, N>& out, const Coords<T>& coords){
        Derived::template fill_gcov<T>(out, coords);
    }
    // ======================================

    template<typename T>
    static void fill_gcont(FArray2D<T, N, N>& out, const Coords<T>& coords){
        FArray2D<T, N, N> gcov;
        fill_gcov(gcov, coords);
        invert_mat(out, gcov);
    }

    template<typename T>
    static T gcov_det(const Coords<T>& coords){
        FArray2D<T, N, N> out;
        fill_gcov(out, coords);
        return detLU(out);
    }

};

template<typename Derived, size_t NDIM, typename CoordSys, typename NewCoordSys>
class BaseCoordTransform{
public:
    static constexpr size_t N = NDIM;
    // CoordSys::N must be equal to NewCoordSys::N

    template<typename T>
    using Coords = Coordinates<CoordSys, T>;

    template<typename T>
    using NewCoords = Coordinates<NewCoordSys, T>;

    // =========== MUST OVERRIDDE ===========
    /// @brief Compute x(x')
    template<typename T>
    static void fill_x(Coords<T>& x, const NewCoords<T>& xprime){
        Derived::fill_x(x, xprime);
    }

    ///@brief Compute x'(x)
    template<typename T>
    static void fill_xprime(Coords<T>& xprime, const NewCoords<T>& x){
        Derived::fill_xprime(xprime, x);
    }
    // ======================================

    ///@brief fills J = dx/dx'
    template<typename T>
    static void fill_jac(CArray2D<T, N, N>& jac, const NewCoords<T>& xprime){
        Coords<Dual<T, N>> x;
        NewCoords<Dual<T, N>> xp;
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
    static void fill_jac_prime(CArray2D<T, N, N>& jac, const Coords<T>& x){
        NewCoords<Dual<T, N>> xprime;
        Coords<Dual<T, N>> y;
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
template<typename CoordSys, typename NewCoordSys>
class CoordTransform;


template<typename T, typename Metric>
class LocalMetric{
public:
    static constexpr size_t N = Metric::N;

    using CoordSys = Metric::CoordSys;

    template<typename U>
    using Coords = Coordinates<CoordSys, T>;

    LocalMetric(const Coords<T>& coords) : coords_(coords) {
        Metric::fill_gcov(g_cov, coords);
    }

    template<typename NewCoordSys>
    void get_gcov(FArray2D<T, N, N>& out) const {
        using Transform = CoordTransform<CoordSys, NewCoordSys>;

        Coordinates<NewCoordSys, T> xprime;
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