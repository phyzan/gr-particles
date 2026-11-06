#pragma once

#include <utils.hpp>


namespace grel{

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
    static void fill_jac(FArray2D<T, N, N>& jac, const NewCoords<T> xprime){
        Coords<Dual<T, N>> x;
        NewCoords<Dual<T, N>> xp;
        const SeedVec<T, N> seeds = xdiff::make_seeds<T, SD<T, N>, 1>(xprime.data);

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
    static void fill_jac_prime(FArray2D<T, N, N>& jac, const Coords<T> x){
        NewCoords<Dual<T, N>> xprime;
        Coords<Dual<T, N>> y;
        SeedVec<T, N> seeds = xdiff::make_seeds<T, SD<T, N>, 1>(x.data);

        for (size_t i = 0; i < N; ++i){
            y[i] = seeds[i];
        }
        Derived::fill_xprime(xprime, y);

        for_each<Fastest::Right>([&](size_t i, size_t j){
            jac(i, j) = xprime[i].grad()[j];
        }, N, N);
    }

};


} // namespace grel