#pragma once

#include "geom/linalg.hpp"
#include <cstddef>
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
struct Coordinates;



template<typename T, typename CoordSys, typename NewCoordSys>
class Jacobian;

/*
Should not be Coords get_coords(const NewCoords& xp);
because Coords& allows for `out` to be initialized with extra parameters
and the get_coords implementation fills `out` using those parameters.
Initializing `out` inside `get_coords` cannot produce `out` with these
requested parameters.
*/
template<typename Coords, typename NewCoords>
void get_coords(Coords& x, const NewCoords& xp){
    static_assert(sizeof(Coords) == 0, "get_coords not implemented for this coordinate transformation");
}

// `x` may contain garbage coordinates
template<typename T, typename CoordSys, typename NewCoordSys>
void get_dxdX(
    Jacobian<T, CoordSys, NewCoordSys>& jac,
    const Coordinates<NewCoordSys, T>& xp,
    Coordinates<CoordSys, T> x);

template<typename CoordSys, typename T>
struct BaseCoordinates{

    using CoordinateSystem = CoordSys;
    using Derived = Coordinates<CoordSys, T>;

    static constexpr size_t N = CoordSys::N;

    template<std::integral Int>
    inline const T& operator[](Int i) const {
        assert(i >= 0 && i < CoordSys::N && "Index out of bounds");
        return data[i];
    }

    template<std::integral Int>
    inline T& operator[](Int i) {
        assert(i >= 0 && i < CoordSys::N && "Index out of bounds");
        return data[i];
    }

    /// @brief Compute J = dx'/dx at these coordinates. `xp` may contain garbage coordinates, only its parameters are used
    template<typename NewCoordSys>
    Jacobian<T, NewCoordSys, CoordSys> dXdx(
        const Coordinates<NewCoordSys, T>& xp) const{
        
        Jacobian<T, NewCoordSys, CoordSys> out;
        get_dxdX(out, *THIS, xp);
        return out;
    }

    /// @brief Compute J = dx/dx' at these coordinates. `xp` may contain garbage coordinates, only its parameters are used
    template<typename NewCoordSys>
    Jacobian<T, CoordSys, NewCoordSys> dxdX(
        Coordinates<NewCoordSys, T> xp) const{
        
        // Is it faster to invert the matrix
        // or call the get_dxdX of the inverse transformation ?

        // Possibly inverting the matrix is faster, because the inverse
        // transformation can have calls to math libraries.
        // Here however, we use the inverse transformation,
        // because to do it using inverting the matrix can be done
        // simply by calling jac.inv();
        // In any case, derived classes can override this

        get_coords(xp, *THIS);
        return xp.dXdx(*THIS);
    }

    // ----------------- Can override these -------------------

    ///@brief Override if `Coordinates<Coordsys, T>` is template-specialized
    template<typename U>
    Coordinates<CoordSys, U> cast() const {
        Coordinates<CoordSys, U> res;
        for (size_t i = 0; i < CoordSys::N; ++i){
            res.data[i] = data[i];
        }
        return res;
    }

    std::array<T, N> data;
};


/// @brief Default implementation. Template-specialize the `CoordSys` for custom implementation.
template<typename CoordSys, typename T>
struct Coordinates : BaseCoordinates<CoordSys, T> {};





/// @brief J = dx/dx', x = CoordSys, x' = NewCoordSys
template<typename T, typename CoordSys, typename NewCoordSys>
class Jacobian{
    static_assert(CoordSys::N == NewCoordSys::N, "Transformation unsupported");
public:
    static constexpr size_t N = CoordSys::N;
    Jacobian() = default;

    Jacobian(const FArray2D<T, N, N>& matrix) : mat(matrix) {}

    template<std::integral Int>
    const T& operator()(Int i, Int j) const {
        return mat(i, j);
    }

    template<std::integral Int>
    T& operator()(Int i, Int j){
        return mat(i, j);
    }

    Jacobian<T, NewCoordSys, CoordSys> inv() const {
        Jacobian<T, NewCoordSys, CoordSys> out;
        linalg::invert_mat(out.raw_matrix(), mat);
        return out;
    }

    FArray2D<T, N, N>& raw_matrix(){
        return mat;
    }

    const FArray2D<T, N, N>& raw_matrix() const {
        return mat;
    }

private:
    FArray2D<T, N, N> mat;
    // TODO maybe for most operations it is more
    // cache-friendly to use a Row-major jacobian ?
};

/** 
 @brief Compute J = dx/dx'
 @note Calls x(x') using get_coords(x, x');
*/
template<typename T, typename CoordSys, typename NewCoordSys>
void get_dxdX(
    Jacobian<T, CoordSys, NewCoordSys>& jac,
    const Coordinates<NewCoordSys, T>& xp,
    Coordinates<CoordSys, T> x // may contain garbage coordinates
    ){
    
    
    static constexpr size_t N = CoordSys::N;
    static_assert(NewCoordSys::N == N, "Invalid coordinate transformation");
    Coordinates<CoordSys, Dual<T, N>> x_d = x.template cast<Dual<T, N>>();
    Coordinates<NewCoordSys, Dual<T, N>> xp_d = xp.template cast<Dual<T, N>>();
        
    const SeedVec<T, N> xp_seeds = xdiff::make_seeds<T, SD<T, N>, 1>(xp.data);
    for (size_t i = 0; i < N; ++i){
        xp_d[i] = xp_seeds[i];
    }

    get_coords(x_d, xp_d);

    for_each<Fastest::Right>([&](size_t i, size_t j){
        // TODO this would be more cache-friendly if
        // the jacobian was row-major
        jac(i, j) = x_d[i].grad()[j];
    }, N, N);
}



} // namespace grel