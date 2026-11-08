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

template<typename CoordSys, typename T>
struct ParameterHolder;

template<typename T, typename CoordSys, typename NewCoordSys>
class Jacobian;

template<typename CoordSys, typename T>
using Parameters = ParameterHolder<CoordSys, param_t<T>>;

/*
Should not be Coords get_coords(const NewCoords& xB);
because Coords& allows for `out` to be initialized with extra parameters
and the get_coords implementation fills `out` using those parameters.
Initializing `out` inside `get_coords` cannot produce `out` with these
requested parameters.
*/
template<typename Coords, typename NewCoords>
void get_coords(Coords& xA, const NewCoords& xB){
    static_assert(sizeof(Coords) == 0, "get_coords not implemented for this coordinate transformation");
}

// Only initialize any `x`'s extra parameters, not its coordinates
template<typename T, typename CoordSys, typename NewCoordSys>
void get_dxdX(
    Jacobian<T, CoordSys, NewCoordSys>& out,
    const Coordinates<NewCoordSys, T>& xB,
    Parameters<CoordSys, T> pA);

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

    /// @brief Compute J = dx'/dx at the current coordinates
    template<typename NewCoordSys>
    Jacobian<T, NewCoordSys, CoordSys> dXdx(
        const Parameters<NewCoordSys, T>& pB) const{
        
        Jacobian<T, NewCoordSys, CoordSys> out;
        get_dxdX(out, *THIS, pB);
        return out;
    }

    std::array<T, N> data;
    [[no_unique_address]] Parameters<CoordSys, T> params;
};


/// @brief Default implementation. Template-specialize the `CoordSys` for custom implementation.
template<typename CoordSys, typename T>
struct Coordinates : BaseCoordinates<CoordSys, T> {};


/*
If a coordinate system has parameters, store them in this struct,
after template-specializing it
*/
template<typename CoordSys, typename T>
struct ParameterHolder{};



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
    Jacobian<T, CoordSys, NewCoordSys>& out,
    const Coordinates<NewCoordSys, T>& xB,
    Parameters<CoordSys, T> pA
    ){
    
    static constexpr size_t N = CoordSys::N;
    static_assert(NewCoordSys::N == N, "Invalid coordinate transformation");

    Coordinates<CoordSys, Dual<T, N>> xA{};
    xA.params = std::move(pA);

    Coordinates<NewCoordSys, Dual<T, N>> xBd{};
    xBd.params = xB.params;
    const SeedVec<T, N> xBs = xdiff::make_seeds<T, SD<T, N>, 1>(xB.data);
    for (size_t i = 0; i < N; ++i){
        xBd[i] = xBs[i];
    }

    get_coords(xA, xBd);

    for_each<Fastest::Right>([&](size_t i, size_t j){
        // TODO this would be more cache-friendly if
        // the jacobian was row-major
        out(i, j) = xA[i].grad()[j];
    }, N, N);
}


} // namespace grel