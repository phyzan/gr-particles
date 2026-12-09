#pragma once

#include "diffeo/coordinates/coordinates.hpp"
#include <odecraft/Contracts/DenseDescriptor.hpp>
#include <diffeo/diffeo.hpp>



// The array type of the states and rhs-states, and their resize_like
template<size_t N>
struct StreamLineGetter{

    static_assert(N > 0, "A stream line has a static size");

    template<typename S>
    using type = geom::Vector<S, N>;

    template<typename To, typename From>
    static void resize_like(type<To>& /*dst*/, const type<From>& /*ref*/){
        // static shape, do nothing
    }
};

template<typename CoordSys>
struct LineCoordGetter{

    static_assert(CoordSys::N > 0, "A stream line has a static size");

    template<typename S>
    using type = geom::Coordinates<CoordSys, S>;

    template<typename To, typename From>
    static void resize_like(type<To>& /*dst*/, const type<From>& /*ref*/){
        // static shape, do nothing
    }
};

template<typename CoordSys>
struct StreamLineDescriptor : ode::contracts::ArraySystemDescriptor<LineCoordGetter<CoordSys>, StreamLineGetter<CoordSys::N>, CoordSys::N>{};
