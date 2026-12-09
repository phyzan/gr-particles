#pragma once

/*
Assume a vector field V = v^i dx_i,
where v^i are its contravariant components

The module integrates the system of equations

d 
-- x^i = v^i (x)
dt

so that the integrated x^i(t) represents a flow line along the vector field

The `t` parameter here is simply the integratio parameter, and not
the time. Besides, a flow line is derived from a "snapshot" of the vectorfield,
so even for a time-dependent vectorfield, it remains frozen while we integrate
over the flow line.
*/

#include "diffeo/coordinates/coordinates.hpp"
#include "diffeo/einsum/tensors.hpp"
#include "odecraft/DenseOde/OdeInt.hpp"
#include "odecraft/OdeResult/OdeResult.hpp"
#include <contracts/lines.hpp>
#include <odecraft/odecraft.hpp>
#include <utility>

template<typename F, typename T, size_t N, typename CoordSys>
concept isVecField =
    requires(F f, geom::Vector<T, N>& out,
             const geom::Coordinates<CoordSys, T>& x)
    {
        { f(out, x) } -> std::same_as<void>;
    };

template<typename CoordSys, typename T, isVecField<T, CoordSys::N, CoordSys> F, typename Stepper>
ode::OdeResult<T, StreamLineDescriptor<CoordSys>> integrate_field_line(const F& f, geom::Coordinates<CoordSys, T> x0, T length, T rtol, T atol, T min_step, T max_step, T stepsize, size_t n_points, Stepper /*stepper*/){

// Stepper /*stepper*/, OdeType ode, T t0, State q0, RealState rtol, RealRhs atol, T min_step=0, T max_step=0, T stepsize=0, int dir=1, EventList<T, State> events={}

    using Coords = geom::Coordinates<CoordSys, T>;
    Coords rtol_full;
    rtol_full.data.fill(rtol);

    geom::Vector<T, CoordSys::N> atol_full;
    atol_full.fastor().fill(atol);

    ode::ODE<T, StreamLineDescriptor<CoordSys>> ode(Stepper{},
        ode::OdeData{
            [&](geom::Vector<T, CoordSys::N>& xdot, const T& /*t*/, const Coords& x){
                f(xdot, x);
            },
        },
        T{0}, std::move(x0), std::move(rtol_full), std::move(atol_full),
        min_step, max_step, stepsize
    );

    ode::OdeResult<T, StreamLineDescriptor<CoordSys>> result;

    std::vector<T> points(n_points + 1);
    const T ds = length / n_points;
    points[0] = 0;
    for (size_t i = 1; i < n_points; ++i){
        points[i] = ds*i;
    }
    points.back() = length;

    ode.integrate_until(&result, length, {}, nullptr, points);
    return result;
}