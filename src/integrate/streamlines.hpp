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
#include "interp/em_interp.hpp"
#include "interp/utils.hpp"
#include "odecraft/OdeSystem/SystemTraits.hpp"
#include "odecraft/Toolkit/Tools.hpp"
#include "odecraft/VectorFields/VectorFields.hpp"
#include <algorithm>
#include <cmath>
#include <contracts/lines.hpp>
#include <odecraft/odecraft.hpp>
#include <diffeo/diffeo.hpp>
#include <utility>

using oct::Real;

template<typename CoordSys>
using LineSD = StreamLineDescriptor<CoordSys>;

template<oct::MHD Physics, typename MetricType>
struct InterpolatedMagneticField{
public:
    using CoordSys = typename MetricType::CoordSys;
    using SD = LineSD<CoordSys>;
    using JacMat = ode::jacmat_t<Real, SD>;
    using Coords = geom::Coordinates<CoordSys, Real>;

    InterpolatedMagneticField(oct::EMInterpolator<Physics, MetricType> interpolator, geom::Coordinates<CoordSys, Real> coord_scale) :
        interpolator_(std::move(interpolator)),
        xmin{interpolator_.tree().grid()->xmin()},
        xmax{interpolator_.tree().grid()->xmax()},
        fd_(std::move(coord_scale)) {}

    /// @brief The magnetic field, normalized in the coordinate space (not true gr-norm)
    void rhs(geom::Vector<Real, 3>& out, geom::Coordinates<CoordSys, Real> x) const {
        /*
        The direction of the magnetic field, as a vector field in the coordinates x of its grid:

            dx^i/ds = B^i/|B|,   |B|^2 = sum_i (B^i)^2

        Its lines are the ones of B^i, but the parameter s is their length in the coordinates x. Along B^i itself it
        would depend on |B|, which spans many orders of magnitude, so no length or step would suit all the lines.

        Past the edges along s and vartheta the field is the one on the edge, so that a line crosses them smoothly.
        */
        for (size_t d = 0; d < 2; ++d){ // the interpolator wraps phi_ks by itself
            x[d] = std::clamp(x[d], xmin[d], std::nextafter(xmax[d], xmin[d])); // the grid is half-open
        }
        out.fastor().fill(0);
        interpolator_.interp_b(out, x);
        const Real norm = std::hypot(out(0), out(1), out(2));
        if (norm > 0){
            for (size_t d = 0; d < 3; ++d){
                out(d) /= norm;
            }
        }
    }

    void jac(JacMat& out, const geom::Coordinates<CoordSys, Real>& coords) const {
        fd_.jac([&](auto& xdot, const auto& x){
            this->rhs(xdot, x);
        }, out, coords);
    }

private:
    oct::EMInterpolator<Physics, MetricType> interpolator_;
    geom::Coordinates<CoordSys, Real> xmin;
    geom::Coordinates<CoordSys, Real> xmax;
    ode::sys::FinDiffTrait<Real, LineSD<CoordSys>> fd_;
};


template<oct::MHD Physics, typename MetricType>
auto get_vector_field(oct::EMInterpolator<Physics, MetricType> interpolator, geom::Coordinates<typename MetricType::CoordSys, Real> coord_scale){
    using SD = LineSD<typename MetricType::CoordSys>;
    InterpolatedMagneticField<Physics, MetricType> ode_system(std::move(interpolator), coord_scale);
    return ode::VectorField<Real, SD, InterpolatedMagneticField<Physics, MetricType>> {std::move(ode_system)};
}
