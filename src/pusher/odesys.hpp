#pragma once

#include <diffeo/diffeo.hpp>
#include <contracts/particles.hpp>
#include <odecraft/odecraft.hpp>
#include "../interp/utils.hpp"

using namespace geom;

/*
The Rhs of the Lorentz force, a callable: ode::define_ode_system makes an ode system out of it.
Generic over the em-field getter and the metric, so it is defined in this header.
Specific instantiations can be compiled once in a .cpp, with extern template declarations here.
*/
template<typename ADM, typename Callable>
struct GRLorentz{

    using CoordSys = typename ADM::CoordSys;
    using Coords = Coordinates<CoordSys, Real>;

    inline static const Tensor<Real, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> epsilon = [](){
        Tensor<Real, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> out;
        linalg::fill_levi_civita<3, 3>(out);
        return out;
    }();

    Callable em; // em(e_i_out, b^i_out, x^i_in, sqrt(g))
    ADM metric;
    Real q_over_m = 0;

    void operator()(RhsState<Real, CoordSys>& out, const Real& t, const State<Real, CoordSys>& q) const;

};


template<typename ADM, typename Callable>
GRLorentz<ADM, Callable> get_lorentz_force_rhs(Callable em_getter, ADM metric, Real q_over_m);

// TODO : Allow for time-dependent em-fields


// ================================ Definitions ================================

template<typename ADM, typename Callable>
void GRLorentz<ADM, Callable>::operator()(RhsState<Real, CoordSys>& out, const Real& /*t*/, const State<Real, CoordSys>& q) const {

    constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;

    // metric quantities
    adm::ADMGeometry<Real, CoordSys> geo;
    metric.fill_geometry(geo, q.x, q.co_u);
    const Vector<Real, 3>& u_particle = geo.u;
    const Real lapse = geo.lapse;
    const Real lfac = sqrt(1 + u_particle(I)*q.co_u(I));

    /*
    ======= Hamiltonian: H_no_EM = lapse*lfac - shift*u =======
    */

    // --------- dx^i/dt = dH/du_i ----------
    Vector<Real, 3> xdot;
    xdot(I) = (lapse/lfac) * u_particle(I) - geo.shift(I);

    // --------- du_i/dt = -dH/dx^i ---------
    CoVector<Real, 3> co_e;
    Vector<Real, 3> b;
    this->em(co_e, b, q.x, geo.sqrt_gdet);

    // geo.ddx_gcov_contracted(i) = u^j u^k d_i g_jk
    CoVector<Real, 3> co_udot;
    co_udot(I) =
        -lfac * geo.ddx_lapse(I) + q.co_u(J)*geo.ddx_shift(I, J) + (lapse/(2*lfac)) * geo.ddx_gcov_contracted(I)
        + q_over_m*lapse*(co_e(I) + (geo.sqrt_gdet/lfac) * epsilon(I, J, K) * u_particle(J) * b(K)); // em term

    // Fill the output rhs-state
    out.xdot = xdot;
    out.co_udot = co_udot;
}


template<typename ADM, typename Callable>
GRLorentz<ADM, Callable> get_lorentz_force_rhs(Callable em_getter, ADM metric, Real q_over_m){
    return {std::move(em_getter), std::move(metric), std::move(q_over_m)};
}

template<typename CoordSys>
using Pusher = ode::BoxedEventSolver<Real, SD<CoordSys>>;
