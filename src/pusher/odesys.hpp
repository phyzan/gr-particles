#pragma once

#include <diffeo/diffeo.hpp>

template<typename T>
using State = std::array<T, 6>;

using namespace geom;

/*
Generic over the em-field getter and the metric, so it is defined in this header.
Specific instantiations can be compiled once in a .cpp, with extern template declarations here.
*/
template<typename T, typename ADM, typename Callable>
struct GRLorentz{

    inline static const Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> epsilon = [](){
        Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> out;
        linalg::fill_levi_civita<3, 3>(out);
        return out;
    }();

    using CoordSys = typename ADM::CoordSys;
    using Coords = Coordinates<CoordSys, T>;

    Callable em; // em(e_i_out, b^i_out, x^i_in, sqrt(g))
    ADM metric;
    T q_over_m = 0;

    void Rhs(State<T>& out, const T& t, const State<T>& q) const;

};


template<typename T, typename ADM, typename Callable>
GRLorentz<T, ADM, Callable> get_lorentz_force_odesys(Callable em_getter, ADM metric, T q_over_m);

// TODO : Allow for time-dependent em-fields


// ================================ Definitions ================================

template<typename T, typename ADM, typename Callable>
void GRLorentz<T, ADM, Callable>::Rhs(State<T>& out, const T& /*t*/, const State<T>& q) const {

    constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;

    // copy into x^i, u_i
    const Coords x = {q[0], q[1], q[2]};
    const CoVector<T, 3> co_u_particle = {q[3], q[4], q[5]};

    // metric quantities
    adm::ADMGeometry<T, CoordSys> geo;
    metric.fill_geometry(geo, x, co_u_particle);
    const Vector<T, 3>& u_particle = geo.u;
    const T lapse = geo.lapse;
    const T lfac = sqrt(1 + u_particle(I)*co_u_particle(I));

    /*
    ======= Hamiltonian: H_no_EM = lapse*lfac - shift*u =======
    */

    // --------- dx^i/dt = dH/du_i ----------
    Vector<T, 3> xdot;
    xdot(I) = (lapse/lfac) * u_particle(I) - geo.shift(I);

    // --------- du_i/dt = -dH/dx^i ---------
    CoVector<T, 3> co_e;
    Vector<T, 3> b;
    this->em(co_e, b, x, geo.sqrt_gdet);

    // geo.ddx_gcov_contracted(i) = u^j u^k d_i g_jk
    CoVector<T, 3> co_udot;
    co_udot(I) =
        -lfac * geo.ddx_lapse(I) + co_u_particle(J)*geo.ddx_shift(I, J) + (lapse/(2*lfac)) * geo.ddx_gcov_contracted(I)
        + q_over_m*lapse*(co_e(I) + (geo.sqrt_gdet/lfac) * epsilon(I, J, K) * u_particle(J) * b(K)); // em term

    // Fill the output state
    for (size_t d = 0; d < 3; ++d){
        out[d] = xdot(d);
        out[d + 3] = co_udot(d);
    }
}


template<typename T, typename ADM, typename Callable>
GRLorentz<T, ADM, Callable> get_lorentz_force_odesys(Callable em_getter, ADM metric, T q_over_m){
    return {std::move(em_getter), std::move(metric), std::move(q_over_m)};
}
