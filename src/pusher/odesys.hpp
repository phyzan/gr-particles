#pragma once

#include "diffeo/coordinates/coordinates.hpp"
#include "diffeo/einsum/tensors.hpp"
#include "diffeo/metric/metric_tensor.hpp"
#include <diffeo/diffeo.hpp>

template<typename T>
using State = std::array<T, 6>;

using namespace geom;

template<typename T, typename ADM, typename Callable>
struct GRLorentz{

    inline static const Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> epsilon = [](){
        Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> out;
        linalg::fill_levi_civita<3, 3>(out);
        return out;
    }();

    using CoordSys = typename ADM::CoordSys;
    using Coords = Coordinates<CoordSys, T>;
    
    Callable em; // em(e_i_out, b^i_out, x^i_in)
    ADM metric;
    T q_over_m = 0;

    void Rhs(State<T>& out, const T& /*t*/, const State<T>& q) const {

        constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;

        // copy into x^i, u_i
        const Coords x = {q[0], q[1], q[2]};
        const CoVector<T, 3> co_u_particle = {q[3], q[4], q[5]};
    
        // metric quantities
        const InverseMetricTensor<T, CoordSys> gcont = [&](){
            InverseMetricTensor<T, CoordSys> out;
            metric.fill_gcont(out, x);
            return out;
        }();

        const Vector<T, 3> u_particle = [&](){
            Vector<T, 3> out;
            out(I) = gcont(I, J) * co_u_particle(J);
            return out;
        }();

        const Vector<T, 3> shift = [&](){
            Vector<T, 3> out;
            metric.shift(out, x);
            return out;
        }();

        const T lapse = metric.lapse(x);
        const T lfac = sqrt(1 + gcont(I, J)*co_u_particle(I)*co_u_particle(J));

        /*
        ======= Hamiltonian: H_no_EM = lapse*lfac - shift*u =======
        */

        // --------- dx^i/dt = dH/du_i ----------
        Vector<T, 3> xdot;
        xdot(I) = (lapse/lfac) * gcont(I, J) * co_u_particle(J) - shift(I);

        // --------- du_i/dt = -dH/dx^i ---------

        // (...)_i = u^j u^k d_i g_jk
        CoVector<T, 3> uu_diff_gcov;
        metric.ddx_gcov_contracted(uu_diff_gcov, x, u_particle);

        // d_i b^j
        Tensor<T, Ax<Loc::Dn, 3>, Ax<Loc::Up, 3>> ddx_shift;
        metric.ddx_shift(ddx_shift, x);

        CoVector<T, 3> ddx_lapse;
        metric.ddx_lapse(ddx_lapse, x);

        CoVector<T, 3> co_udot;

        CoVector<T, 3> co_e;
        Vector<T, 3> b;
        this->em(co_e, b, x);

        const T sqrt_gdet = metric.sqrt_gdet(x);
        co_udot(I) =
            -lfac * ddx_lapse(I) + co_u_particle(J)*ddx_shift(I, J) + (lapse/(2*lfac)) * uu_diff_gcov(I)
            + q_over_m*lapse*(co_e(I) + (sqrt_gdet/lfac) * epsilon(I, J, K) * u_particle(J) * b(K)); // em term

        // Fill the output state
        for (size_t d = 0; d < 3; ++d){
            out[d] = xdot(d);
            out[d + 3] = co_udot(d);
        }
    }

};


template<typename T, typename ADM, typename Callable>
GRLorentz<T, ADM, Callable> get_lorentz_force_odesys(Callable em_getter, ADM metric, T q_over_m){
    return {std::move(em_getter), std::move(metric), std::move(q_over_m)};
}

// TODO : Allow for time-dependent em-fields