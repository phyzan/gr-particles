#pragma once


/**
 @file Contains implementations for the spatial part of black hole metrics in spherical coordinates.

 The metrics are implemented in 3D and not 4D, even though it would be equivalent, because all operations
 in the library will generally use contractions of spatial-only (tangent to the foliation) vectors,
 and the spatial part of the metric is required for that.

 To convert to the full 4D metric, as well as the full 4-vectors, the lapse function `alpha` and
 the shift `beta^i` are required, which are components of the full 4D metric.
*/


#include "geom/coords/transformations.hpp"
#include "geom/metric.hpp"
#include "utils.hpp"


namespace grel{

// ------------- Kerr metric ---------------


template<typename T>
struct KerrBL : BaseMetric<KerrBL<T>, T, Spherical>{
    /*
    Using units where rg = 1, so that -1 <= a = Jc/(GM^2) <= 1
    */
    T alpha;

    using Base = BaseMetric<KerrBL<T>, T, Spherical>;
    using Coords = Coordinates<Spherical, T>;

    /// @brief Get g_ij(x)
    void fill_gcov(MetricTensor<T, Spherical>& out, const Coords& x) const {
        out.raw_matrix().fill(T(0));
        T sin2_th = xdiff::power<2>(sin(x.theta()));
        out(0, 0) = g_rr(x.r(), sin2_th);
        out(1, 1) = g_thth(x.r(), sin2_th);
        out(2, 2) = g_phph(x.r(), sin2_th);
    }

    template<typename NewCoordSys>
    void fill_gcov(
        MetricTensor<T, NewCoordSys>& out,
        const Jacobian<T, Spherical, NewCoordSys>& dxdX,
        const Coordinates<Spherical, T>& x) const {

        Base::fill_gcov(out, dxdX, x);
    }

    void fill_gcont(MetricTensor<T, Spherical>& out, const Coords& x) const {
        this->fill_gcov(out, x);
        out(0, 0) = 1 / out(0, 0);
        out(1, 1) = 1 / out(1, 1);
        out(2, 2) = 1 / out(2, 2);
    }

    T gcov_det(const Coords& x) const {
        T sin2_th = xdiff::power<2>(sin(x.theta()));
        /*
        For the full 4D metric, this would be
        xdiff::power<2>(sigma(x.r(), sin2_th))*sin2_th;
        */
        return g_rr(x.r(), sin2_th) * g_thth(x.r(), sin2_th) * g_phph(x.r(), sin2_th);
    }

    // ----------- Kerr-related function ------------

    T sigma(cache_t<T> r, cache_t<T> sin2_th) const {
        return xdiff::power<2>(r) + alpha*alpha*(1-sin2_th);
    }

    T delta(cache_t<T> r) const {
        return xdiff::power<2>(r) - 2*r + alpha*alpha;
    }

    T g_tt(cache_t<T> r, cache_t<T> sin2_th) const {
        return 2*r/sigma(r, sin2_th) - 1;
    }

    T g_tphi(cache_t<T> r, cache_t<T> sin2_th) const {
        return -2*alpha*r*sin2_th/sigma(r, sin2_th);
    }

    T g_rr(cache_t<T> r, cache_t<T> sin2_th) const {
        return sigma(r, sin2_th)/delta(r);
    }

    T g_thth(cache_t<T> r, cache_t<T> sin2_th) const {
        return sigma(r, sin2_th);
    }

    T g_phph(cache_t<T> r, cache_t<T> sin2_th) const {
        auto a_sq = xdiff::power<2>(alpha);
        return (xdiff::power<2>(r) + a_sq + 2*r*a_sq*sin2_th/sigma(r, sin2_th))*sin2_th;
    }


};

} // namespace grel
