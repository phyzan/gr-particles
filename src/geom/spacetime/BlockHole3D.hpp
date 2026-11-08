#pragma once


/**
 @file Contains implementations for the spatial part of black hole metrics in spherical coordinates.

 The metrics are implemented in 3D and not 4D, even though it would be equivalent, because all operations
 in the library will generally use contractions of spatial-only (tangent to the foliation) vectors,
 and the spatial part of the metric is required for that.

 To convert to the full 4D metric, as well as the full 4-vectors, the lapse function `alpha` and
 the shift `beta^i` are required, which are components of the full 4D metric.
*/


#include <array>

#include "geom/coords/CommonCoords.hpp"
#include "geom/coords/KSCoords.hpp"
#include "geom/metric.hpp"
#include "utils.hpp"


namespace grel{

// ------------- 3D Kerr metric ---------------

template<typename T>
struct KerrBL3D : BaseMetric<KerrBL3D<T>, T, Spherical>{
    /*
    Using units where rg = 1, so that -1 <= a = Jc/(GM^2) <= 1
    */
    T alpha;

    using Base = BaseMetric<KerrBL3D<T>, T, Spherical>;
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

    // ----------------- 3+1 quantities ------------------

    /// @brief The lapse alpha = sqrt(Delta Sigma / A). Only real outside the outer horizon, where Delta > 0:
    /// inside it, the BL slices are no longer spacelike, and this returns NaN
    T lapse(const Coords& x) const {
        const T sin2_th = xdiff::power<2>(sin(x.theta()));
        return sqrt(delta(x.r())*sigma(x.r(), sin2_th)/big_a(x.r(), sin2_th));
    }

    /// @brief The contravariant shift beta^i = (0, 0, -2 a r / A), where -beta^phi is the frame-dragging angular velocity
    std::array<T, 3> shift(const Coords& x) const {
        const T sin2_th = xdiff::power<2>(sin(x.theta()));
        return {T(0), T(0), -2*alpha*x.r()/big_a(x.r(), sin2_th)};
    }

    // ----------- Kerr-related function ------------

    T sigma(cache_t<T> r, cache_t<T> sin2_th) const {
        return xdiff::power<2>(r) + alpha*alpha*(1-sin2_th);
    }

    T delta(cache_t<T> r) const {
        return xdiff::power<2>(r) - 2*r + alpha*alpha;
    }

    /// @brief A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
    T big_a(cache_t<T> r, cache_t<T> sin2_th) const {
        return xdiff::power<2>(xdiff::power<2>(r) + alpha*alpha) - alpha*alpha*delta(r)*sin2_th;
    }

    // ---- Not really used for the 3D metric, but for completeness ----
    T g_tt(cache_t<T> r, cache_t<T> sin2_th) const {
        return 2*r/sigma(r, sin2_th) - 1;
    }

    T g_tphi(cache_t<T> r, cache_t<T> sin2_th) const {
        return -2*alpha*r*sin2_th/sigma(r, sin2_th);
    }
    // -----------------------------------------------------------------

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



// --------- 3D Kerr in Spherical KS ----------

// The 3D Kerr metric in BL (classical spherical) coordinates cannot
// transform to Spherical KS, as the transformation mixes the time
// components too, and the 4D metrics are required.
// Thus, it is simpler to implement the Kerr metric in Spherical KS
// coordinates in 3D, which also directly transforms to MKS coordinates
// with a purely spatial transformation.

/*
On the ingoing Kerr-Schild slices, with M = 1 and z = 2r/Sigma:

    g_rr = 1 + z,   g_rphi = -a (1 + z) sin^2(theta),   g_thth = Sigma,
    g_phph = (r^2 + a^2 + z a^2 sin^2(theta)) sin^2(theta)

This is regular across the horizon, and is the metric BHAC uses for coord=mks, before its relabeling of r and theta.
*/
template<typename T>
struct KerrSphericalKS : BaseMetric<KerrSphericalKS<T>, T, KerrSchildSpherical>{
    T alpha; // spin, with -1 <= alpha <= 1

    using Base = BaseMetric<KerrSphericalKS<T>, T, KerrSchildSpherical>;
    using Coords = Coordinates<KerrSchildSpherical, T>;

    using Base::fill_gcov;

    /// @brief Get g_ij(x)
    void fill_gcov(MetricTensor<T, KerrSchildSpherical>& out, const Coords& x) const {
        const T sin2_th = xdiff::power<2>(sin(x.theta()));
        const T sig = sigma(x.r(), sin2_th);
        const T one_z = 1 + 2*x.r()/sig;

        out.raw_matrix().fill(T(0));
        out(0, 0) = one_z;
        out(2, 0) = -alpha*one_z*sin2_th;
        out(0, 2) = out(2, 0);
        out(1, 1) = sig;
        out(2, 2) = (xdiff::power<2>(x.r()) + alpha*alpha + (one_z - 1)*alpha*alpha*sin2_th)*sin2_th;
    }

    /// @brief det(g_ij) = Sigma^2 sin^2(theta) (1 + z), which is never negative
    T gcov_det(const Coords& x) const {
        const T sin2_th = xdiff::power<2>(sin(x.theta()));
        const T sig = sigma(x.r(), sin2_th);
        return xdiff::power<2>(sig)*sin2_th*(1 + 2*x.r()/sig);
    }

    // ----------------- 3+1 quantities ------------------

    /// @brief The lapse alpha = 1/sqrt(1 + z)
    T lapse(const Coords& x) const {
        const T sin2_th = xdiff::power<2>(sin(x.theta()));
        return 1/sqrt(1 + 2*x.r()/sigma(x.r(), sin2_th));
    }

    /// @brief The contravariant shift beta^i = (z/(1 + z), 0, 0)
    std::array<T, 3> shift(const Coords& x) const {
        const T sin2_th = xdiff::power<2>(sin(x.theta()));
        const T z = 2*x.r()/sigma(x.r(), sin2_th);
        return {z/(1 + z), T(0), T(0)};
    }

    // ----------- Kerr-related functions ------------

    T sigma(cache_t<T> r, cache_t<T> sin2_th) const {
        return xdiff::power<2>(r) + alpha*alpha*(1 - sin2_th);
    }
};

} // namespace grel
