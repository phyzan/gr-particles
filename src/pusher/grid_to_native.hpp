#pragma once


#include <limits>
#include <type_traits>
#include <utility>

#include "diffeo/coordinates/KerrCoords.hpp"
#include "diffeo/coordinates/coordinates.hpp"
#include "diffeo/coordinates/transformations.hpp"
#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include "interp/em_interp.hpp"
#include "odesys.hpp"

/*
Generic over the metrics and the transformation arguments, so the member functions are defined
at the bottom of this header, and any combination works without explicit instantiations.
*/
template<oct::MHD Physics, typename DerivedEMInterp>
struct EMGetterFromGrid{

    using GridMetric = typename DerivedEMInterp::metric_type;
    using Coords = typename GridMetric::Coords;
    using LeviCivita = typename DerivedEMInterp::LeviCivita;

    static const typename DerivedEMInterp::LeviCivita& epsilon;

    explicit EMGetterFromGrid(DerivedEMInterp interp);

    void get(CoVector<double, 3>& e, Vector<double, 3>& b, const Coords& x, double sqrt_g) const;

    DerivedEMInterp interpolator;

};

template<oct::MHD Physics, typename DerivedEMInterp, typename OutMetric>
struct TransformativeEMGetterFromGrid : EMGetterFromGrid<Physics, DerivedEMInterp>{
    using Base = EMGetterFromGrid<Physics, DerivedEMInterp>;
    static_assert(!std::is_same_v<OutMetric, typename Base::GridMetric>, "Different metric types as required");
    // Not wrong otherwise, but the transformation will be meaningless.
    static_assert(std::is_same_v<typename Base::GridMetric::value_type, typename OutMetric::value_type>, "Metric types must have the same value type");

    using Coords = typename OutMetric::Coords;
    using GridCoords = typename Base::GridMetric::Coords;

    explicit TransformativeEMGetterFromGrid(DerivedEMInterp interp, OutMetric metric);

    // args... : Arguments required for the transformation (x_out -> x_grid)
    // sqrt_g: In the same coord system as `OutMetric`
    template<typename... Args>
    void get(CoVector<double, 3>& e, Vector<double, 3>& b, const Coords& x, double sqrt_g, Args... args) const;

    OutMetric out_metric;
};

/// @brief Everything happens using the grid's own metric, so no coordinate transformation is needed
template<oct::MHD Physics, typename DerivedEMInterp>
inline auto lorentz_force_from_grid(DerivedEMInterp interpolator, double q_over_m){

    using Getter = EMGetterFromGrid<Physics, DerivedEMInterp>;
    Getter em_getter(std::move(interpolator));
    using Coords = typename Getter::Coords;
    return get_lorentz_force_odesys(
        [=](CoVector<double, 3>& e, Vector<double, 3>& b, const Coords& x, const double sqrt_g){
            em_getter.get(e, b, x, sqrt_g);
        },
        em_getter.interpolator.metric(), q_over_m);
}

/// @brief Everything happens using `OutMetric`. The grid's metric is only required so that TransformativeEMGetterFromGrid knows how to interpret the data and transform them into the coordinate system of `OutMetric`
/// args... : Arguments required for the transformation (x_out -> x_grid)
template<oct::MHD Physics, typename DerivedEMInterp, typename OutMetric, typename... Args>
inline auto lorentz_force_from_grid(
    DerivedEMInterp interpolator, OutMetric metric, double q_over_m, Args... args){

    TransformativeEMGetterFromGrid<Physics, DerivedEMInterp, OutMetric> em_getter(std::move(interpolator), std::move(metric));
    using Coords = typename OutMetric::Coords;
    return get_lorentz_force_odesys(
        [=](CoVector<double, 3>& e, Vector<double, 3>& b, const Coords& x, const double sqrt_g){
            em_getter.get(e, b, x, sqrt_g, args...);
        },
        em_getter.out_metric, q_over_m);
}


// ================================ Definitions ================================

// --------------------------- EMGetterFromGrid ---------------------------

template<oct::MHD Physics, typename DerivedEMInterp>
const typename EMGetterFromGrid<Physics, DerivedEMInterp>::LeviCivita& EMGetterFromGrid<Physics, DerivedEMInterp>::epsilon = DerivedEMInterp::epsilon;

template<oct::MHD Physics, typename DerivedEMInterp>
EMGetterFromGrid<Physics, DerivedEMInterp>::EMGetterFromGrid(DerivedEMInterp interp):
    interpolator(std::move(interp)){}

template<oct::MHD Physics, typename DerivedEMInterp>
void EMGetterFromGrid<Physics, DerivedEMInterp>::get(CoVector<double, 3>& e, Vector<double, 3>& b, const Coords& x, const double sqrt_g) const {

    if constexpr (Physics == oct::MHD::Resistive) {
        if(!interpolator.interp_em(b, e, x)){
            b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            return;
        }
    } else {
        // Ideal MHD case.
        constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;
        Vector<double, 3> v;
        if(!interpolator.interp_bv(b, v, x)){
            b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            return;
        }

        e(I) = -sqrt_g * epsilon(I, J, K) * v(J) * b(K);

    }
}

// --------------------- TransformativeEMGetterFromGrid ---------------------

template<oct::MHD Physics, typename DerivedEMInterp, typename OutMetric>
TransformativeEMGetterFromGrid<Physics, DerivedEMInterp, OutMetric>::TransformativeEMGetterFromGrid(DerivedEMInterp interp, OutMetric metric):
    Base(std::move(interp)), out_metric(std::move(metric)){}

template<oct::MHD Physics, typename DerivedEMInterp, typename OutMetric>
template<typename... Args>
void TransformativeEMGetterFromGrid<Physics, DerivedEMInterp, OutMetric>::get(CoVector<double, 3>& e, Vector<double, 3>& b, const Coords& x, const double sqrt_g, Args... args) const {
    constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;
    using GridCoordSys = typename Base::GridMetric::CoordSys;
    using OutCoordSys = typename OutMetric::CoordSys;

    GridCoords x_grid;
    Jacobian<double, OutCoordSys, GridCoordSys> jac;
    get_coords_and_dxdX(x_grid, jac, x, args...);

    if constexpr (Physics == oct::MHD::Resistive) {
        if(!this->interpolator.interp_em(b, e, x_grid)){
            b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            return;
        }

        b(I) = jac(I, J) * b(J);

        Jacobian<double, GridCoordSys, OutCoordSys> jac_inv = jac.inv();
        e(I) = jac_inv(J, I) * e(J);
    } else {
        // Ideal MHD case.
        // Can avoid calling jac.inv(), so optimizing this branch separately
        Vector<double, 3> v;
        if(!this->interpolator.interp_bv(b, v, x_grid)){
            b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
            return;
        }

        b(I) = jac(I, J) * b(J);
        v(I) = jac(I, J) * v(J);

        e(I) = -sqrt_g * Base::epsilon(I, J, K) * v(J) * b(K);
    }
}
