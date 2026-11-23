#pragma once


#include "interp/Octree.hpp"
#include "odesys.hpp"


struct EMGetterMKSGrid{
    std::shared_ptr<oct::OctreeInterp> interpolator;
#ifdef LOAD_ALL_DATA
    mutable std::vector<double> worker;
    const size_t e_idx;
    const size_t b_idx;
#endif
    double alpha, h, r0;

    EMGetterMKSGrid(std::shared_ptr<oct::OctreeInterp> interp, double alpha, double h, double r0) :
        interpolator(std::move(interp)),
#ifdef LOAD_ALL_DATA
        worker(interpolator->fields().size()),
        e_idx(interpolator->field_idx("e_1")),
        b_idx(interpolator->field_idx("b^1")),
#endif
        alpha(alpha), h(h), r0(r0) {}

    void operator()(CoVector<double, 3>& e, Vector<double, 3>& b, const Coordinates<CKS3D, double>& x_cks) const {
            constexpr Idx<0> I; constexpr Idx<1> J;

            Coordinates<MKS3D, double> x_mks;
            get_coords(x_mks, x_cks, alpha, h, r0);
            
            // TODO It should be a guarantee that the loaded data are (b1, b2, b3, e1, e2, e3), in this order.
#ifndef LOAD_ALL_DATA
            std::array<double, 6> raw_data;
            if(!interpolator->interp(raw_data.data(), x_mks.data)){
                b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                return;
            }
            for (size_t d = 0; d < 3; ++d){
                b(d) = raw_data[d];
                e(d) = raw_data[d + 3];
            }
#else
            if(!interpolator->interp(worker.data(), x_mks.data)){
                b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                return;
            }
            for (size_t d = 0; d < 3; ++d){
                b(d) = worker[b_idx + d];
                e(d) = worker[e_idx + d];
            }
#endif

            Jacobian<double, CKS3D, MKS3D> jac;
            get_dxdX(jac, x_mks, alpha, h, r0);
            b(I) = jac(I, J) * b(J);

            Jacobian<double, MKS3D, CKS3D> jac_inv = jac.inv();
            e(I) = jac_inv(J, I) * e(J);
            
    }
};

inline GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid> lorentz_force_from_mks_grid(std::shared_ptr<oct::OctreeInterp> interpolator, double alpha, double h, double r0, double q_over_m){
    return get_lorentz_force_odesys(
        EMGetterMKSGrid(std::move(interpolator), alpha, h, r0),
        adm::KerrCKS3D<double>{.alpha = alpha}, // NOLINT
        q_over_m);
}
