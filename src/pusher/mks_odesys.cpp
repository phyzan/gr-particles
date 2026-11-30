#include "pusher/mks_odesys.hpp"

#include <limits>
#include <utility>

template<oct::MHD Physics>
const typename EMGetterMKSGrid<Physics>::OctreeType::LeviCivita& EMGetterMKSGrid<Physics>::epsilon = OctreeType::epsilon;

template<oct::MHD Physics>
EMGetterMKSGrid<Physics>::EMGetterMKSGrid(std::shared_ptr<OctreeType> interp) :
    interpolator(std::move(interp)){
        alpha = interpolator->metric().alpha;
        h = interpolator->metric().h;
        r0 = interpolator->metric().r0;
    }

template<oct::MHD Physics>
void EMGetterMKSGrid<Physics>::operator()(CoVector<double, 3>& e, Vector<double, 3>& b, const Coordinates<CKS3D, double>& x_cks) const {
        constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;

        Coordinates<MKS3D, double> x_mks;
        Jacobian<double, CKS3D, MKS3D> jac;
        get_coords_and_dxdX(x_mks, jac, x_cks, alpha, h, r0);

        if constexpr (Physics == oct::MHD::Resistive) {
            if(!interpolator->interp_em(b, e, x_mks)){
                b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                return;
            }

            b(I) = jac(I, J) * b(J);

            Jacobian<double, MKS3D, CKS3D> jac_inv = jac.inv();
            e(I) = jac_inv(J, I) * e(J);
        } else {
            // Ideal MHD case.
            // Can avoid calling jac.inv(), so optimizing this branch separately
            Vector<double, 3> v;
            if(!interpolator->interp_bv(b, v, x_mks)){
                b.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                e.fastor().fill(std::numeric_limits<double>::quiet_NaN());
                return;
            }

            b(I) = jac(I, J) * b(J);
            v(I) = jac(I, J) * v(J);
            const double sqrt_g = adm::KerrCKS3D<double>{{}, alpha}.sqrt_gdet(x_cks); //NOLINT

            e(I) = -sqrt_g * epsilon(I, J, K) * v(J) * b(K);

        }


}

template<oct::MHD Physics>
MKSGridLorentz<Physics> lorentz_force_from_mks_grid(
    std::shared_ptr<oct::EMInterpolator<Physics, adm::KerrMKS3D<double>>> interpolator, double q_over_m){
    const double alpha = interpolator->metric().alpha; // before the move
    return get_lorentz_force_odesys(
        EMGetterMKSGrid<Physics>(std::move(interpolator)),
        adm::KerrCKS3D<double>{{}, alpha}, q_over_m); //NOLINT
}


// ------------------------- Explicit instantiations -------------------------

template struct EMGetterMKSGrid<oct::MHD::Ideal>;
template struct EMGetterMKSGrid<oct::MHD::Resistive>;

template struct GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid<oct::MHD::Ideal>>;
template struct GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid<oct::MHD::Resistive>>;

template MKSGridLorentz<oct::MHD::Ideal> lorentz_force_from_mks_grid<oct::MHD::Ideal>(
    std::shared_ptr<oct::EMInterpolator<oct::MHD::Ideal, adm::KerrMKS3D<double>>>, double);
template MKSGridLorentz<oct::MHD::Resistive> lorentz_force_from_mks_grid<oct::MHD::Resistive>(
    std::shared_ptr<oct::EMInterpolator<oct::MHD::Resistive, adm::KerrMKS3D<double>>>, double);
