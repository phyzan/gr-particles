#pragma once


#include <memory>

#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include "interp/em_interp.hpp"
#include "odesys.hpp"

/*
The member functions are defined in mks_odesys.cpp, and explicitly instantiated there for both MHD values.
*/
template<oct::MHD Physics>
struct EMGetterMKSGrid{
    using OctreeType = oct::EMInterpolator<Physics, adm::KerrMKS3D<double>>;
    std::shared_ptr<OctreeType> interpolator;

    double alpha, h, r0;

    static const typename OctreeType::LeviCivita& epsilon;

    explicit EMGetterMKSGrid(std::shared_ptr<OctreeType> interp);

    void operator()(CoVector<double, 3>& e, Vector<double, 3>& b, const Coordinates<CKS3D, double>& x_cks) const;
};

template<oct::MHD Physics>
using MKSGridLorentz = GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid<Physics>>;

template<oct::MHD Physics>
MKSGridLorentz<Physics> lorentz_force_from_mks_grid(
    std::shared_ptr<oct::EMInterpolator<Physics, adm::KerrMKS3D<double>>> interpolator, double q_over_m);


extern template struct EMGetterMKSGrid<oct::MHD::Ideal>;
extern template struct EMGetterMKSGrid<oct::MHD::Resistive>;

extern template struct GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid<oct::MHD::Ideal>>;
extern template struct GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid<oct::MHD::Resistive>>;

extern template MKSGridLorentz<oct::MHD::Ideal> lorentz_force_from_mks_grid<oct::MHD::Ideal>(
    std::shared_ptr<oct::EMInterpolator<oct::MHD::Ideal, adm::KerrMKS3D<double>>>, double);
extern template MKSGridLorentz<oct::MHD::Resistive> lorentz_force_from_mks_grid<oct::MHD::Resistive>(
    std::shared_ptr<oct::EMInterpolator<oct::MHD::Resistive, adm::KerrMKS3D<double>>>, double);
