#include <cmath>
#include <cstddef>
#include <numbers>

#include "em_interp.hpp"


template<MHD Physics, typename MetricType>
const typename EMInterpolator<Physics, MetricType>::LeviCivita EMInterpolator<Physics, MetricType>::epsilon = [](){
    LeviCivita out;
    linalg::fill_levi_civita<3, 3>(out);
    return out;
}();


template<MHD Physics, typename MetricType>
const MetricType& EMInterpolator<Physics, MetricType>::metric() const {
    return metric_;
}

template<MHD Physics, typename MetricType>
bool EMInterpolator<Physics, MetricType>::interp_b(Vector<Real, 3>& b_out, const Coordinates<CoordSys, Real>& coords) const {
    constexpr size_t b_off = B_FIELD_IDX();
    std::array<Real, 3> out;
    if (this->interp_requested(out, coords, {b_off, b_off+1, b_off+2})){
        for (size_t d = 0; d < 3; ++d){
            b_out(d) = out[d];
        }
        return true;
    } else {
        return false;
    }
}

template<MHD Physics, typename MetricType>
void EMInterpolator<Physics, MetricType>::get_em(Vector<Real, 3>& b_out, CoVector<Real, 3>& e_out, const std::array<Real, 6> fields, const Real sqrt_gdet) const {
    if constexpr (Physics == MHD::Resistive) {
        for (size_t d = 0; d < 3; ++d){
            b_out(d) = fields[d];
            e_out(d) = fields[d + 3];
        }
    } else {
        constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;
        Vector<Real, 3> b, v;

        for (size_t d = 0; d < 3; ++d){
            b(d) = fields[d];
            v(d) = fields[d + 3];
        }
        CoVector<Real, 3> e; // Temporary for cache efficiency
        e(I) = -sqrt_gdet * epsilon(I, J, K) * v(J) * b(K);

        // Copy back out
        b_out = b;
        e_out = e;
    }
}

template<MHD Physics, typename MetricType>
bool EMInterpolator<Physics, MetricType>::interp_em(Vector<Real, 3>& b_out, CoVector<Real, 3>& e_out, const Coordinates<CoordSys, Real>& coords) const {
    constexpr size_t offset = [](){
        if constexpr (Physics == MHD::Resistive) {
            return E_FIELD_IDX();
        } else {
            return V_FIELD_IDX();
        }
    }();
    constexpr size_t b_off = B_FIELD_IDX();
    std::array<Real, 6> out;
    if (this->interp_requested(out, coords, {b_off, b_off+1, b_off+2, offset, offset+1, offset+2})){
        this->get_em(b_out, e_out, out, metric_.sqrt_gdet(coords));
        return true;
    } else {
        return false;
    }
}

template<MHD Physics, typename MetricType>
bool EMInterpolator<Physics, MetricType>::interp_bv(Vector<Real, 3>& b_out, Vector<Real, 3>& v_out, const Coordinates<CoordSys, Real>& coords) const {
    constexpr size_t b_off = B_FIELD_IDX();
    constexpr size_t v_off = V_FIELD_IDX();
    std::array<Real, 6> out;
    if (this->interp_requested(out, coords, {b_off, b_off+1, b_off+2, v_off, v_off+1, v_off+2})){
        for (size_t d = 0; d < 3; ++d){
            b_out(d) = out[d];
            v_out(d) = out[d + 3];
        }
        return true;
    } else {
        return false;
    }
}

template<MHD Physics, typename MetricType>
template<size_t N>
bool EMInterpolator<Physics, MetricType>::interp_requested(std::array<Real, N>& out, const Coordinates<CoordSys, Real>& x, const std::array<size_t, N> offsets) const {
    /*
    phi_ks has period 2pi, but a state integrated in mks or sks is not wrapped: bring phi_ks into [phi_min, phi_min + 2pi),
    for any number of periods away. The period is 2pi whatever the grid's extent in phi: a grid covering
    less than 2pi (a wedge) is not periodic itself, and find_leaf rejects a wrapped phi_ks outside it
    */
    Coordinates<CoordSys, Real> coords = x;
    {
        constexpr Real two_pi = 2*std::numbers::pi_v<Real>;
        const Real phi_min = tree_->grid()->xmin()[2];
        Real phi = std::fmod(coords[2] - phi_min, two_pi); // in (-2pi, 2pi)
        if (phi < 0){
            phi += two_pi; // in [0, 2pi]
        }
        if (phi >= two_pi){ // a tiny negative phi rounds to 2pi
            phi = 0;
        }
        coords[2] = phi_min + phi;
    }

    const oct::BlockTree<Real, 3>* leaf = tree_->grid()->find_leaf(coords.data);
    if (leaf == nullptr){
        return false;
    } else {
        const auto leaf_idx = static_cast<size_t>(leaf->get_id());
        const std::array<uint32_t, 3> nx = tree_->grid()->meshblock();

        std::array<Real, 8> weight;
        const std::array<std::array<size_t, 2>, 3> cell = OctreeInterp::fill_weight(
            weight, {0, 0, 0},
            coords.data, nx, tree_->grid()->leaf_xmin(leaf->get_id()),
            tree_->grid()->dx(leaf->get_amr_lvl()));

        const TopologicalGroup& group = tree_->data()[0];
        FView5D<const Real> values = group.values();
        FView3D<const Real> view3d(nullptr, values.shape(), 3);
        for (size_t q = 0; q < N; ++q){
            view3d.set_data(values.ptr(0, 0, 0, offsets[q], leaf_idx));
            out[q] = OctreeInterp::interp_single(view3d, weight, cell);
        }

        return true;
    }
}


// ------------------------- Explicit instantiations -------------------------

template class EMInterpolator<MHD::Ideal, adm::KerrMKS3D<Real>>;
template class EMInterpolator<MHD::Resistive, adm::KerrMKS3D<Real>>;

