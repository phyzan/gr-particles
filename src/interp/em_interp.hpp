#pragma once

#include "Octree.hpp"
#include "diffeo/coordinates/coordinates.hpp"
#include "diffeo/einsum/tensors.hpp"
#include <diffeo/diffeo.hpp>


namespace oct{

using namespace geom;

enum class MHD : uint8_t {
    Ideal,
    Resistive,
};


template<MHD Physics, typename MetricType>
class EMInterpolator : public oct::OctreeInterp{
public:
    using Base = oct::OctreeInterp;
    using CoordSys = typename MetricType::CoordSys;

    inline static const Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> epsilon = [](){
        Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> out;
        linalg::fill_levi_civita<3, 3>(out);
        return out;
    }();

    using Base::Base;

    EMInterpolator() {
        // ---------- Load necessary cell-centered fields ----------
        this->add_field("b^1", {0, 0, 0});
        this->add_field("b^2", {0, 0, 0});
        this->add_field("b^3", {0, 0, 0});
        this->add_field("v^1", {0, 0, 0});
        this->add_field("v^2", {0, 0, 0});
        this->add_field("v^3", {0, 0, 0});
        // ----------------------------------------------------------

        if constexpr (Physics == MHD::Resistive) {
            this->add_field("e_1", {0, 0, 0});
            this->add_field("e_2", {0, 0, 0});
            this->add_field("e_3", {0, 0, 0});
        }
    }

    static constexpr size_t B_FIELD_IDX() {
        return 0;
    }

    static constexpr size_t V_FIELD_IDX() {
        return 3;
    }

    static constexpr size_t E_FIELD_IDX() {
        static_assert(Physics == MHD::Resistive, "The electric field is not stored in ideal MHD");
        return 6;
    }

    const MetricType& metric() const {
        return metric_;
    }

    /// @brief fields = [b, v] or [b, e]
    void get_em(Vector<double, 3>& b_out, CoVector<double, 3>& e_out, const std::array<double, 6> fields, const double sqrt_gdet) const {
        if constexpr (Physics == MHD::Resistive) {
            for (size_t d = 0; d < 3; ++d){
                b_out(d) = fields[d];
                e_out(d) = fields[d + 3];
            }
        } else {
            constexpr Idx<0> I; constexpr Idx<1> J; constexpr Idx<2> K;
            Vector<double, 3> b, v;

            for (size_t d = 0; d < 3; ++d){
                b(d) = fields[d];
                v(d) = fields[d + 3];
            }
            CoVector<double, 3> e; // Temporary for cache efficiency
            e(I) = -sqrt_gdet * epsilon(I, J, K) * v(J) * b(K);

            // Copy back out
            b_out = b;
            e_out = e;
        }
    }

    bool interp_em(Vector<double, 3>& b_out, CoVector<double, 3>& e_out, const Coordinates<CoordSys, double>& coords) const {
        constexpr size_t offset = (Physics == MHD::Resistive ? E_FIELD_IDX(): V_FIELD_IDX());
        std::array<double, 6> out;
        if (this->interp_both<offset>(out, coords)){
            this->get_em(b_out, e_out, out, metric_.sqrt_gdet(coords));
            return true;
        } else {
            return false;
        }
    }

    bool interp_bv(Vector<double, 3>& b_out, Vector<double, 3>& v_out, const Coordinates<CoordSys, double>& coords) const {
        constexpr size_t offset = V_FIELD_IDX();
        std::array<double, 6> out;
        if (this->interp_both<offset>(out, coords)){
            for (size_t d = 0; d < 3; ++d){
                b_out(d) = out[d];
                v_out(d) = out[d + 3];
            }
            return true;
        } else {
            return false;
        }
    }

protected:

    MetricType metric_{};

private:

    template<size_t SECOND_FIELD_OFFSET>
    bool interp_both(std::array<double, 6>& out, const Coordinates<CoordSys, double>& coords) const {
        const int leaf_idx = grid_->find_leaf(coords.data);
        if (leaf_idx == -1){
            return false;
        } else {
            const Leaf leaf = grid_->leaves()[leaf_idx]; // Cheap to copy
            const std::array<int, 3> nx = grid_->meshblock();

            std::array<double, 8> weight;
            std::array<std::array<int, 2>, 3> cell = fill_weight(
                weight, {0, 0, 0},
                coords.data, nx, leaf.xmin,
                grid_->dx(leaf.amr_lvl));
                
            const TopologicalGroup& group = this->data()[0];
            FView5D<const double> values = group.values();
            FView3D<const double> view3d(nullptr, values.shape(), 3);
            for (size_t q = 0; q < 3; ++q){
                view3d.set_data(values.ptr(0, 0, 0, B_FIELD_IDX() + q, leaf_idx));
                out[q] = Base::interp_single(view3d, weight, cell);
                view3d.set_data(values.ptr(0, 0, 0, SECOND_FIELD_OFFSET + q, leaf_idx));
                out[q+3] = Base::interp_single(view3d, weight, cell);
            }

            return true;
        }
    }
};

    
} // namespace oct