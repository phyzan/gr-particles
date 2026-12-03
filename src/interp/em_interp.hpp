#pragma once

#include "Octree.hpp"
#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include <diffeo/diffeo.hpp>
#include <memory>


namespace oct{

using namespace geom;

enum class MHD : uint8_t {
    Ideal,
    Resistive,
};



template<MHD Physics, typename MetricType>
class EMInterpolator {
public:
    using metric_type = MetricType;
    using CoordSys = typename MetricType::CoordSys;
    using LeviCivita = Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>>;

    static const LeviCivita epsilon;

    EMInterpolator() = delete;

    static constexpr size_t B_FIELD_IDX() {
        return 0;
    }

    static constexpr size_t V_FIELD_IDX() {
        return 3;
    }

    // The electric field is not stored in ideal MHD
    static constexpr size_t E_FIELD_IDX() requires (Physics == MHD::Resistive) {
        return 6;
    }

    EMInterpolator(std::shared_ptr<Grid> grid, MetricType metric) : tree_(std::make_shared<OctreeInterp>(std::move(grid))), metric_(std::move(metric)) {
        // ---------- Load necessary cell-centered fields ----------
        this->tree_->add_field("b^1", {0, 0, 0});
        this->tree_->add_field("b^2", {0, 0, 0});
        this->tree_->add_field("b^3", {0, 0, 0});
        this->tree_->add_field("v^1", {0, 0, 0});
        this->tree_->add_field("v^2", {0, 0, 0});
        this->tree_->add_field("v^3", {0, 0, 0});
        // ----------------------------------------------------------

        if constexpr (Physics == MHD::Resistive) {
            this->tree_->add_field("e_1", {0, 0, 0});
            this->tree_->add_field("e_2", {0, 0, 0});
            this->tree_->add_field("e_3", {0, 0, 0});
        }
    }

    /// @brief The octree with the fields, read-only: copies of an EMInterpolator share it, and interp_both()
    /// relies on the field indices above. Derived loaders register and fill the fields through `tree_`.
    const OctreeInterp& tree() const{
        return *tree_;
    }

    const MetricType& metric() const;

    /// @brief fields = [b, v] or [b, e]
    void get_em(Vector<double, 3>& b_out, CoVector<double, 3>& e_out, std::array<double, 6> fields, double sqrt_gdet) const;

    bool interp_em(Vector<double, 3>& b_out, CoVector<double, 3>& e_out, const Coordinates<CoordSys, double>& coords) const;

    bool interp_bv(Vector<double, 3>& b_out, Vector<double, 3>& v_out, const Coordinates<CoordSys, double>& coords) const;

protected:

    std::shared_ptr<oct::OctreeInterp> tree_;
    MetricType metric_{};

private:

    template<size_t SECOND_FIELD_OFFSET>
    bool interp_both(std::array<double, 6>& out, const Coordinates<CoordSys, double>& coords) const;
};


extern template class EMInterpolator<MHD::Ideal, adm::KerrMKS3D<double>>;
extern template class EMInterpolator<MHD::Resistive, adm::KerrMKS3D<double>>;


} // namespace oct
