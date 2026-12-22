#pragma once

#include "Octree.hpp"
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
    using LeviCivita = Tensor<Real, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>>;

    static constexpr MHD physics_mode = Physics;
    static const LeviCivita epsilon;

    EMInterpolator() = delete;

    EMInterpolator(std::shared_ptr<Grid> grid, MetricType metric) : metric_(std::move(metric)) {
        FieldPool pool = this->init_pool();

        // Construct the oct-tree
        this->tree_ = std::make_shared<OctreeInterp>(std::move(grid), std::move(pool));
    }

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

    /// @brief The octree with the fields, read-only: copies of an EMInterpolator share it, and interp_both()
    /// relies on the field indices above. Derived loaders register and fill the fields through `tree_`.
    const OctreeInterp& tree() const{
        return *tree_;
    }

    const MetricType& metric() const;

    bool interp_b(Vector<Real, 3>& b_out, const Coordinates<CoordSys, Real>& coords) const;

    /// @brief fields = [b, v] or [b, e]
    void get_em(Vector<Real, 3>& b_out, CoVector<Real, 3>& e_out, std::array<Real, 6> fields, Real sqrt_gdet) const;

    bool interp_em(Vector<Real, 3>& b_out, CoVector<Real, 3>& e_out, const Coordinates<CoordSys, Real>& coords) const;

    bool interp_bv(Vector<Real, 3>& b_out, Vector<Real, 3>& v_out, const Coordinates<CoordSys, Real>& coords) const;

    template<size_t N>
    bool interp_requested(std::array<Real, N>& out, const Coordinates<CoordSys, Real>& x, std::array<size_t, N> offsets) const;

protected:

    // Initialize the metric only, to customize the tree initialization
    EMInterpolator(MetricType metric) : metric_(std::move(metric)) {}

    FieldPool init_pool() const {
        FieldPool pool;
        // ---------- Load necessary cell-centered fields ----------
        pool.add_field("b^1", {0, 0, 0});
        pool.add_field("b^2", {0, 0, 0});
        pool.add_field("b^3", {0, 0, 0});
        pool.add_field("v^1", {0, 0, 0});
        pool.add_field("v^2", {0, 0, 0});
        pool.add_field("v^3", {0, 0, 0});
        // ----------------------------------------------------------

        if constexpr (Physics == MHD::Resistive) {
            pool.add_field("e_1", {0, 0, 0});
            pool.add_field("e_2", {0, 0, 0});
            pool.add_field("e_3", {0, 0, 0});
        }

        return pool;
    }

    std::shared_ptr<oct::OctreeInterp> tree_;

private:
    MetricType metric_{};
};


extern template class EMInterpolator<MHD::Ideal, adm::KerrMKS3D<Real>>;
extern template class EMInterpolator<MHD::Resistive, adm::KerrMKS3D<Real>>;


} // namespace oct
