#pragma once

#include "Octree.hpp"
#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include <diffeo/diffeo.hpp>


namespace oct{

using namespace geom;

enum class MHD : uint8_t {
    Ideal,
    Resistive,
};


/*
The member functions are defined in em_interp.cpp, and explicitly instantiated there for
MetricType = adm::KerrMKS3D<double> (see the extern templates at the bottom).
Another metric needs its own explicit instantiation in em_interp.cpp.
*/
template<MHD Physics, typename MetricType>
class EMInterpolator : public oct::OctreeInterp{
public:
    using Base = oct::OctreeInterp;
    using CoordSys = typename MetricType::CoordSys;
    using LeviCivita = Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>>;

    static const LeviCivita epsilon;

    using Base::Base;

    EMInterpolator();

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

    const MetricType& metric() const;

    /// @brief fields = [b, v] or [b, e]
    void get_em(Vector<double, 3>& b_out, CoVector<double, 3>& e_out, std::array<double, 6> fields, double sqrt_gdet) const;

    bool interp_em(Vector<double, 3>& b_out, CoVector<double, 3>& e_out, const Coordinates<CoordSys, double>& coords) const;

    bool interp_bv(Vector<double, 3>& b_out, Vector<double, 3>& v_out, const Coordinates<CoordSys, double>& coords) const;

protected:

    MetricType metric_{};

private:

    template<size_t SECOND_FIELD_OFFSET>
    bool interp_both(std::array<double, 6>& out, const Coordinates<CoordSys, double>& coords) const;
};


extern template class EMInterpolator<MHD::Ideal, adm::KerrMKS3D<double>>;
extern template class EMInterpolator<MHD::Resistive, adm::KerrMKS3D<double>>;


} // namespace oct
