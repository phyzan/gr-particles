#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "interpolator.hpp"


// ========================== TopologicalGroup ==========================

TopologicalGroup::TopologicalGroup(NameList fields, IndexType topology, std::array<uint32_t, 3> meshblock, size_t leaf_count) : field_map_(std::move(fields)), topology_(topology) {
    const auto& mb = meshblock;
    const auto& tp = topology_;
    values_.resize(mb[0] + tp[0], mb[1] + tp[1], mb[2] + tp[2], this->nvars(), leaf_count);
}

FView5D<const Real> TopologicalGroup::values() const {
    return values_.view();
}

FView4D<const Real> TopologicalGroup::values(const size_t leaf) const {
    return const_cast<TopologicalGroup*>(this)->values(leaf);
}

const std::vector<std::string>& TopologicalGroup::names() const {
    return field_map_.names();
}

IndexType TopologicalGroup::topology() const {
    return topology_;
}

size_t TopologicalGroup::field_idx(std::string_view name) const {
    return field_map_.get_idx(name);
}

size_t TopologicalGroup::nvars() const {
    return field_map_.size();
}

FView5D<Real> TopologicalGroup::values() {
    return values_.view();
}

FView4D<Real> TopologicalGroup::values(const size_t leaf) {
    assert((leaf < this->values_.shape(4)) && "Leaf index out of bounds");
    return FView4D<Real>{values_.ptr(0, 0, 0, 0, leaf), values_.shape(0), values_.shape(1), values_.shape(2), values_.shape(3)};
}


// ============================ OctreeInterp ============================

bool OctreeInterp::interp_all(Real* out, const std::array<Real, 3> coords) const {
    const oct::BlockTree<Real, 3>* leaf = grid_->find_leaf(coords);
    if (leaf == nullptr){
        return false;
    }
    const int32_t leaf_idx = leaf->get_id();
    const std::array<Real, 3> dxl = grid_->dx(leaf->get_amr_lvl());
    const std::array<Real, 3>& xmin = grid_->leaf_xmin(leaf_idx);
    const std::array<uint32_t, 3> nx = grid_->meshblock();

    field_pool_.per_topology([&](
        IndexType topology,
        const NameList& /*fields*/,
        const std::vector<size_t>& glob_idx,
        const TopologicalGroup& group){
            // The stencil and the weights depend only on the topology, so the whole group shares them
            std::array<Real, 8> weight;
            const std::array<std::array<size_t, 2>, 3> cell = fill_weight(weight, topology, coords, nx, xmin, dxl);
            FView5D<const Real> values = group.values();
            FView3D<const Real> view3d(nullptr, values.shape(0), values.shape(1), values.shape(2));
            for (size_t q = 0; q < group.nvars(); ++q){
                // TODO This might not be very cache-friendly.
                // Maybe the group.values should be arranged differently
                view3d.set_data(values.ptr(0, 0, 0, q, leaf_idx));
                out[glob_idx[q]] = interp_single(view3d, weight, cell);
            }
    }, data_);
    return true;
}

std::array<std::array<size_t, 2>, 3> OctreeInterp::fill_weight(std::array<Real, 8>& out, const IndexType index_type, const std::array<Real, 3> coords, const std::array<uint32_t, 3> nx, const std::array<Real, 3> xmin, const std::array<Real, 3> dx) {
    std::array<std::array<size_t, 2>, 3> cell; // cell[d] = {lower, upper} index along d
    std::array<Real, 3> w; // weight of the upper index along d
    for (size_t d = 0; d < 3; ++d){
        const auto n = static_cast<int64_t>(nx[d]) + index_type[d]; // stored points along d
        const Real u = (coords[d] - xmin[d]) / dx[d]; // in cells from the leaf's lower face
        // The clamping below would hide coordinates of another leaf. The tolerance is for roundoff, as xmin is computed.
        // It is not a hard constraint: find_leaf is the one that checks the domain bounds, exactly.
        assert(u >= -1e-6 && u <= nx[d] + 1e-6 && "coords are not in this leaf");
        const Real t = u - 0.5 * (1 - index_type[d]); // in storage indices
        const auto lower = static_cast<int64_t>(std::floor(t)); // may be -1 near the lower block border
        w[d] = t - static_cast<Real>(lower);
        // Clamped into the block: exact along face-centred directions, where both block faces are stored.
        // Along cell-centred ones it holds the border value within half a cell of the block border,
        // until there are ghost cells.
        cell[d] = {
            static_cast<size_t>(std::clamp<int64_t>(lower, 0, n - 1)),
            static_cast<size_t>(std::clamp<int64_t>(lower + 1, 0, n - 1)),
        };
    }
    for (size_t c = 0; c < 8; ++c){
        // corner c = (c & 1, (c >> 1) & 1, c >> 2)
        out[c] = ((c & 1) ? w[0] : 1 - w[0]) * ((c & 2) ? w[1] : 1 - w[1]) * ((c & 4) ? w[2] : 1 - w[2]);
    }
    return cell;
}

Real OctreeInterp::interp_single(FView3D<const Real> values, const std::array<Real, 8>& weight, const std::array<std::array<size_t, 2>, 3>& cell) {
    Real res = 0.0;
    for (size_t c = 0; c < 8; ++c){
        res += weight[c] * values(cell[0][c & 1], cell[1][(c >> 1) & 1], cell[2][c >> 2]);
    }
    return res;
}

size_t OctreeInterp::nvars() const {
    return field_pool_.size();
}

const StringList& OctreeInterp::fields() const {
    return field_pool_.names();
}

size_t OctreeInterp::field_idx(std::string_view name) const {
    const auto iter = std::ranges::find(this->fields(), name);
    if (iter == this->fields().end()){
        throw std::runtime_error("Field with '" + std::string(name) + "'");
    }
    return static_cast<size_t>(iter - this->fields().begin());
}

const TopologicalGroup* OctreeInterp::find_group(IndexType topology) const {
    auto group = std::ranges::find(data_, topology, &TopologicalGroup::topology);
    if (group == data_.end()){
        return nullptr;
    } else {
        return std::to_address(group);
    }
}

const std::vector<TopologicalGroup>& OctreeInterp::data() const {
    return data_;
}

FView5D<Real> OctreeInterp::values(IndexType topology) & {
    TopologicalGroup* group = this->try_find_group(topology);
    return group->values();
}

FView4D<Real> OctreeInterp::values(IndexType topology, size_t leaf) & {
    TopologicalGroup* group = this->try_find_group(topology);
    return group->values(leaf);
}

const TopologicalGroup* OctreeInterp::try_find_group(IndexType topology) const {
    if (const auto* group = this->find_group(topology)){
        return group;
    } else {
        std::ostringstream message;
        message << "Group with index type {" << +topology[0] << " " << +topology[1] << " " << +topology[2] << "} not registered";
        throw std::runtime_error(message.str());
    }
}

TopologicalGroup* OctreeInterp::try_find_group(IndexType topology) {
    return const_cast<TopologicalGroup*>(std::as_const(*this).try_find_group(topology));
}

TopologicalGroup* OctreeInterp::find_mut_group(IndexType topology) {
    return const_cast<TopologicalGroup*>(this->find_group(topology));
}
