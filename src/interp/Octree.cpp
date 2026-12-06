#include "interp/Octree.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <sstream>
#include <utility>

namespace oct{

// ================================ Node ================================

bool Node::is_leaf() const {
    return leaf >= 0;
}

// ============================= StringHash =============================

size_t detail::StringHash::operator()(std::string_view sv) const noexcept {
    return std::hash<std::string_view>{}(sv);
}

// ========================== TopologicalGroup ==========================

TopologicalGroup::TopologicalGroup(IndexType topology) : topology_(topology) {
    for (int i = 0; i < 3; ++i){
        if (topology[i] != 0 && topology[i] != 1){
            throw std::domain_error("The elements in an IndexType must be 0 or 1");
        }
    }
}

FView5D<const double> TopologicalGroup::values() const {
    return values_.view();
}

FView4D<const double> TopologicalGroup::values(const int leaf) const {
    return const_cast<TopologicalGroup*>(this)->values(leaf);
}

const std::vector<std::string>& TopologicalGroup::names() const {
    return names_;
}

const IndexType& TopologicalGroup::topology() const {
    return topology_;
}

int TopologicalGroup::var_idx(std::string_view name) const {
    auto it = var_map_.find(name);
    if (it == var_map_.end()){
        throw std::out_of_range("Unknown variable: " + std::string(name));
    }
    return static_cast<int>(it->second);
}

size_t TopologicalGroup::nvars() const {
    return names_.size();
}

FView5D<double> TopologicalGroup::values() {
    return values_.view();
}

FView4D<double> TopologicalGroup::values(const int leaf) {
    assert((leaf >= 0 && leaf < this->values_.shape(4)) && "Leaf index out of bounds");
    return FView4D<double>{values_.ptr(0, 0, 0, 0, leaf), values_.shape(0), values_.shape(1), values_.shape(2), values_.shape(3)};
}

void TopologicalGroup::add_name(std::string name){
    if (var_map_.contains(name)){
        throw DublicateFieldError("Duplicate field name '" + name + "'");
    }

    var_map_.emplace(name, nvars());
    names_.push_back(std::move(name));
}

void TopologicalGroup::allocate(const std::array<int, 3> meshblock, size_t leaf_count){
    const auto& mb = meshblock;
    const auto& tp = topology_;
    values_.resize(mb[0] + tp[0], mb[1] + tp[1], mb[2] + tp[2], this->nvars(), leaf_count);
}

// ================================ Grid ================================

Grid::Grid(
    std::array<int, 3> mesh,
    std::array<int, 3> meshblock,
    std::array<double, 3> x_low,
    std::array<double, 3> x_high,
    const std::vector<int>& is_leaf,
    size_t node_count,
    size_t leaf_count,
    int max_nest
){

    this->mesh_ = mesh;
    this->meshblock_ = meshblock;
    this->x_low_ = x_low;
    this->x_high_ = x_high;

    for (int d = 0; d < 3; ++d){
        this->dx_root_[d] = (x_high[d] - x_low[d]) / mesh[d];
        int num = mesh[d] / meshblock[d];
        if (mesh[d] % meshblock[d] != 0){
            throw std::logic_error("The block size does not divide the mesh evenly");
        } else {
            this->nb_[d] = num;
        }
    }

    root_block_idx_.resize(nb_.data(), 3);

    nodes_.resize(node_count); // nodes[n] <-> is_leaf[n]
    leaves_.reserve(leaf_count);

    this->mx_nest_ = max_nest;
    size_t nodes = this->build_forest(is_leaf);

    if (nodes != node_count || leaves_.size() != leaf_count){
        throw std::runtime_error("Forest does not match the given leaf/node count");
    }
}

int Grid::find_leaf(const std::array<double, 3> coords) const {
    const std::array<int, 3> nblk = nb();
    std::array<double, 3> q; // position in units of the root block width
    for (int d = 0; d < 3; ++d){
        q[d] = nblk[d] * (coords[d] - x_low_[d]) / (x_high_[d] - x_low_[d]);
        const bool inside = q[d] >= 0.0 && q[d] < nblk[d]; // half-open; false for NaN
        if (!inside){
            return -1;
        }
    }
    int node_idx = root_block_idx_(static_cast<int>(q[0]), static_cast<int>(q[1]), static_cast<int>(q[2]));

    // descend...
    Node node = nodes_[node_idx];
    while (!node.is_leaf()){
        int c = 0;
        for (int d = 0; d < 3; ++d){
            q[d] *= 2.0; // one level down: block width halves, q doubles (exact)
            c |= (static_cast<int>(q[d]) & 1) << d; // lowest bit of the block index = ic_d
        }
        node = nodes_[node.child[c]];
    }
    return node.leaf;
}

std::array<double, 3> Grid::coords(const std::array<int, 3>& idx, const Leaf& meshblock, const IndexType& topology) const {
    const std::array<double, 3> dx = this->dx(meshblock.amr_lvl);
    return this->impl_coords(topology, meshblock.xmin, dx, idx);
}

IndexType Grid::npoints(const IndexType& topology) const {
    return {meshblock_[0] + topology[0], meshblock_[1] + topology[1], meshblock_[2] + topology[2]};
}

std::array<int, 3> Grid::meshblock() const {
    return meshblock_;
}

const std::vector<Leaf>& Grid::leaves() const{
    return leaves_;
}

int Grid::mx_nest() const {
    // >= 1
    return mx_nest_;
}

double Grid::cell_size(int d, int amr_level) const {
    assert(amr_level >= 0 && amr_level < mx_nest() && "amr_level out of bounds");
    return dx_root_[d] / (1 << amr_level);
}

std::array<double, 3> Grid::xmin() const {
    return x_low_;
}

std::array<double, 3> Grid::xmax() const {
    return x_high_;
}

std::array<double, 3> Grid::dx(int amr_level) const {
    assert(amr_level >= 0 && amr_level < mx_nest() && "amr_level out of bounds");
    std::array<double, 3> res;
    for (int i = 0; i < 3; ++i){
        res[i] = dx_root_[i] / (1 << amr_level);
    }
    return res;
}

std::array<int, 3> Grid::nb() const {
    return nb_; // same as root_block_idx_.shape()
}

std::array<double, 3> Grid::impl_coords(const IndexType& topology, const std::array<double, 3>& xmin, const std::array<double, 3>& dx, const std::array<int, 3>& idx) const {
    std::array<double, 3> out;
    for (int d = 0; d < 3; ++d){
        const int tp  = topology[d];
        assert((tp == 0 || tp == 1) && "Invalid IndexType");
        out[d] = xmin[d] + (1 - tp) * dx[d] / 2 + idx[d] * dx[d];
    }
    return out;
}

size_t Grid::build_forest(const std::vector<int>& is_leaf){
    size_t next = 0;
    // i is fastest
    ndspan::for_each<ndspan::Fastest::Left>(
        [&](const int i, const int j, const int k){
            root_block_idx_(i, j, k) = this->build_subtree_impl(is_leaf, next, 0, {i, j, k});
        }, static_cast<size_t>(nb_[0]), static_cast<size_t>(nb_[1]), static_cast<size_t>(nb_[2]));
    return next;
}

int Grid::build_subtree_impl(const std::vector<int>& is_leaf, size_t& next, int lvl, const std::array<int, 3>& idx){
    const size_t n = next++;
    if (is_leaf.at(n) != 0){
        std::array<double, 3> xmin{};
        for (int d = 0; d < 3; ++d){
            xmin[d] = x_low_[d] + idx[d] * meshblock_[d] * this->cell_size(d, lvl);
        }
        nodes_[n].leaf = static_cast<int>(leaves_.size());
        leaves_.push_back({.amr_lvl=lvl, .block_idx=idx, .xmin=xmin});
    } else {
        for (int c = 0; c < 8; ++c){ // c = ic1 + 2*ic2 + 4*ic3
            nodes_[n].child[c] = build_subtree_impl(is_leaf, next, lvl + 1, {2 * idx[0] + (c & 1), 2 * idx[1] + ((c >> 1) & 1), 2 * idx[2] + (c >> 2)});
        }
    }
    return static_cast<int>(n);
}

// ============================ OctreeInterp ============================

bool OctreeInterp::interp_all(double* out, const std::array<double, 3> coords) const {
    assert(allocated_ && "interp_all() before allocate_data()");
    const int leaf_idx = grid_->find_leaf(coords);
    if (leaf_idx == -1){
        return false;
    } else {
        const Leaf leaf = grid_->leaves()[leaf_idx]; // Cheap to copy
        const std::array<double, 3> dxl = grid_->dx(leaf.amr_lvl);
        const std::array<int, 3> nx = grid_->meshblock();

        for (size_t g = 0; g < data_.size(); ++g){
            const TopologicalGroup& group = data_[g];
            // The stencil and the weights depend only on the topology, so the whole group shares them
            const IndexType index_type = group.topology();
            std::array<double, 8> weight;
            std::array<std::array<int, 2>, 3> cell = fill_weight(weight, index_type, coords, nx, leaf.xmin, dxl);
            FView5D<const double> values = group.values();
            const std::vector<size_t>& glob_idx = glob_idx_of_group_[g];
            FView3D<const double> view3d(nullptr, values.shape(0), values.shape(1), values.shape(2));
            for (size_t q = 0; q < group.nvars(); ++q){
                // TODO This might not be very cache-friendly.
                // Maybe the group.values should be arranged differently
                view3d.set_data(values.ptr(0, 0, 0, q, leaf_idx));
                out[glob_idx[q]] = interp_single(view3d, weight, cell);
            }
        }
        return true;
    }
}

std::array<std::array<int, 2>, 3> OctreeInterp::fill_weight(std::array<double, 8>& out, const IndexType& index_type, const std::array<double, 3>& coords, const std::array<int, 3>& nx, const std::array<double, 3>& xmin, const std::array<double, 3> dx) {
    std::array<std::array<int, 2>, 3> cell; // cell[d] = {lower, upper} index along d
    std::array<double, 3> w; // weight of the upper index along d
    for (int d = 0; d < 3; ++d){
        const int n = nx[d] + index_type[d]; // stored points along d
        const double t = (coords[d] - xmin[d]) / dx[d] - 0.5 * (1 - index_type[d]); // in storage indices
        const int lower = static_cast<int>(std::floor(t));
        w[d] = t - lower;
        // Clamped into the block: exact along face-centred directions, where both block faces are stored.
        // Along cell-centred ones it holds the border value within half a cell of the block border,
        // until there are ghost cells.
        cell[d] = {std::clamp(lower, 0, n - 1), std::clamp(lower + 1, 0, n - 1)};
    }
    for (int c = 0; c < 8; ++c){
        // corner c = (c & 1, (c >> 1) & 1, c >> 2)
        out[c] = ((c & 1) ? w[0] : 1 - w[0]) * ((c & 2) ? w[1] : 1 - w[1]) * ((c & 4) ? w[2] : 1 - w[2]);
    }
    return cell;
}

const std::shared_ptr<Grid>& OctreeInterp::grid() const {
    return grid_;
}

size_t OctreeInterp::nvars() const {
    return vars_.size();
}

const std::vector<std::string>& OctreeInterp::fields() const {
    return vars_;
}

const TopologicalGroup* OctreeInterp::find_group(IndexType topology) const {
    auto group = std::ranges::find(data_, topology, &TopologicalGroup::topology);
    if (group == data_.end()){
        return nullptr;
    } else {
        return std::to_address(group); // or &(*group)
    }
}

FView5D<double> OctreeInterp::values(IndexType topology) & {
    if (!allocated_){
        throw std::logic_error("values() called before allocate_data()");
    }
    TopologicalGroup* group = this->try_find_group(topology);
    return group->values();
}

FView4D<double> OctreeInterp::values(IndexType topology, int leaf) & {
    if (!allocated_){
        throw std::logic_error("values() called before allocate_data()");
    }
    TopologicalGroup* group = this->try_find_group(topology);
    return group->values(leaf);
}

bool OctreeInterp::allocated() const {
    return allocated_;
}

size_t OctreeInterp::field_idx(std::string_view name) const {
    const auto iter = std::ranges::find(vars_, name);
    if (iter == vars_.end()){
        throw DublicateFieldError("Field with '" + std::string(name) + "'");
    }
    return iter - vars_.begin();
}

const std::vector<TopologicalGroup>& OctreeInterp::data() const {
    return data_;
}

double OctreeInterp::interp_single(FView3D<const double> values, const std::array<double, 8>& weight, const std::array<std::array<int, 2>, 3>& cell) {
    double res = 0.0;
    for (int c = 0; c < 8; ++c){
        res += weight[c] * values(cell[0][c & 1], cell[1][(c >> 1) & 1], cell[2][c >> 2]);
    }
    return res;
}

void OctreeInterp::allocate_data(){
    if (allocated_){
        throw std::logic_error("allocate_data() called twice");
    }
    assert(grid_.get() != nullptr && "grid not initialized");
    std::array<int, 3> mb = this->grid()->meshblock();
    for (TopologicalGroup& group : data_){
        group.allocate(mb, this->grid()->leaves().size());
        group.values().fill(std::numeric_limits<double>::quiet_NaN());
    }
    allocated_ = true;
}

void OctreeInterp::add_field(std::string name, IndexType topology){
    if (allocated_){
        throw std::logic_error("add_field('" + name + "') called after allocate_data()");
    }
    // The names must be unique across all groups, not only within the group of `topology`
    if (std::ranges::find(vars_, name) != vars_.end()){
        throw DublicateFieldError("Duplicate field name '" + name + "'");
    }
    auto group = std::ranges::find(data_, topology, &TopologicalGroup::topology);
    if (group == data_.end()){
        group = data_.emplace(data_.end(), topology); // The constructor validates the topology
        glob_idx_of_group_.emplace_back();
    }
    const size_t group_idx = group - data_.begin();
    group->add_name(name);
    glob_idx_of_group_[group_idx].push_back(vars_.size());
    vars_.push_back(std::move(name));
}

const TopologicalGroup* OctreeInterp::try_find_group(IndexType topology) const {
    if (const auto* group = this->find_group(topology)){
        return group;
    } else {
        std::ostringstream message;
        message << "Group with index type {" << topology[0] << " " << topology[1] << " " << topology[2] << "} not registered";
        throw std::runtime_error(message.str());
    }
}

TopologicalGroup* OctreeInterp::try_find_group(IndexType topology) {
    return const_cast<TopologicalGroup*>(std::as_const(*this).try_find_group(topology));
}

TopologicalGroup* OctreeInterp::find_mut_group(IndexType topology) {
    const TopologicalGroup* group = this->find_group(topology);
    return const_cast<TopologicalGroup*>(group);
}

} // namespace oct
