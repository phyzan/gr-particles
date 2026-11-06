#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utils.hpp>

namespace oct{
// e.g. (0, 0, 0) for cell-centered
//      (1, 0, 0) for face-centered in the x-direction
using IndexType = std::array<int, 3>; // Name stolen from AMReX

using namespace grel;

struct Leaf{
    int amr_lvl; // 0...max_lvl (e.g. 0...2 for mxnest = 3, where mxnext = 1 means no AMR)
    std::array<int, 3> block_idx; // 0-based, converted from BHAC's 1-based
    std::array<double, 3> xmin; // lower corner, code-coordinates
};

struct Node{
    int leaf = -1; //Leaf idx, or -1 if refined
    std::array<int, 8> child = {-1, -1, -1, -1, -1, -1, -1, -1}; // column-major, // c = ic1 + 2*ic2 + 4*ic3

    bool is_leaf() const { return leaf >= 0;}
};


struct TopologicalGroup{
    IndexType topology; // ID of the TopologicalGroup
    std::vector<std::string> names; // names[var] = str
    std::vector<size_t> global_idx;
    FArray5D<double> values; // values(i, j, k, var, leaf) = double

    size_t nvars() const {
        return names.size();
    }
};

// A field that a derived class adds on top of the file's fields
struct FieldId{
    std::string name;
    IndexType topology;
};


class DublicateFieldError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class Grid{
    /*
    All public member functions must be const,
    so that a Grid object can safely be shared by
    many threads (e.g. using shared_ptr)
    */
public:

    Grid() = delete;
    Grid(const Grid&) = delete;
    Grid& operator=(const Grid&) = delete;
    Grid(Grid&&) = default;
    Grid& operator=(Grid&&) = default;
    ~Grid() = default;

    Grid(
        std::array<int, 3> mesh, // base resolution of the entire grid
        std::array<int, 3> meshblock, // cells per block,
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

    int find_leaf(const std::array<double, 3> coords) const {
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

    std::array<int, 3> meshblock() const {
        return meshblock_;
    }

    const std::vector<Leaf>& leaves() const{
        return leaves_;
    }

    int mx_nest() const {
        // >= 1
        return mx_nest_;
    }

    double cell_size(int d, int amr_level) const {
        assert(amr_level >= 0 && amr_level < mx_nest() && "amr_level out of bounds");
        return dx_root_[d] / (1 << amr_level);
    }

    std::array<double, 3> dx(int amr_level) const {
        assert(amr_level >= 0 && amr_level < mx_nest() && "amr_level out of bounds");
        std::array<double, 3> res;
        for (int i = 0; i < 3; ++i){
            res[i] = dx_root_[i] / (1 << amr_level);
        }
        return res;
    }

    std::array<int, 3> nb() const {
        return nb_; // same as root_block_idx_.shape()
    }

private:

    /*
    Assumes the root blocks are arranged in Fortran order (SFC_ON_BASE undefined)
    This is decoded in the fact that root_block_idx_ has Layout::F
    // Returns the number of nodes
    */
    size_t build_forest(const std::vector<int>& is_leaf){
        size_t next = 0;
        // i is fastest
        ndspan::for_each<ndspan::Fastest::Left>(
            [&](const int i, const int j, const int k){
                root_block_idx_(i, j, k) = this->build_subtree_impl(is_leaf, next, 0, {i, j, k});
            }, static_cast<size_t>(nb_[0]), static_cast<size_t>(nb_[1]), static_cast<size_t>(nb_[2]));
        return next;
    }

    // Builds the subtree whose depth-first flags start at is_leaf[next], returns its node index.
    int build_subtree_impl(const std::vector<int>& is_leaf, size_t& next, int lvl, const std::array<int, 3>& idx){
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

    // ---------- Domain ---------
    std::array<int, 3> mesh_{}; // e.g. 96 48 48
    std::array<int, 3> meshblock_{}; // e.g. 16 8 8
    std::array<double, 3> x_low_{};
    std::array<double, 3> x_high_{};
    // ---------------------------

    // ------- Quantities derived from the ones above -------
    // ----- root_block_idx_'s shape is derived, not its elements ----

    std::array<double, 3> dx_root_{}; // cell size in the base resolution.

    // octree layout
    std::array<int, 3> nb_{}; // shape of root_block_idx
    FArray3D<int> root_block_idx_{}; // node idx of each base block


    // ============ Octree forest ===============
    int mx_nest_{}; // >= 1, e.g. If == 3, then there is the base level and 2 amr levels

    // octree data
    std::vector<Leaf> leaves_; // depth-first, as stored
    std::vector<Node> nodes_; // All tree nodes, including refined parents
    // ==========================================
};



class OctreeInterp{
public:

    // Interpolates every field at `coords` (trilinear, in code coordinates) into `worker`, ordered by global
    // field index, then calls func(worker.data()). Returns false, without calling func, if coords is outside the grid.
    bool interp(double* out, const std::array<double, 3> coords) const {
        const int leaf_idx = grid_->find_leaf(coords);
        if (leaf_idx == -1){
            return false;
        } else {
            const Leaf leaf = grid_->leaves()[leaf_idx]; // Cheap to copy
            const std::array<double, 3> dxl = grid_->dx(leaf.amr_lvl);
            const std::array<int, 3> nx = grid_->meshblock();

            for (const TopologicalGroup& group : data_){
                // The stencil and the weights depend only on the topology, so the whole group shares them
                const IndexType index_type = group.topology;
                std::array<std::array<int, 2>, 3> cell; // cell[d] = {lower, upper} index along d
                std::array<double, 3> w; // weight of the upper index along d
                for (int d = 0; d < 3; ++d){
                    const int n = nx[d] + index_type[d]; // stored points along d
                    const double t = (coords[d] - leaf.xmin[d]) / dxl[d] - 0.5 * (1 - index_type[d]); // in storage indices
                    const int lower = static_cast<int>(std::floor(t));
                    w[d] = t - lower;
                    // Clamped into the block: exact along face-centred directions, where both block faces are stored.
                    // Along cell-centred ones it holds the border value within half a cell of the block border,
                    // until there are ghost cells.
                    cell[d] = {std::clamp(lower, 0, n - 1), std::clamp(lower + 1, 0, n - 1)};
                }
                std::array<double, 8> weight; // corner c = (c & 1, (c >> 1) & 1, c >> 2)
                for (int c = 0; c < 8; ++c){
                    weight[c] = ((c & 1) ? w[0] : 1 - w[0]) * ((c & 2) ? w[1] : 1 - w[1]) * ((c & 4) ? w[2] : 1 - w[2]);
                }
                for (size_t q = 0; q < group.nvars(); ++q){
                    // TODO This might not be very cache-friendly.
                    // Maybe the group.values should be arranged differently
                    double res = 0.0;
                    for (int c = 0; c < 8; ++c){
                        res += weight[c] * group.values(cell[0][c & 1], cell[1][(c >> 1) & 1], cell[2][c >> 2], q, leaf_idx);
                    }
                    out[group.global_idx[q]] = res;
                }
            }

            return true;
        }
    }

    const std::shared_ptr<Grid>& grid() const {
        return grid_;
    }

    size_t nvars() const {
        return vars_.size();
    }

    const std::vector<std::string>& fields() const {
        return vars_;
    }

    const TopologicalGroup* find_group(IndexType topology) const {
        auto group = std::ranges::find(data_, topology, &TopologicalGroup::topology);
        if (group == data_.end()){
            return nullptr;
        } else {
            return std::to_address(group); // or &(*group)
        }
    }

    // Non-owning/resizable, but mutable view of all the data in a topological group
    // setter(FView5D<double> data), data(i, j, k, var, leaf), `i` changes fastest
    template<typename F>
    void fill_group(F&& setter, IndexType topology){
        TopologicalGroup* group = this->try_find_group(topology);
        setter(group->values.view());
    }

protected:

    // Allocates the 5D arrays for each topological group
    // If called more than once, discards pre-existing values
    void allocate_data(){
        assert(grid_.get() != nullptr && "grid not initialized");
        std::array<int, 3> mb = this->grid()->meshblock();
        for (TopologicalGroup& group : data_){
            const IndexType& t = group.topology;
            group.values.resize(mb[0] + t[0], mb[1] + t[1], mb[2] + t[2], group.nvars(), this->grid()->leaves().size());
            group.values.fill(std::numeric_limits<double>::quiet_NaN());
        }
    }

    // Adds a field to the group of its topology (creating the group if needed), with the next global index
    void add_field(std::string name, IndexType topology){
        if (std::ranges::any_of(topology, [](int t){ return t != 0 && t != 1; })){
            throw std::runtime_error("Topology of '" + name + "' must be 0 (cell-centred) or 1 (face-centred) in each direction");
        }
        for (const TopologicalGroup& g : data_){
            if (std::ranges::find(g.names, name) != g.names.end()){
                throw DublicateFieldError("Duplicate field name '" + name + "'");
            }
        }
        auto group = std::ranges::find(data_, topology, &TopologicalGroup::topology);
        if (group == data_.end()){
            group = data_.emplace(data_.end());
            group->topology = topology;
        }
        group->names.push_back(name);
        group->global_idx.push_back(vars_.size());
        vars_.push_back(std::move(name));
    }

    // Snapshot grid
    std::shared_ptr<Grid> grid_;

private:
    // Main 3D data for each variable in every leaf
    std::vector<TopologicalGroup> data_; // For different IndexTypes
    std::vector<std::string> vars_; // All fields from all topological groups, in the order they were added

    const TopologicalGroup* try_find_group(IndexType topology) const {
        if (const auto* group = this->find_group(topology)){
            return group;
        } else {
            std::ostringstream message;
            message << "Group with index type {" << topology[0] << " " << topology[1] << " " << topology[2] << "} not registered";
            throw std::runtime_error(message.str());
        }
    }

    TopologicalGroup* try_find_group(IndexType topology) {
        return const_cast<TopologicalGroup*>(std::as_const(*this).try_find_group(topology));
    }

    TopologicalGroup* find_mut_group(IndexType topology) {
        const TopologicalGroup* group = this->find_group(topology);
        return const_cast<TopologicalGroup*>(group);
    }
};


} // namespace oct
