#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include "utils.hpp"


namespace oct{



struct Leaf{
    int amr_lvl; // 0...max_lvl (e.g. 0...2 for mxnest = 3, where mxnext = 1 means no AMR)
    std::array<int, 3> block_idx; // 0-based, converted from BHAC's 1-based
    std::array<Real, 3> xmin; // lower corner, code-coordinates
};


struct Node{
    int leaf = -1; //Leaf idx, or -1 if refined
    std::array<int, 8> child = {-1, -1, -1, -1, -1, -1, -1, -1}; // column-major, // c = ic1 + 2*ic2 + 4*ic3

    bool is_leaf() const;
};


class OrderedFieldMap{
public:

    OrderedFieldMap() = default;

    size_t size() const {
        return names_.size();
    }

    const NameList& names() const {return names_;}

    void add_name(std::string name){
        if (var_map_.contains(name)){
            throw DublicateFieldError("Duplicate field name '" + name + "'");
        }
        var_map_.emplace(name, this->size());
        names_.push_back(std::move(name));
    }

    size_t get_idx(std::string_view name) const {
        auto it = var_map_.find(name);
        if (it == var_map_.end()){
            throw std::out_of_range("Unknown variable: " + std::string(name));
        }
        return it->second;
    }

private:
    detail::StringMap var_map_; // local_map[name] = idx, the idx-th name added
    NameList names_; // names[idx] = str, the reverse map
};


class TopologicalGroup{
public:
    TopologicalGroup(OrderedFieldMap fields, IndexType topology, std::array<int, 3> meshblock, size_t leaf_count);

    // Valid for the lifetime of the group. OctreeInterp allocates each group only once
    FView5D<const Real> values() const LIFETIMEBOUND;
    FView4D<const Real> values(int leaf) const LIFETIMEBOUND;
    const NameList&     names() const;
    IndexType           topology() const;
    int                 field_idx(std::string_view name) const;
    size_t              nvars() const;

    // ----------- MODIFIERS -----------
    FView5D<Real> values() LIFETIMEBOUND;
    FView4D<Real> values(int leaf) LIFETIMEBOUND;

private:
    OrderedFieldMap field_map_; // maps field names to their index (and reversely), where the index depends on the order the field name was appended.

    IndexType topology_; // ID of the TopologicalGroup
    FArray5D<Real> values_{}; // values(i, j, k, var, leaf) = Real
};


/// @brief Const-interface only class, to be shared among threads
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
        std::array<Real, 3> x_low,
        std::array<Real, 3> x_high,
        const std::vector<int>& is_leaf,
        size_t node_count,
        size_t leaf_count,
        int max_nest
    );

    std::array<int, 3>          meshblock() const;

    const std::vector<Leaf>&    leaves() const;

    int                         mx_nest() const; // >= 1

    std::array<Real, 3>         xmin() const;

    std::array<Real, 3>         xmax() const;

    std::array<Real, 3>         dx(int amr_level) const;

    std::array<int, 3>          nb() const;

    int find_leaf(std::array<Real, 3> coords) const;

    /// @brief Points per direction in a block for `topology`, e.g. meshblock + 1 along a face normal
    std::array<int, 3>          npoints(const IndexType& topology) const;

    Real                        cell_size(int d, int amr_level) const;

    std::array<Real, 3>         coords(
        const std::array<int, 3>& idx,
        const Leaf& meshblock,
        const IndexType& topology) const;

    /// @brief f(i, j, k, {coords}, {dx}) over every point of `topology` in the block (meshblock + topology per direction)
    template<typename F>
    void for_ijk_coords(F&& f, const Leaf& meshblock, IndexType topology) const;

    /// @brief f(i, j, k) over every point of `topology` in a block (meshblock + topology per direction)
    template<typename F>
    void for_ijk(F&& f, IndexType topology) const;

private:

    std::array<Real, 3> impl_coords(const IndexType& topology, const std::array<Real, 3>& xmin, const std::array<Real, 3>& dx, const std::array<int, 3>& idx) const;

    /*
    Assumes the root blocks are arranged in Fortran order (SFC_ON_BASE undefined)
    This is decoded in the fact that root_block_idx_ has Layout::F
    // Returns the number of nodes
    */
    size_t build_forest(const std::vector<int>& is_leaf);

    // Builds the subtree whose depth-first flags start at is_leaf[next], returns its node index.
    int build_subtree_impl(const std::vector<int>& is_leaf, size_t& next, int lvl, const std::array<int, 3>& idx);

    // ---------- Domain ---------
    std::array<int, 3> mesh_{}; // e.g. 96 48 48
    std::array<int, 3> meshblock_{}; // e.g. 16 8 8
    std::array<Real, 3> x_low_{};
    std::array<Real, 3> x_high_{};
    // ---------------------------

    // ------- Quantities derived from the ones above -------
    // ----- root_block_idx_'s shape is derived, not its elements ----

    std::array<Real, 3> dx_root_{}; // cell size in the base resolution.

    // octree layout
    std::array<int, 3> nb_{}; // shape of root_block_idx
    FArray3D<int> root_block_idx_{}; // node idx of each base block


    // ============ Octree forest ===============
    int mx_nest_ = 0; // >= 1, e.g. If == 3, then there is the base level and 2 amr levels

    // octree data
    std::vector<Leaf> leaves_; // depth-first, as stored
    std::vector<Node> nodes_; // All tree nodes, including refined parents
    // ==========================================
};


class FieldPool{
public:
    FieldPool() = default;

    // Adds a field to the group of its topology (creating the group if needed), with the next global index
    // Throws, leaving the fields unchanged, if `name` exists in any group
    void add_field(std::string name, IndexType topology){
        // The names must be unique across all groups, not only within the group of `topology`
        if (std::ranges::find(names_, name) != names_.end()){
            throw DublicateFieldError("Duplicate field name '" + name + "'");
        }
        auto tp = std::ranges::find(index_types_, topology);
        if (tp == index_types_.end()){
            tp = index_types_.emplace(index_types_.end(), topology); // The constructor validates the topology
            glob_idx_.emplace_back();
            field_maps_.emplace_back();
        }
        const size_t tp_idx = tp - index_types_.begin();
        field_maps_[tp_idx].add_name(name);
        glob_idx_[tp_idx].push_back(names_.size());
        names_.push_back(std::move(name));
    }
    
    // call(IndexType, OrderedFieldMap, const std::vector<size_t>& global_order_per_field, extra_per_topology_containers)
    template<typename Callable, typename... PerTopology>
    void per_topology(Callable&& call, PerTopology&&... array) const {
        for (size_t i = 0; i < field_maps_.size(); ++i){
            call(index_types_[i], field_maps_[i], glob_idx_[i], array[i]...);
        }
    }

    size_t size() const {
        return names_.size();
    }

    const NameList& names() const {
        return names_;
    }
    
private:
    // ------- Data per topology type -------
    std::vector<IndexType> index_types_;
    std::vector<OrderedFieldMap> field_maps_;
    std::vector<std::vector<size_t>> glob_idx_; // glob_idx_[topology][local_idx] = global_idx

    // --------- Register-order dependent data from all TP types --------
    NameList names_; // All fields from all topological types, in the order they were added
};


class OctreeInterp{
public:

    OctreeInterp(std::shared_ptr<Grid> grid, FieldPool field_pool) : grid_(std::move(grid)), field_pool_(std::move(field_pool)) {
        assert(grid_.get() != nullptr && "grid not initialized");
        const std::array<int, 3> mb = this->grid()->meshblock();
        const size_t leaf_count = this->grid()->leaves().size();

        field_pool_.per_topology(
            [&](const IndexType& topology, OrderedFieldMap field_map, const auto& /**/){
                // appending a new TopologicalGroup,
                // each one requiring large memory allocation
                data_.emplace_back(std::move(field_map), topology, mb, leaf_count);
                TopologicalGroup& group = data_.back();
                group.values().fill(std::numeric_limits<Real>::quiet_NaN());
            }
        );
    }

    virtual ~OctreeInterp() = default;

    // Interpolates every field at `coords` (trilinear, in code coordinates) into `worker`, ordered by global
    // field index, then calls func(worker.data()). Returns false, without calling func, if coords is outside the grid.
    bool interp_all(Real* out, std::array<Real, 3> coords) const;

    static std::array<std::array<int, 2>, 3> fill_weight(std::array<Real, 8>& out, IndexType index_type, std::array<Real, 3> coords, std::array<int, 3> nx, std::array<Real, 3> xmin, std::array<Real, 3> dx);

    const std::shared_ptr<Grid>& grid() const;

    size_t nvars() const;

    const NameList& fields() const;

    const TopologicalGroup* find_group(IndexType topology) const;

    // Non-owning, non-resizable, but mutable view of all the data in a topological group
    // view(i, j, k, var, leaf), `i` changes fastest.
    // Valid for the lifetime of this object: the layout
    FView5D<Real> values(IndexType topology) & LIFETIMEBOUND;
    // Adds a field to the group of its topology (creating the group if needed), with the next global index
    // Throws, leaving the fields unchanged, if `name` exists in any group
    FView4D<Real> values(IndexType topology, int leaf) & LIFETIMEBOUND;

    FView5D<Real> values(IndexType topology) && = delete; // The view would dangle at the end of the expression
    FView4D<Real> values(IndexType topology, int leaf) && = delete;

    size_t field_idx(std::string_view name) const;

    const std::vector<TopologicalGroup>& data() const;

    static Real interp_single(FView3D<const Real> values, const std::array<Real, 8>& weight, const std::array<std::array<int, 2>, 3>& cell);
    
protected:

    OctreeInterp() = default;

    // Snapshot grid
    std::shared_ptr<Grid> grid_;

private:
    FieldPool field_pool_;
    // Main 3D data for each variable in every leaf
    std::vector<TopologicalGroup> data_; // For different IndexTypes


    const TopologicalGroup* try_find_group(IndexType topology) const;

    TopologicalGroup* try_find_group(IndexType topology);

    TopologicalGroup* find_mut_group(IndexType topology);
};


// ============ Template definitions (they take arbitrary callables, so they stay in the header) ============

template<typename F>
void Grid::for_ijk_coords(F&& f, const Leaf& meshblock, const IndexType topology) const {
    const std::array<Real, 3> dx = this->dx(meshblock.amr_lvl);
    const std::array<int, 3> lims = this->npoints(topology);
    ndspan::for_each<Fastest::Left>([&](const int i, const int j, const int k){
        const std::array<Real, 3> coords = this->impl_coords(topology, meshblock.xmin, dx, {i, j, k});
        f(i, j, k, coords, dx);
    }, lims[0], lims[1], lims[2]);
}

template<typename F>
void Grid::for_ijk(F&& f, const IndexType topology) const {
    const std::array<int, 3> lims = this->npoints(topology);
    ndspan::for_each<Fastest::Left>([&](const int i, const int j, const int k){
        f(i, j, k);
    }, lims[0], lims[1], lims[2]);
}


} // namespace oct
