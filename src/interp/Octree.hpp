#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include "utils.hpp"


namespace oct{
// e.g. (0, 0, 0) for cell-centered
//      (1, 0, 0) for face-centered in the x-direction
using IndexType = std::array<int, 3>; // Name stolen from AMReX

using namespace grel;

// Lets clang warn when a returned view outlives the object it points into. Other compilers ignore it.
#ifdef __has_cpp_attribute
#  if __has_cpp_attribute(clang::lifetimebound)
#    define OCT_LIFETIMEBOUND [[clang::lifetimebound]]
#  endif
#endif
#ifndef OCT_LIFETIMEBOUND
#  define OCT_LIFETIMEBOUND
#endif

struct Leaf{
    int amr_lvl; // 0...max_lvl (e.g. 0...2 for mxnest = 3, where mxnext = 1 means no AMR)
    std::array<int, 3> block_idx; // 0-based, converted from BHAC's 1-based
    std::array<double, 3> xmin; // lower corner, code-coordinates
};

struct Node{
    int leaf = -1; //Leaf idx, or -1 if refined
    std::array<int, 8> child = {-1, -1, -1, -1, -1, -1, -1, -1}; // column-major, // c = ic1 + 2*ic2 + 4*ic3

    bool is_leaf() const;
};

class DublicateFieldError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

namespace detail{
struct StringHash {
    using is_transparent = void;   // enables heterogeneous lookup
    size_t operator()(std::string_view sv) const noexcept;
};

using StringMap = std::unordered_map<std::string, size_t, StringHash, std::equal_to<>>;
} // namespace oct::detail

class TopologicalGroup{
public:
    TopologicalGroup(IndexType topology);

    // Valid for the lifetime of the group. OctreeInterp allocates each group only once
    FView5D<const double> values() const OCT_LIFETIMEBOUND;

    FView4D<const double> values(int leaf) const OCT_LIFETIMEBOUND;

    const std::vector<std::string>& names() const;

    const IndexType& topology() const;

    int var_idx(std::string_view name) const;

    size_t nvars() const;

    // ----------- MODIFIERS -----------

    // Valid for the lifetime of the group. OctreeInterp allocates each group only once
    FView5D<double> values() OCT_LIFETIMEBOUND;

    FView4D<double> values(int leaf) OCT_LIFETIMEBOUND;

    void add_name(std::string name);

    void allocate(std::array<int, 3> meshblock, size_t leaf_count);

private:
    IndexType topology_; // ID of the TopologicalGroup
    detail::StringMap var_map_; // local_map[name] = local_idx in `values`
    std::vector<std::string> names_; // names[local_idx] = str, the reverse map
    FArray5D<double> values_{}; // values(i, j, k, var, leaf) = double
};


// A field that a derived class adds on top of the file's fields
struct FieldId{
    std::string name;
    IndexType topology;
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
    );

    int find_leaf(std::array<double, 3> coords) const;

    std::array<double, 3> coords(const std::array<int, 3>& idx, const Leaf& meshblock, const IndexType& topology) const;

    /// @brief f(i, j, k, {coords}, {dx}) over every point of `topology` in the block (meshblock + topology per direction)
    template<typename F>
    void for_ijk_coords(F&& f, const Leaf& meshblock, IndexType topology) const;

    /// @brief f(i, j, k) over every point of `topology` in a block (meshblock + topology per direction)
    template<typename F>
    void for_ijk(F&& f, IndexType topology) const;

    /// @brief Points per direction in a block for `topology`, e.g. meshblock + 1 along a face normal
    IndexType npoints(const IndexType& topology) const;

    std::array<int, 3> meshblock() const;

    const std::vector<Leaf>& leaves() const;

    int mx_nest() const; // >= 1

    double cell_size(int d, int amr_level) const;

    std::array<double, 3> xmin() const;

    std::array<double, 3> xmax() const;

    std::array<double, 3> dx(int amr_level) const;

    std::array<int, 3> nb() const;

private:

    std::array<double, 3> impl_coords(const IndexType& topology, const std::array<double, 3>& xmin, const std::array<double, 3>& dx, const std::array<int, 3>& idx) const;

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

    OctreeInterp(std::shared_ptr<Grid> grid) : grid_(std::move(grid)) {}

    virtual ~OctreeInterp() = default;

    // Interpolates every field at `coords` (trilinear, in code coordinates) into `worker`, ordered by global
    // field index, then calls func(worker.data()). Returns false, without calling func, if coords is outside the grid.
    bool interp_all(double* out, std::array<double, 3> coords) const;

    static std::array<std::array<int, 2>, 3> fill_weight(std::array<double, 8>& out, const IndexType& index_type, const std::array<double, 3>& coords, const std::array<int, 3>& nx, const std::array<double, 3>& xmin, std::array<double, 3> dx);

    const std::shared_ptr<Grid>& grid() const;

    size_t nvars() const;

    const std::vector<std::string>& fields() const;

    // Groups are only exposed as const, so the layout cannot change after allocate_data().
    // Do not add an accessor that returns a mutable TopologicalGroup.
    const TopologicalGroup* find_group(IndexType topology) const;

    // Non-owning, non-resizable, but mutable view of all the data in a topological group
    // view(i, j, k, var, leaf), `i` changes fastest.
    // Only available after allocate_data(), and valid for the lifetime of this object: the layout
    // is frozen by then, so nothing else reallocates the data. Not available on temporaries.
    FView5D<double> values(IndexType topology) & OCT_LIFETIMEBOUND;

    FView4D<double> values(IndexType topology, int leaf) & OCT_LIFETIMEBOUND;

    FView5D<double> values(IndexType topology) && = delete; // The view would dangle at the end of the expression
    FView4D<double> values(IndexType topology, int leaf) && = delete;

    bool allocated() const;

    size_t field_idx(std::string_view name) const;

    const std::vector<TopologicalGroup>& data() const;

    // Allocates the 5D arrays for each topological group, filled with NaN, and freezes the layout:
    // afterwards add_field() and allocate_data() throw, so views from values() stay valid
    void allocate_data();

    // Adds a field to the group of its topology (creating the group if needed), with the next global index
    // Throws, leaving the fields unchanged, if `name` exists in any group, `topology` is invalid,
    // or allocate_data() was already called
    void add_field(std::string name, IndexType topology);

    static double interp_single(FView3D<const double> values, const std::array<double, 8>& weight, const std::array<std::array<int, 2>, 3>& cell);
    
protected:

    OctreeInterp() = default;

    // Snapshot grid
    std::shared_ptr<Grid> grid_;

private:
    // Main 3D data for each variable in every leaf
    std::vector<TopologicalGroup> data_; // For different IndexTypes
    std::vector<std::vector<size_t>> glob_idx_of_group_; // glob_...[group_idx][local_idx] = global_idx
    std::vector<std::string> vars_; // All fields from all topological groups, in the order they were added
    bool allocated_ = false; // Set once by allocate_data(), after which the layout cannot change

    const TopologicalGroup* try_find_group(IndexType topology) const;

    TopologicalGroup* try_find_group(IndexType topology);

    TopologicalGroup* find_mut_group(IndexType topology);
};


// ============ Template definitions (they take arbitrary callables, so they stay in the header) ============

template<typename F>
void Grid::for_ijk_coords(F&& f, const Leaf& meshblock, const IndexType topology) const {
    const std::array<double, 3> dx = this->dx(meshblock.amr_lvl);
    const IndexType lims = this->npoints(topology);
    ndspan::for_each<Fastest::Left>([&](const int i, const int j, const int k){
        const std::array<double, 3> coords = this->impl_coords(topology, meshblock.xmin, dx, {i, j, k});
        f(i, j, k, coords, dx);
    }, lims[0], lims[1], lims[2]);
}

template<typename F>
void Grid::for_ijk(F&& f, const IndexType topology) const {
    const IndexType lims = this->npoints(topology);
    ndspan::for_each<Fastest::Left>([&](const int i, const int j, const int k){
        f(i, j, k);
    }, lims[0], lims[1], lims[2]);
}


} // namespace oct
