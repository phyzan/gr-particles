#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <ndspan/ndspan.hpp>


namespace oct{

template<typename T, size_t Dim>
using FArrayND = ndspan::FArrayND<T, Dim>;

template<typename T, size_t Dim>
using FViewND = ndspan::FViewND<T, Dim>;


// --------- Declarations of all data structures ---------
template<typename T, size_t Dim>
class BlockTree;

template<typename T, typename Topo>
class BlockForest;

template<typename T, typename Topo>
class StaticBlockForest;
// -------------------------------------------------------


// e.g. (0, 0, 0) for cell-centered
//      (1, 0, 0) for face-centered in the x-direction
// Name stolen from AMReX
template<size_t Dim>
class IndexType{
public:
    IndexType(std::array<uint8_t, Dim> data) : data_(data) {
        for ([[maybe_unused]] uint8_t& value : data_){
            assert((value == 0 || value == 1) && "Index-type is invalid");
        }
    }

    template<std::integral... int_t>
    requires (sizeof...(int_t) == Dim)
    IndexType(int_t... i) : IndexType(std::array<uint8_t, Dim>{static_cast<uint8_t>(i)...}) {}

    uint8_t operator[](const auto d) const {
        return data_[d];
    }

    IndexType& set(const auto d, uint8_t value){
        assert((value == 0 || value == 1) && "Index-type is invalid");
        this->data_[d] = value;
        return *this;
    }

    bool operator==(const IndexType&) const = default;

private:
    std::array<uint8_t, Dim> data_;
};


namespace detail{

// The BlockTree class allows access to specific classes
template<typename Holder>
class Key{
    // private constructor, only `Holder` can instantiate it
    friend Holder;
    constexpr explicit Key() = default;
};

} // namespace oct::detail


// -------------- Definitions ------------------

template<typename T, size_t Dim>
class BlockTree{
public:
    using Children = std::array<BlockTree, (1 << Dim)>;

    BlockTree() = default;

    BlockTree(const BlockTree&) = delete;
    BlockTree(BlockTree&& other) = delete;
    BlockTree& operator=(const BlockTree&) = delete;
    BlockTree& operator=(BlockTree&& other) = delete;
    ~BlockTree() = default;
    
    uint32_t get_amr_lvl() const {
        return this->amr_lvl_;
    }
    
    const Children* get_children() const {
        return children.get();
    }

    Children* get_children() {
        return children.get();
    }

    const BlockTree* get_parent() const {
        return parent_;
    }

    bool is_leaf() const {
        return children == nullptr;
    }

    bool can_coarsen() const {
        return !is_leaf()
            && std::ranges::all_of(*children,
            [](const BlockTree& c){
                return c.is_leaf();
            });
    }

    Children* refine(){
        if (this->is_leaf()){
            this->children = this->make_children(std::make_index_sequence<(1 << Dim)>{});
            return this->children.get();
        } else {
            return nullptr;
        }
    }

    /// @brief If all children are leaves, burns them and the node is a leaf itself, returning true. Otherwise returns false
    bool coarsen() {
        if (this->can_coarsen()){
            this->wipe_subtree();
            return true;
        } else {
            return false;
        }
    }
    
    /// @brief Wipes the entire subtree unconditionally
    BlockTree& wipe_subtree(){
        this->children.reset();
        return *this;
    }
    
    /**
     * @brief Pre-order DFS over this block and all its descendants.
     * 
     * @param func func(const BlockTree&) -> bool: return true to continue, false to stop
     * @return true if every block was visited, false if func stopped the iteration
     */
    template<typename Func>
    bool for_each_block(Func&& func) const {
        bool proceed = func(*this);
        if (proceed && !this->is_leaf()){
            for (const BlockTree& node : *this->children){
                if (!node.for_each_block(func)){
                    return false;
                }
            }
        }
        return proceed;
    }

    /// @brief True if `block` is a strict descendant of this block (not the block itself)
    bool contains_child_block(const BlockTree& block) const {
        for (const BlockTree* p = block.get_parent(); p != nullptr; p = p->get_parent()){
            if (p == this){
                return true;
            }
        }
        return false;
    }

    /**
     * @brief Iterate over all leaves recursively using DFS.
     * 
     * @tparam Func Functor
     * @param func func(const BlockTree&), called for each leaf
     */
    template<typename Func>
    void for_each_leaf(Func&& func) const {
        if (this->is_leaf()){
            func(*this);
        } else {
            for (const BlockTree& node : *this->children){
                node.for_each_leaf(func);
            }
        }
    }
    
    /**
     * @brief Iterate over all leaves using BFS. Uses temporary buffer.
     * 
     * @tparam Func Functor
     * @param func func(const BlockTree&), called for each leaf
     */
    template<typename Func>
    void bfs_for_each_leaf(Func&& func) const {
        if (this->is_leaf()){
            func(*this);
            return;
        }
        // Initialize buffer
        std::vector<const BlockTree*> buffer;

        // Fill buffer with the first subtrees
        for (const BlockTree& child : *this->children){
            if (child.is_leaf()){
                func(child);
            } else {
                buffer.push_back(&child);
            }
        }
        
        // Iterate though all subtrees
        while (!buffer.empty()) {
            // pop and get the last element
            const BlockTree* node = buffer.back();
            buffer.pop_back();

            // append the tree's non-leaf children in the buffer
            for (const BlockTree& child : *node->children){
                if (child.is_leaf()){
                    func(child);
                } else {
                    buffer.push_back(&child);
                }
            }
        }
    }

    // The leaf containing `x`, normalized to [0, 1], or nullptr outside of it. A block contains its whole closed
    // box, faces included. A point on the face between two leaves is assigned to the upper one.
    BlockTree* find_leaf(const std::array<T, Dim>& x) {
        return const_cast<BlockTree*>(static_cast<const BlockTree*>(this)->find_leaf(x));
    }

    const BlockTree* find_leaf(std::array<T, Dim> x) const {
        if (!this->within_bounds(x)){
            return nullptr;
        }
        const BlockTree* node = this;
        while (!node->is_leaf()){
            size_t c = 0; // c = ic1 + 2*ic2 + 4*ic3 + ...
            // Exact, no roundoff: doubling only changes the exponent, and x - 1 is exact for x in [1, 2] (Sterbenz)
            for (size_t d = 0; d < Dim; ++d){
                x[d] *= 2;              // child-local units
                if (x[d] >= 1){         // upper half along d
                    c |= uint64_t{1} << d;
                    x[d] -= 1;
                }
            }
            node = &(*node->children)[c];
        }
        return node;
    }

    const BlockTree<T, Dim>* get_root() const {
        const BlockTree* root = this;
        while (root->get_parent()){
            root = root->get_parent();
        }
        return root;
    }

    // x normalized to [0, 1]
    bool within_bounds(const std::array<T, Dim>& x) const {
        for (size_t d = 0; d < Dim; ++d) {
            if (x[d] < 0 || x[d] > 1){
                return false;
            }
        }
        return true;
    }

    int32_t get_id() const {
        return this->id_;
    }

    template<typename Topo>
    void set_id(detail::Key<StaticBlockForest<T, Topo>>, int32_t new_id){
        this->id_ = new_id;
    }

private:

    // When a BlockTree is refined, it calls this constructor for each of its children
    BlockTree(const BlockTree* parent)
        : parent_(parent), amr_lvl_(parent->amr_lvl_ + 1) {}

    // Children are constructed in place (guaranteed copy elision), so no BlockTree is ever moved
    template<size_t... I>
    std::unique_ptr<Children> make_children(std::index_sequence<I...> /**/) const {
        return std::unique_ptr<Children>(
            new Children{ (static_cast<void>(I), BlockTree{this}) ... }
        );
    }

    // Both are null only for the root BlockTree
    const BlockTree* parent_ = nullptr; // points to the immediate parent
    
    std::unique_ptr<Children> children = nullptr; // 2^N children, initially null

    int32_t id_ = -1; // is non-negative only inside a static forest
    uint32_t amr_lvl_ = 0; // 0 means at the base level, no amr yet. 1 means 1 refinement level down
};



/// @brief class representing an rectangular array of base tree-leaves, where each is refinable
template<typename T, typename Topo>
class BlockForest{
public:
    static constexpr size_t Dim = Topo::Dim;
    static constexpr Topo topology{};

    // Every root block starts as a level-0 leaf
    BlockForest(
        std::array<T, Dim> xmin,
        std::array<T, Dim> xmax,
        std::array<uint32_t, Dim> mesh, // base resolution of the whole domain, e.g. 96 48 48
        std::array<uint32_t, Dim> meshblock // cells per block, e.g. 16 8 8
    ) : x_low_(xmin), x_high_(xmax), meshblock_(meshblock) {
        for (size_t d = 0; d < Dim; ++d){
            if (!(xmax[d] > xmin[d])){ // also rejects NaN
                throw std::invalid_argument("xmax must be greater than xmin in every direction");
            }
            if (mesh[d] == 0 || meshblock[d] == 0 || mesh[d] % meshblock[d] != 0){
                throw std::invalid_argument("The block size must divide the mesh evenly");
            }
            root_shape_[d] = mesh[d] / meshblock[d];
            length_[d] = xmax[d] - xmin[d];
            dx_root_[d] = length_[d] / mesh[d];
        }

        if (!topology.fits(root_shape_)){
            throw std::domain_error("The base blocks cannot fit properly in this topology");
        }

        // Allocate all base oct-trees
        roots_.resize(root_shape_.data(), Dim);
    }

    BlockForest(BlockForest&&) noexcept = default;
    BlockForest& operator=(BlockForest&&) noexcept = default;
    BlockForest(const BlockForest&) = delete;
    BlockForest& operator=(const BlockForest&) = delete;
    ~BlockForest() = default;

    /**
     * @brief Iterate over all leaves recursively using DFS.
     * 
     * @tparam Func Functor
     * @param func func(const BlockTree&), called for each leaf
     */
    template<typename Func>
    void for_each_leaf(Func&& func) const {
        for (const BlockTree<T, Dim>& root_tree : this->roots()){
            root_tree.for_each_leaf(func);
        }
    }

    /**
     * @brief Iterate over all leaves using BFS. Uses temporary buffer.
     * 
     * @tparam Func Functor
     * @param func func(const BlockTree<T>&), called for each leaf
     */
    template<typename Func>
    void bfs_for_each_leaf(Func&& func) const {
        for (const BlockTree<T, Dim>& root_tree : this->roots()){
            root_tree.bfs_for_each_leaf(func);
        }
    }
    
    /*
    The leaf containing `x` (code coordinates), or nullptr outside the closed domain [x_low, x_high].
    A leaf contains its whole closed box. A point on the face between two leaves is assigned to the upper one, and
    a point on the domain's upper face, which has no block above it, to the last one.
    Purely geometric: it knows nothing of periodicity or any other boundary condition, so the leaf
    always contains the `x` that was given (up to roundoff, as the interior faces are computed).
    */
    const BlockTree<T, Dim>* find_leaf(std::array<T, Dim> x) const {
        std::array<size_t, Dim> block_idx{}; // root block containing x
        std::array<T, Dim> local{}; // x within that root block, normalized to [0, 1]
        for (size_t d = 0; d < Dim; ++d){
            // if nan/inf or outside the domain, return nullptr
            if (!std::isfinite(x[d]) || x[d] < x_low_[d] || x[d] > x_high_[d]){
                return nullptr;
            }

            const size_t nb = roots_.shape(d);
            // In root block widths. At x_high or just below it, it may round slightly above nb
            const T q = std::min(static_cast<T>(nb) * (x[d] - x_low_[d]) / length_[d], static_cast<T>(nb));
            block_idx[d] = std::min<size_t>(static_cast<size_t>(q), nb - 1); // if q == nb, the last block (local[d] = 1)
            /*
            The following subtraction adds no rounding error.
            By the Sterbenz lemma, if x and y are within a factor of 2 of each other,
            their subtraction gives an exact result.
            Since block_idx[d] <= q <= block_idx[d] + 1, that holds except
            for block_idx[d] == 0, in which case the subtraction is trivial
            so still exact.
            */
            local[d] = q - static_cast<T>(block_idx[d]);
        }
        const BlockTree<T, Dim>* tree = &roots_.getElem(block_idx.data());
        return tree->find_leaf(local);
    }

    BlockTree<T, Dim>* find_leaf(const std::array<T, Dim>& x) {
        return const_cast<BlockTree<T, Dim>*>(static_cast<const BlockForest*>(this)->find_leaf(x));
    }

    std::array<uint32_t, Dim> meshblock() const {
        return this->meshblock_;
    }

    std::array<T, Dim> xmin() const {
        return x_low_;
    }

    std::array<T, Dim> xmax() const {
        return x_high_;
    }

    std::array<T, Dim> dx(uint32_t amr_lvl) const {
        std::array<T, Dim> res;
        for (size_t d = 0; d < Dim; ++d){
            res[d] = this->cell_size(d, amr_lvl);
        }
        return res;
    }

    // Non-resizable views of the root blocks, in storage order (first index fastest)
    FViewND<const BlockTree<T, Dim>, Dim> roots() const {
        return this->roots_.view();
    }

    FViewND<BlockTree<T, Dim>, Dim> roots() {
        return this->roots_.view();
    }

    T cell_size(size_t d, uint32_t amr_level) const {
        assert((d < Dim) && "dimension out of bounds");
        return dx_root_[d] / (uint64_t{1} << amr_level);
    }

    std::array<size_t, Dim> root_blocks() const {
        return root_shape_;
    }

private:
    std::array<T, Dim> x_low_{};
    std::array<T, Dim> x_high_{};
    std::array<T, Dim> length_{}; // caches x_high_ - x_low_
    std::array<T, Dim> dx_root_{}; // derived
    std::array<uint32_t, Dim> meshblock_{}; // e.g. 16 8 8
    std::array<size_t, Dim> root_shape_{}; // cached from roots_
    FArrayND<BlockTree<T, Dim>, Dim> roots_{};

protected:
    // TODO: add boundary conditions
};

/**
 * @brief Const-only interface of an BlockForest
 * @note Thread-safe
 */
template<typename T, typename Topo>
class StaticBlockForest : private BlockForest<T, Topo>{
    using Base = BlockForest<T, Topo>;
    static constexpr detail::Key<StaticBlockForest<T, Topo>> private_key{};
public:
    static constexpr size_t Dim = Base::Dim;
    static constexpr const Topo& topology = Base::topology;
    
    StaticBlockForest(BlockForest<T, Topo>&& forest) : Base(std::move(forest)) {
        int32_t id = 0;

        // Depth-first, carrying each block's integer index (at its own level) down the tree, so that every leaf
        // gets its id in the same order as for_each_leaf: roots in storage order, then children 0, 1, ...
        // The corner is computed once per leaf from the index, x_low + idx * meshblock * dx(lvl), with a single
        // rounding, rather than accumulated level by level.
        const std::array<T, Dim> x_low = this->xmin();
        const std::array<uint32_t, Dim> mb = this->meshblock();
        auto iter = [&](const auto& self, BlockTree<T, Dim>& block, const std::array<uint64_t, Dim>& idx) -> void {
            if (block.is_leaf()){
                block.set_id(private_key, id++);

                std::array<T, Dim> x_min{};
                for (size_t d = 0; d < Dim; ++d){
                    x_min[d] = x_low[d] + static_cast<T>(idx[d] * mb[d]) * this->cell_size(d, block.get_amr_lvl());
                }
                leaf_array_.push_back(&block);
                xmin_.push_back(x_min); // xmin_[id] belongs to the leaf with that id
                max_amr_lvl_ = std::max<uint32_t>(max_amr_lvl_, block.get_amr_lvl());
            } else {
                auto& children = *block.get_children();
                for (size_t c = 0; c < children.size(); ++c){ // c = ic1 + 2*ic2 + 4*ic3 + ...
                    std::array<uint64_t, Dim> child_idx{};
                    for (size_t d = 0; d < Dim; ++d){
                        child_idx[d] = 2 * idx[d] + ((c >> d) & 1U); // one level down, lower or upper half along d
                    }
                    self(self, children[c], child_idx);
                }
            }
        };

        // Roots in storage order (Fortran: first index fastest), for any Dim
        FViewND<BlockTree<T, Dim>, Dim> block_view = Base::roots();

        for (size_t flat = 0; flat < this->roots().size(); ++flat){
            std::array<uint64_t, Dim> root_idx{};
            size_t rest = flat;
            for (size_t d = 0; d < Dim; ++d){
                const size_t n = block_view.shape(d);
                root_idx[d] = rest % n;
                rest /= n;
            }
            iter(iter, block_view[flat], root_idx);
        }
    }

    template<typename Func>
    void for_each_leaf(Func&& func) const {
        Base::for_each_leaf(std::forward<Func>(func));
    }

    template<typename Func>
    void bfs_for_each_leaf(Func&& func) const {
        Base::bfs_for_each_leaf(std::forward<Func>(func));
    }
    
    const BlockTree<T, Dim>*    find_leaf(const std::array<T, Dim> x) const { return Base::find_leaf(x);}
    std::array<uint32_t, Dim>   meshblock() const { return Base::meshblock();}
    std::array<T, Dim>          xmin() const {return Base::xmin();}
    std::array<T, Dim>          xmax() const { return Base::xmax();}
    std::array<T, Dim>          dx(uint32_t amr_lvl) const { return Base::dx(amr_lvl);}
    FViewND<const BlockTree<T, Dim>, Dim>     roots() const {return Base::roots();}
    T                           cell_size(size_t d, uint32_t amr_level) const {return Base::cell_size(d, amr_level);}

    uint32_t max_amr_lvl() const {
        return this->max_amr_lvl_;
    }

    size_t leaf_count() const {
        return leaf_array_.size();
    }

    // Lower corner of a leaf of this forest, in code coordinates
    const std::array<T, Dim>& leaf_xmin(const int32_t leaf_id) const {
        assert(leaf_id >= 0 && static_cast<size_t>(leaf_id) < xmin_.size() && "not a leaf of this forest");
        return xmin_[leaf_id];
    }

    // The leaf with id `leaf_id`
    const BlockTree<T, Dim>& leaf(const int32_t leaf_id) const {
        assert(leaf_id >= 0 && static_cast<size_t>(leaf_id) < leaf_array_.size() && "not a leaf of this forest");
        return *leaf_array_[leaf_id];
    }

    /// @brief Points per direction in a block for `index_type`, e.g. meshblock + 1 along a face normal
    std::array<size_t, Dim> npoints(const IndexType<Dim>& index_type) const {
        const std::array<uint32_t, Dim> mb = this->meshblock();
        std::array<size_t, Dim> res{};
        for (size_t d = 0; d < Dim; ++d){
            res[d] = static_cast<size_t>(mb[d]) + index_type[d];
        }
        return res;
    }

    /// @brief Code coordinates of point `idx` of `index_type` in the leaf with id `leaf_id`
    std::array<T, Dim> coords(const std::array<size_t, Dim>& idx, const int32_t leaf_id, const IndexType<Dim>& index_type) const {
        return impl_coords(index_type, this->leaf_xmin(leaf_id), this->dx(this->leaf(leaf_id).get_amr_lvl()), idx);
    }

    /// @brief f(i0, i1, ..., {coords}, {dx}) over every point of `index_type` in the leaf with id `leaf_id`
    /// (meshblock + index_type per direction), the first index changing fastest
    template<typename F>
    void for_ijk_coords(F&& f, const int32_t leaf_id, const IndexType<Dim>& index_type) const {
        const std::array<T, Dim>& x_min = this->leaf_xmin(leaf_id);
        const std::array<T, Dim> dx = this->dx(this->leaf(leaf_id).get_amr_lvl());
        ndspan::for_each<ndspan::Fastest::Left>([&](const auto... idx){
            const std::array<T, Dim> x = impl_coords(index_type, x_min, dx, {idx...});
            f(idx..., x, dx);
        }, this->npoints(index_type));
    }

    /// @brief f(i0, i1, ...) over every point of `index_type` in a block (meshblock + index_type per direction),
    /// the first index changing fastest
    template<typename F>
    void for_ijk(F&& f, const IndexType<Dim>& index_type) const {
        ndspan::for_each<ndspan::Fastest::Left>([&](const auto... idx){
            f(idx...);
        }, this->npoints(index_type));
    }

private:

    static std::array<T, Dim> impl_coords(const IndexType<Dim>& index_type, const std::array<T, Dim>& x_min, const std::array<T, Dim>& dx, const std::array<size_t, Dim>& idx) {
        std::array<T, Dim> out;
        for (size_t d = 0; d < Dim; ++d){
            // cell-centred along d: half a cell in from the corner; face-centred: on the face
            out[d] = x_min[d] + static_cast<T>(1 - index_type[d]) * dx[d] / 2 + static_cast<T>(idx[d]) * dx[d];
        }
        return out;
    }

    // Always valid and unchanged array as the StaticBlockForest stays static until it is deleted
    std::vector<const BlockTree<T, Dim>*> leaf_array_;
    std::vector<std::array<T, Dim>> xmin_; // indexed by leaf id
    uint32_t max_amr_lvl_ = 0;
};


} // namespace oct