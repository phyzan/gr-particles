#pragma once


#include <cstddef>

#include <utils.hpp>

#include "fields.hpp"



using OctGrid = oct::StaticBlockForest<Real, 3>;

/**
 * @brief Allocates large 5D arrays as data(i, j, k, field, leaf), for each field of a common index type and a given number of leaves of an OctForest
 * @note Thread-safe
 */
class FieldGroup{
public:
    FieldGroup() = delete;
    FieldGroup(const FieldGroup&) = delete;
    FieldGroup& operator=(const FieldGroup&) = delete;
    FieldGroup(FieldGroup&&) = default;
    FieldGroup& operator=(FieldGroup&&) = default;
    ~FieldGroup() = default;

    FieldGroup(NameList fields, IndexType index_type, std::array<uint32_t, 3> meshblock, size_t leaf_count);

    // Valid for the lifetime of the group
    FView5D<const Real> values() const LIFETIMEBOUND;
    FView4D<const Real> values(size_t leaf) const LIFETIMEBOUND;

    const StringList&   names() const;
    IndexType           index_type() const;
    size_t              field_idx(std::string_view name) const;
    size_t              nvars() const;

    // ----------- MODIFIERS -----------
    FView5D<Real> values() LIFETIMEBOUND;
    FView4D<Real> values(size_t leaf) LIFETIMEBOUND;

private:
    NameList field_map_; // maps field names to their index (and reversely), where the index depends on the order the field name was appended.
    IndexType index_type_; // ID of the FieldGroup
    FArray5D<Real> values_{}; // values(i, j, k, var, leaf) = Real
};


/**
 * @brief Stores data for many fields of any index type along with their OctGrid
 * and interpolates efficiently on demand
 * @note Thread-safe, use with shared_ptr
 */
class OctreeInterp{
public:
    OctreeInterp() = delete;
    OctreeInterp(const OctreeInterp&) = delete;
    OctreeInterp& operator=(const OctreeInterp&) = delete;
    OctreeInterp(OctreeInterp&&) = default;
    OctreeInterp& operator=(OctreeInterp&&) = default;
    virtual ~OctreeInterp() = default;

    OctreeInterp(std::shared_ptr<OctGrid> grid, FieldPool field_pool) : grid_(std::move(grid)), field_pool_(std::move(field_pool)) {
        assert(grid_.get() != nullptr && "grid not initialized");

        const std::array<uint32_t, 3> mb = this->grid()->meshblock();
        const size_t leaf_count = this->grid()->leaf_count();

        field_pool_.per_index_type(
            [&](const IndexType& index_type, NameList field_map, const auto& /**/){
                // appending a new FieldGroup,
                // each one requiring large memory allocation
                data_.emplace_back(std::move(field_map), index_type, mb, leaf_count);
                FieldGroup& group = data_.back();
                group.values().fill(std::numeric_limits<Real>::quiet_NaN());
            }
        );
    }

    // Interpolates every field at `coords` (trilinear, in code coordinates) into `out`, ordered by global
    // field index. Returns false, leaving `out` untouched, if coords is outside the grid.
    bool interp_all(Real* out, std::array<Real, 3> coords) const;

    // The trilinear weights `out` and the stencil {lower, upper} per direction, of a point in the leaf with lower corner
    // `xmin`, `nx` cells and cell size `dx`. `coords` may be anywhere in the leaf's closed box, both faces included.
    static std::array<std::array<size_t, 2>, 3> fill_weight(std::array<Real, 8>& out, IndexType index_type, std::array<Real, 3> coords, std::array<uint32_t, 3> nx, std::array<Real, 3> xmin, std::array<Real, 3> dx);

    static Real interp_single(FView3D<const Real> values, const std::array<Real, 8>& weight, const std::array<std::array<size_t, 2>, 3>& cell);

    const std::shared_ptr<OctGrid>& grid() const {
        return this->grid_;
    }

    size_t nvars() const;

    const StringList& fields() const;

    size_t field_idx(std::string_view name) const;

    const FieldGroup* find_group(IndexType index_type) const;

    const std::vector<FieldGroup>& data() const;

    // ----------- MODIFIERS -----------

    // Non-owning, non-resizable, but mutable view of all the data in an index-type group
    // view(i, j, k, var, leaf), `i` changes fastest.
    // Valid for the lifetime of this object
    FView5D<Real> values(IndexType index_type) & LIFETIMEBOUND;
    FView4D<Real> values(IndexType index_type, size_t leaf) & LIFETIMEBOUND;

    FView5D<Real> values(IndexType index_type) && = delete; // The view would dangle at the end of the expression
    FView4D<Real> values(IndexType index_type, size_t leaf) && = delete;

private:
    std::shared_ptr<OctGrid> grid_;
    FieldPool field_pool_;
    // Main 3D data for each variable in every leaf
    std::vector<FieldGroup> data_; // For different IndexTypes

    const FieldGroup* try_find_group(IndexType index_type) const;

    FieldGroup* try_find_group(IndexType index_type);

    FieldGroup* find_mut_group(IndexType index_type);
};