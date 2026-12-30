#pragma once


#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <ios>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <diffeo/diffeo.hpp>

#include "em_interp.hpp"
#include "interpolator.hpp"



/// NOT thread-safe due to the mutable members
class DatFileReader{
public:

    // eqpar indices (0-based) of BHAC's gamma_, m_ and a_, for rmhd built without GLM, EPSINF and ELECTRONS
    static constexpr int gamma_idx = 0;
    static constexpr int m_idx = 2;
    static constexpr int a_idx = 3;

    DatFileReader(std::string datfile, std::string wnames, std::array<int, 3> base_mesh, Real s_min, Real s_max);
    
    const std::string& datfile() const;

    static std::vector<std::string>& read_wnames(std::vector<std::string>& out, std::string wnames);

    const std::shared_ptr<OctGrid>& grid() const;

    /// @brief BHAC's levmax: the number of refinement levels the run allows, the base level included (>= 1)
    int mx_nest() const;

    Real time() const;

    /// @brief The spin alpha = eqpar(a_), in units of M = eqpar(m_) = 1
    Real spin() const;

    /// @brief The adiabatic index eqpar(gamma_)
    Real adiabatic_index() const;

    /// @brief The names of the cell-centered fields, in file order
    const std::vector<std::string>& wnames() const;

    bool has_cell_centered(std::string_view field) const;

    bool has_staggered_bfield() const;

    /// @brief f(i, j, k, leaf) -> Real&, for a specific cell-centered field
    template<typename Callable4D>
    void fill_cell_centered(Callable4D&& f, std::string_view field) const;

    /// @brief f(i, j, k, leaf, s) -> Real&, for all 3 components of the staggered magnetic field.
    /// Component s = 0, 1, 2 (bs^1, bs^2, bs^3) sits on the faces normal to direction s, so f is called with
    /// one more index along s than the cells
    template<typename Callable5D>
    void fill_staggered_bfield(Callable5D&& f) const;

    // The index of `name` among the .dat's cell-centred fields
    int cell_centered_idx(std::string_view field) const;

private:

    // Reads n doubles, starting at byte `offset` of the file, into the buffer
    void read_to_buffer(std::streamoff offset, size_t n) const;

    bool has_correct_shape(const FView3D<Real>& view) const;

    std::string filename_;
    mutable std::ifstream file_;
    mutable std::vector<double> buffer; // double, not Real: raw bytes of the .dat file, which stores 8-byte doubles
    std::vector<std::string> wnames_;
    std::vector<double> eqpar_; // double, not Real: read raw from the .dat file
    std::shared_ptr<OctGrid> grid_;
    std::streamoff block_bytes_;
    size_t ncells_, nfaces_;
    Real time_;
    int nw_, nws_, npar_, leaf_count_, mx_nest_;
};


/*
Assumptions:

The given data are in Kerr spacetime, in MKS coordinates.
The phi and theta span their full range (0->2pi and 0->pi)
Resistive runs have e1 e2 e3 in the wnames, ideal ones do not

The stored fields are the ones of EMInterpolator: the contravariant magnetic field B^i, the fluid's v^i and,
in resistive runs, the covariant electric field E_i. Unless em_fields_only, they are followed by the rest of the
.dat's cell-centered fields, then lfac, rho, p, and the staggered magnetic field bs^i, if there is one.

v^i is the contravariant 3-velocity of the fluid, measured by the Eulerian observer.
It is tangent to the slice (v^0 = 0). BHAC's primitive u^i is Γ v^i, not v^i.

To get the full 4-vector u^mu in the same coordinates (e.g. MKS):

    u^mu = (Γ/lapse) * (1, lapse v^i - β^i)

with Γ = lfac, and the lapse and β^i at the point where the metric is evaluated.

The member functions are defined in BhacInterp.cpp, and explicitly instantiated there for both MHD values.
*/
template<MHD Physics>
class BhacInterp : public EMInterpolator<Physics, adm::KerrMKS3D<Real>>{
public:
    using Base = EMInterpolator<Physics, adm::KerrMKS3D<Real>>;

    BhacInterp(const DatFileReader& reader, Real mks_h, Real mks_r0, bool em_fields_only);

    Real time() const;

    /// @brief The spin alpha, in units of M = 1
    Real spin() const;

    Real r_bh() const;

    Real mks_h() const;

    Real mks_r0() const;

private:

    static bool is_em_field(const std::string& name);

    // The .dat's names, with the vector components renamed by the position of their index
    static std::string stored_name(const std::string& name);

    static std::string staggered_name(int s);

    // bs^(s+1) sits on the faces normal to direction s
    static IndexType face_index_type(int s);

    int cell_field_idx(const std::string& stored) const;

    // Reads the .dat's cell-centered field `name` into the stored field `stored`
    void load(const DatFileReader& reader, const std::string& name, const std::string& stored);

    void load_staggered_bfield(const DatFileReader& reader);

    /*
    Converts in place the S_i (covariant) that the v^i fields hold, to v^i, using B^i (contravariant) and
    ξ = Γ²ρh. In resistive runs, it also lowers the E^i that the E_i fields hold.
    BHAC stores none of them densitized by sqrt(γ). The metric is evaluated at the cell barycenter, as BHAC does.

    Ideal MHD (from Porth et al. 2017, with S_j = (ξ + B²) v_j - (v·B) B_j and S·B = ξ v·B):

        S·B = S_i B^i,   B² = γ_ij B^i B^j
        v^i = (γ^ij S_j + (S·B) B^i / ξ) / (ξ + B²)

    Resistive MHD (getvelocity in BHAC's rrmhd):

        v^i = γ^ij (S_j - sqrt(γ) [jkl] E^k B^l) / ξ,   E_i = γ_ij E^j
    */
    void fill_velocity(const FArray4D<Real>& xi_all);

    /*
    Fills those of lfac, rho and p that the .dat does not have, from D = Γρ, Γ = lfac and ξ = Γ²ρh.
    Without lfac in the .dat, Γ = 1/sqrt(1 - γ_ij v^i v^j).

    Ideal gas (BHAC's GAMMA equation of state, h = 1 + γ/(γ-1) p/ρ), as in BHAC's Pressure routine:

        ρ = D / Γ,   p = (ξ/Γ² - ρ) (γ - 1)/γ,     both clamped at 0
    */
    void fill_primitives(const DatFileReader& reader, const FArray4D<Real>& xi_all);

    Real time_; // simulation time of the snapshot
    Real mks_h_;  // BHAC's coordpar(h_)
    Real mks_r0_; // BHAC's coordpar(R0_)
    Real rh_; // the black hole radius, 1 + sqrt(1 - a*a)
};


extern template class BhacInterp<MHD::Ideal>;
extern template class BhacInterp<MHD::Resistive>;


// ============ Template definitions (they take arbitrary callables, so they stay in the header) ============

template<typename Callable4D>
void DatFileReader::fill_cell_centered(Callable4D&& f, const std::string_view field) const {
    static_assert(std::is_invocable_r_v<Real&, Callable4D&, int, int, int, int>,
                  "f(i, j, k, leaf) must be callable with ints, and return Real&. A lambda needs an explicit -> Real&");
    const int q = this->cell_centered_idx(field);
    const std::array<uint32_t, 3> mb = this->grid()->meshblock();
    for (int l = 0; l < leaf_count_; ++l){
        const std::streamoff offset = l * block_bytes_ + 8 * static_cast<std::streamoff>(ncells_) * q;
        this->read_to_buffer(offset, ncells_); // the whole field in this leaf: ncells_ doubles
        FView3D<double> values(buffer.data(), mb[0], mb[1], mb[2]);
        for_each<Fastest::Left>(
            [&](const int i, const int j, const int k){
                f(i, j, k, l) = values(i, j, k);
            },
        mb[0], mb[1], mb[2]);
    }
}

template<typename Callable5D>
void DatFileReader::fill_staggered_bfield(Callable5D&& f) const {
    static_assert(std::is_invocable_r_v<Real&, Callable5D&, int, int, int, int, int>,
                  "f(i, j, k, leaf, s) must be callable with ints, and return Real&. A lambda needs an explicit -> Real&");
    if (nws_ != 3){
        throw std::runtime_error(filename_ + " has no staggered magnetic field");
    }
    const std::array<uint32_t, 3> mb = this->grid()->meshblock();
    for (int l = 0; l < leaf_count_; ++l){
        for (int s = 0; s < 3; ++s){
            std::array<int, 3> index_type{}; // Zero-initialized
            index_type[s] = 1;
            // The faces of a leaf come after all of its cell-centred fields
            const std::streamoff offset = l * block_bytes_ + 8 * static_cast<std::streamoff>(ncells_) * nw_
                                        + 8 * static_cast<std::streamoff>(nfaces_) * s;
            this->read_to_buffer(offset, nfaces_); // the whole component in this leaf: nfaces_ doubles
            // BHAC pads each face array to (nx+1)^3, with an unused index 0 in its cell-centred
            // directions (cell c is stored at c + 1), so only the used part is copied.
            FView3D<double> values(buffer.data(), mb[0] + 1, mb[1] + 1, mb[2] + 1);
            for_each<Fastest::Left>(
                [&](const int i, const int j, const int k){
                    f(i, j, k, l, s) = values(i + 1 - index_type[0], j + 1 - index_type[1], k + 1 - index_type[2]);
                },
            mb[0] + index_type[0], mb[1] + index_type[1], mb[2] + index_type[2]);
        }
    }
}


// TODO Optimize cache locality, maybe by rearranging the order
// that data is stored in an index-type group.
// Maybe (i, j, k, var, block) -> (var, i, j, k, block)
