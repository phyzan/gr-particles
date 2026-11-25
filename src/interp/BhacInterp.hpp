#pragma once


#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <fstream>
#include <ios>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include "em_interp.hpp"
#include "interp/Octree.hpp"
#include "utils.hpp"
#include <pusher/odesys.hpp>
#include <diffeo/diffeo.hpp>



namespace oct::bhac{

using namespace geom;

namespace detail{

static_assert(std::endian::native == std::endian::little && sizeof(int) == 4,
              "BHAC .dat files are read as little-endian with 4-byte integers");

template<typename T>
void read_raw(std::istream& file, T* dst, size_t n){
    file.read(reinterpret_cast<char*>(dst), static_cast<std::streamsize>(n * sizeof(T)));
}

template<typename T>
T read_raw(std::istream& file){
    T value{};
    read_raw(file, &value, 1);
    return value;
}

/*
The barycenter of a cell in code coordinates, as BHAC computes it (fillgeo_covariant in mod_metric.t):

    xbar^d = ∫ x^d sqrt(gamma) d^3x / ∫ sqrt(gamma) d^3x

over the cell [center - dx/2, center + dx/2], with Simpson's rule in each direction (weights 1, 4, 1
at the lower face, the center and the upper face). BHAC evaluates the metric of a cell at xbar,
so the cell-centered data must be paired with the metric there, not at the cell center.
*/
template<typename SqrtGamma>
std::array<double, 3> barycenter(const std::array<double, 3>& center, const std::array<double, 3>& dx, SqrtGamma&& sqrt_gamma){
    constexpr std::array<double, 3> simpson{1, 4, 1};
    std::array<double, 3> moment{};
    double volume = 0;
    for (int c = 0; c < 3; ++c){
        for (int b = 0; b < 3; ++b){
            for (int a = 0; a < 3; ++a){
                const std::array<int, 3> q{a, b, c}; // 0, 1, 2 -> lower face, center, upper face
                std::array<double, 3> x;
                double weight = 1;
                for (int d = 0; d < 3; ++d){
                    x[d] = center[d] + (q[d] - 1) * dx[d] / 2;
                    weight *= simpson[q[d]];
                }
                const double dv = weight * sqrt_gamma(x);
                volume += dv;
                for (int d = 0; d < 3; ++d){
                    moment[d] += dv * x[d];
                }
            }
        }
    }
    for (int d = 0; d < 3; ++d){
        moment[d] /= volume; // the common factor dx1 dx2 dx3 / 6^3 cancels
    }
    return moment;
}

} // namespace detail

/// NOT thread-safe due to the mutable members
class DatFileReader{
public:

    // eqpar indices (0-based) of BHAC's gamma_, m_ and a_, for rmhd built without GLM, EPSINF and ELECTRONS
    static constexpr int gamma_idx = 0;
    static constexpr int m_idx = 2;
    static constexpr int a_idx = 3;

    DatFileReader(std::string datfile, std::string wnames, const std::array<int, 3> base_mesh, const double s_min, const double s_max) : filename_(std::move(datfile)), file_(filename_, std::ios::binary | std::ios::ate){
        if (!filename_.ends_with(".dat")){
            throw std::runtime_error("Expected .dat file from BHAC output");
        }

        std::ifstream& file = file_;
        datfile = filename_;
        if (!file){
            throw std::runtime_error("Cannot open " + datfile);
        }
        read_wnames(this->wnames_, std::move(wnames));
        const auto file_size = static_cast<size_t>(file.tellg());

        file.seekg(-40, std::ios::end);
        
        const auto [nleafs, levmax, ndim, ndir, nw, nws, npar, it] = detail::read_raw<std::array<int, 8>>(file);
        this->time_ = detail::read_raw<double>(file);
        this->nw_ = nw;
        this->nws_ = nws;
        this->npar_ = npar;
        if (!file || ndim != 3 || ndir != 3 || nleafs < 1 || levmax < 1 || nw < 1 || (nws != 0 && nws != 3) || npar < 0){ // nws = 3 with staggered B
            throw std::runtime_error(datfile + " is not a valid 3D BHAC snapshot");
        }
        if (std::cmp_not_equal(nw, wnames_.size())){
            throw std::runtime_error(datfile + " has nw = " + std::to_string(nw) + ", but wnames lists " + std::to_string(wnames_.size()) + " names");
        }

        const size_t trailer = 40 + 4 * 3 + 8 * static_cast<size_t>(npar);
        if (file_size < trailer){
            throw std::runtime_error(datfile + " is truncated");
        }
        file.seekg(-static_cast<std::streamoff>(trailer), std::ios::end);
        auto meshblock = detail::read_raw<std::array<int, 3>>(file);

        // eqpar = [physics parameters (neqpar) | the run's own (nspecialpar)]. Without GLM, EPSINF and
        // ELECTRONS, BHAC's rmhd physics has gamma_=1, adiab_=2, m_=3, a_=4. Other builds shift m_ and a_.
        this->eqpar_.resize(static_cast<size_t>(npar));
        detail::read_raw(file, eqpar_.data(), eqpar_.size());
        if (!file || npar <= a_idx || eqpar_[m_idx] != 1.0 || !(std::abs(eqpar_[a_idx]) <= 1.0)){
            throw std::runtime_error(datfile + ": expected eqpar(m_) = 1 and |eqpar(a_)| <= 1 at m_ = " + std::to_string(m_idx + 1)
                                     + ", a_ = " + std::to_string(a_idx + 1) + ". Was BHAC built with GLM, EPSINF or ELECTRONS?");
        }
        if (!(eqpar_[gamma_idx] > 1.0)){
            throw std::runtime_error(datfile + ": expected an adiabatic index eqpar(gamma_) > 1, got " + std::to_string(eqpar_[gamma_idx]));
        }

        // ---------- the file size must match the header exactly ----------
        this->ncells_ = static_cast<size_t>(meshblock[0]) * meshblock[1] * meshblock[2];
        this->nfaces_ = static_cast<size_t>(meshblock[0] + 1) * (meshblock[1] + 1) * (meshblock[2] + 1);
        const size_t data_bytes = 8 * (ncells_ * nw + nfaces_ * nws) * nleafs;
        if (file_size < data_bytes + trailer || (file_size - data_bytes - trailer) % 4 != 0){
            throw std::runtime_error("Size of " + datfile + " does not match its header (corrupted or truncated?)");
        }
        const size_t nnodes = (file_size - data_bytes - trailer) / 4;

        std::vector<int> is_leaf(nnodes);
        file.seekg(static_cast<std::streamoff>(data_bytes));
        detail::read_raw(file, is_leaf.data(), nnodes);

        const std::array<double, 3> x_low = {s_min, 0, 0};
        const std::array<double, 3> x_high = {s_max, std::numbers::pi, 2*std::numbers::pi};

        // Allocating a grid in the dat reader is requires so that the leaf count is known, to properly iterate over the raw bytes of the file
        this->grid_ = std::make_shared<Grid>(base_mesh, meshblock, x_low, x_high, is_leaf, nnodes, nleafs, levmax);
        this->leaf_count_ = static_cast<int>(this->grid()->leaves().size());


        // ------------ Read the .dat, one block at a time ------------
        // Each leaf block is stored as [cells (nx, nw)][faces (nx+1, nws)], so the blocks' cells are not
        // contiguous in the file, and every read below seeks to its own offset. The cells of a block are
        // read into w(i, j, k, var), with var in file order, from which the stored fields are taken or derived.
        const auto cell_bytes = static_cast<std::streamoff>(8 * ncells_ * nw_);
        const auto face_bytes = static_cast<std::streamoff>(8 * nfaces_); // one staggered component
        this->block_bytes_ = cell_bytes + nws_ * face_bytes;
        buffer.resize(nfaces_); // max(ncells, nfaces), to fit any field it encounteres from a single leaf
    }

    static std::vector<std::string>& read_wnames(std::vector<std::string>& out, std::string wnames){
        std::istringstream list(std::move(wnames));
        for (std::string name; list >> name;){
            out.push_back(name);
        }
        return out;
    }

    const std::shared_ptr<Grid>& grid() const {
        return grid_;
    }

    double time() const {
        return time_;
    }

    /// @brief The spin alpha = eqpar(a_), in units of M = eqpar(m_) = 1
    double spin() const {
        return eqpar_[a_idx];
    }

    /// @brief The adiabatic index eqpar(gamma_)
    double adiabatic_index() const {
        return eqpar_[gamma_idx];
    }

    /// @brief The names of the cell-centered fields, in file order
    const std::vector<std::string>& wnames() const {
        return wnames_;
    }

    bool has_cell_centered(const std::string_view field) const {
        return std::ranges::find(wnames_, field) != wnames_.end();
    }

    bool has_staggered_bfield() const {
        return nws_ == 3;
    }

    /// @brief f(i, j, k, leaf) -> double&, for a specific cell-centered field
    template<typename Callable4D>
    void fill_cell_centered(Callable4D&& f, const std::string_view field) const {
        static_assert(std::is_invocable_r_v<double&, Callable4D&, int, int, int, int>,
                      "f(i, j, k, leaf) must be callable with ints, and return double&. A lambda needs an explicit -> double&");
        const int q = this->cell_centered_idx(field);
        const std::array<int, 3> mb = this->grid()->meshblock();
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

    /// @brief f(i, j, k, leaf, s) -> double&, for all 3 components of the staggered magnetic field.
    /// Component s = 0, 1, 2 (bs^1, bs^2, bs^3) sits on the faces normal to direction s, so f is called with
    /// one more index along s than the cells
    template<typename Callable5D>
    void fill_staggered_bfield(Callable5D&& f) const {
        static_assert(std::is_invocable_r_v<double&, Callable5D&, int, int, int, int, int>,
                      "f(i, j, k, leaf, s) must be callable with ints, and return double&. A lambda needs an explicit -> double&");
        if (nws_ != 3){
            throw std::runtime_error(filename_ + " has no staggered magnetic field");
        }
        const std::array<int, 3> mb = this->grid()->meshblock();
        for (int l = 0; l < leaf_count_; ++l){
            for (int s = 0; s < 3; ++s){
                std::array<int, 3> tp{}; // Zero-initialized
                tp[s] = 1;
                // The faces of a leaf come after all of its cell-centred fields
                const std::streamoff offset = l * block_bytes_ + 8 * static_cast<std::streamoff>(ncells_) * nw_
                                            + 8 * static_cast<std::streamoff>(nfaces_) * s;
                this->read_to_buffer(offset, nfaces_); // the whole component in this leaf: nfaces_ doubles
                // BHAC pads each face array to (nx+1)^3, with an unused index 0 in its cell-centred
                // directions (cell c is stored at c + 1), so only the used part is copied.
                FView3D<double> values(buffer.data(), mb[0] + 1, mb[1] + 1, mb[2] + 1);
                for_each<Fastest::Left>(
                    [&](const int i, const int j, const int k){
                        f(i, j, k, l, s) = values(i + 1 - tp[0], j + 1 - tp[1], k + 1 - tp[2]);
                    },
                mb[0] + tp[0], mb[1] + tp[1], mb[2] + tp[2]);
            }
        }
    }

    // The index of `name` among the .dat's cell-centred fields
    int cell_centered_idx(const std::string_view field) const {
        const auto it = std::ranges::find(wnames_, field);
        if (it == wnames_.end()){
            throw std::runtime_error(filename_ + " has no field '" + std::string(field) + "' (wnames provided)");
        }
        return static_cast<int>(it - wnames_.begin());
    }

private:

    // Reads n doubles, starting at byte `offset` of the file, into the buffer
    void read_to_buffer(const std::streamoff offset, const size_t n) const {
        file_.clear(); // a previous failed read must not make this one fail too
        file_.seekg(offset);
        detail::read_raw(file_, buffer.data(), n);
        if (!file_){
            throw std::runtime_error("Failed reading " + filename_);
        }
    }

    bool has_correct_shape(const FView3D<double>& view) const {
        const std::array<int, 3> mb = this->grid()->meshblock();
        for (int d = 0; d < 3; ++d){
            if (std::cmp_not_equal(mb[d], view.shape(d))){
                return false;
            }
        }
        return true;
    }

    std::string filename_;
    mutable std::ifstream file_;
    mutable std::vector<double> buffer;
    std::vector<std::string> wnames_;
    std::vector<double> eqpar_;
    std::shared_ptr<Grid> grid_;
    std::streamoff block_bytes_;
    size_t ncells_, nfaces_;
    double time_;
    int nw_, nws_, npar_, leaf_count_;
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
*/
template<MHD Physics>
class BhacGridLoader : public EMInterpolator<Physics, adm::KerrMKS3D<double>>{
public:
    using Base = EMInterpolator<Physics, adm::KerrMKS3D<double>>;

    BhacGridLoader(const std::string& datfile, const std::string& wnames, const std::array<int, 3> base_mesh, const double smin, const double smax, const double mks_h, const double mks_r0, const bool em_fields_only)
        : Base(), mks_h_(mks_h), mks_r0_(mks_r0) {

        if (!(std::abs(mks_h) < 1)){
            throw std::domain_error("The MKS parameter h must satisfy |h| < 1");
        }
        const DatFileReader reader(datfile, wnames, base_mesh, smin, smax);
        if (reader.has_cell_centered("e1") != (Physics == MHD::Resistive)){
            throw std::runtime_error(datfile + (Physics == MHD::Resistive ? " has no electric field, it is not a resistive run"
                                                                          : " has an electric field, it is a resistive run"));
        }
        this->grid_ = reader.grid();
        this->time_ = reader.time();

        // Initialize the metric
        this->metric_.alpha = reader.spin();
        this->metric_.h = mks_h;
        this->metric_.r0 = mks_r0;

        // ---------------- Register the fields ----------------
        std::vector<std::string> extra; // .dat fields that are stored as they are
        if (!em_fields_only){
            for (const std::string& name : reader.wnames()){
                if (!is_em_field(name)){ // B and E have already been added
                    this->add_field(stored_name(name), {0, 0, 0});
                    extra.push_back(name);
                }
            }
            for (const char* prim : {"lfac", "rho", "p"}){
                if (!reader.has_cell_centered(prim)){
                    this->add_field(prim, {0, 0, 0});
                }
            }
            for (int s = 0; s < 3 && reader.has_staggered_bfield(); ++s){
                this->add_field(staggered_name(s), face_topology(s));
            }
        }
        this->allocate_data();

        // ---------------- Read the fields --------------------
        for (const char* name : {"b1", "b2", "b3"}){
            this->load(reader, name, stored_name(name));
        }
        if constexpr (Physics == MHD::Resistive){
            for (const char* name : {"e1", "e2", "e3"}){
                this->load(reader, name, stored_name(name)); // E^i, until fill_velocity lowers it
            }
        }
        for (const std::string& name : extra){
            this->load(reader, name, stored_name(name));
        }
        if (!em_fields_only && reader.has_staggered_bfield()){
            this->load_staggered_bfield(reader);
        }

        // ---------------- Derive the rest --------------------
        const std::array<int, 3> mb = this->grid()->meshblock();
        FArray4D<double> xi(mb[0], mb[1], mb[2], this->grid()->leaves().size());
        reader.fill_cell_centered([&](const int i, const int j, const int k, const int l) -> double& {
            return xi(i, j, k, l);
        }, "xi");

        this->load(reader, "s1", "v^1"); // S_i, until fill_velocity converts it
        this->load(reader, "s2", "v^2");
        this->load(reader, "s3", "v^3");
        this->fill_velocity(xi);
        if (!em_fields_only){
            this->fill_primitives(reader, xi);
        }
    }

    double time() const {
        return time_;
    }

    /// @brief The spin alpha, in units of M = 1
    double spin() const {
        return this->metric().alpha;
    }

    double mks_h() const {
        return mks_h_;
    }

    double mks_r0() const {
        return mks_r0_;
    }

private:

    static bool is_em_field(const std::string& name){
        return name.size() == 2 && (name[0] == 'b' || name[0] == 'e') && name[1] >= '1' && name[1] <= '3';
    }

    // The .dat's names, with the vector components renamed by the position of their index
    static std::string stored_name(const std::string& name){
        static const std::unordered_map<std::string, std::string> renamed{
            {"s1", "s_1"}, {"s2", "s_2"}, {"s3", "s_3"},
            {"b1", "b^1"}, {"b2", "b^2"}, {"b3", "b^3"},
            {"e1", "e_1"}, {"e2", "e_2"}, {"e3", "e_3"},
        };
        const auto it = renamed.find(name);
        return it == renamed.end() ? name : it->second;
    }

    static std::string staggered_name(const int s){
        return "bs^" + std::to_string(s + 1);
    }

    // bs^(s+1) sits on the faces normal to direction s
    static IndexType face_topology(const int s){
        IndexType topology{0, 0, 0};
        topology[s] = 1;
        return topology;
    }

    int cell_var_idx(const std::string& stored) const {
        return this->find_group({0, 0, 0})->var_idx(stored);
    }

    // Reads the .dat's cell-centered field `name` into the stored field `stored`
    void load(const DatFileReader& reader, const std::string& name, const std::string& stored){
        FView5D<double> values = this->values({0, 0, 0});
        const int q = this->cell_var_idx(stored);
        reader.fill_cell_centered(
            [&](const int i, const int j, const int k, const int l) -> double& {
                return values(i, j, k, q, l);
            },
        name);
    }

    void load_staggered_bfield(const DatFileReader& reader){
        std::array<FView5D<double>, 3> values{this->values(face_topology(0)), this->values(face_topology(1)), this->values(face_topology(2))};
        std::array<int, 3> q;
        for (int s = 0; s < 3; ++s){
            q[s] = this->find_group(face_topology(s))->var_idx(staggered_name(s));
        }
        reader.fill_staggered_bfield([&](const int i, const int j, const int k, const int l, const int s) -> double& {
            return values[s](i, j, k, q[s], l);
        });
    }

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
    void fill_velocity(const FArray4D<double>& xi_all){
        // Not i, j, k: inside the cell loop below those are the int cell indices, and a tensor
        // called with ints is plain (bounds-checked) element access, not an einsum.
        constexpr Idx<0> ii; constexpr Idx<1> jj; constexpr Idx<2> kk;

        const auto sqrt_gamma = [this](const std::array<double, 3>& x){
            return this->metric().sqrt_gdet(Coordinates<MKS3D, double>{x});
        };
        constexpr size_t b_idx = Base::B_FIELD_IDX();
        constexpr size_t v_idx = Base::V_FIELD_IDX();

        FView5D<double> values = this->values({0, 0, 0});
        MetricTensor<double, MKS3D> gcov;
        InverseMetricTensor<double, MKS3D> gcont;
        const int leaf_count = static_cast<int>(this->grid()->leaves().size());
        for (int l = 0; l < leaf_count; ++l){
            this->grid()->for_ijk_coords([&](const int i, const int j, const int k, const std::array<double, 3>& center, const std::array<double, 3>& dx){
                const Coordinates<MKS3D, double> x{detail::barycenter(center, dx, sqrt_gamma)};
                this->metric().fill_gcov(gcov, x);
                gcov.get_inverse(gcont);

                Vector<double, 3> b, v;
                CoVector<double, 3> s;
                for (size_t d = 0; d < 3; ++d){
                    b(d) = values(i, j, k, b_idx + d, l);
                    s(d) = values(i, j, k, v_idx + d, l);
                }
                const double xi = xi_all(i, j, k, l);

                if constexpr (Physics == MHD::Resistive){
                    constexpr size_t e_idx = Base::E_FIELD_IDX();
                    const double sqrt_g = this->metric().sqrt_gdet(x);
                    Vector<double, 3> e; // E^i
                    for (size_t d = 0; d < 3; ++d){
                        e(d) = values(i, j, k, e_idx + d, l);
                    }
                    CoVector<double, 3> co_e, e_x_b; // E_i, (E cross B)_i
                    co_e(ii) = gcov(ii, jj) * e(jj);
                    e_x_b(ii) = sqrt_g * Base::epsilon(ii, jj, kk) * e(jj) * b(kk);
                    v(ii) = gcont(ii, jj) * (1/xi) * (s(jj) - e_x_b(jj));
                    for (size_t d = 0; d < 3; ++d){
                        values(i, j, k, e_idx + d, l) = co_e(d);
                    }
                } else {
                    const double sb = s(ii) * b(ii); // s_i * b^i
                    const double bsq = gcov(ii, jj) * b(ii) * b(jj);
                    Vector<double, 3> s_up;
                    s_up(ii) = gcont(ii, jj) * s(jj);
                    v(ii) = (1/(xi + bsq)) * (s_up(ii) + sb/xi * b(ii));
                }
                for (size_t d = 0; d < 3; ++d){
                    values(i, j, k, v_idx + d, l) = v(d);
                }
            }, this->grid()->leaves()[l], {0, 0, 0});
        }
    }

    /*
    Fills those of lfac, rho and p that the .dat does not have, from D = Γρ, Γ = lfac and ξ = Γ²ρh.
    Without lfac in the .dat, Γ = 1/sqrt(1 - γ_ij v^i v^j).

    Ideal gas (BHAC's GAMMA equation of state, h = 1 + γ/(γ-1) p/ρ), as in BHAC's Pressure routine:

        ρ = D / Γ,   p = (ξ/Γ² - ρ) (γ - 1)/γ,     both clamped at 0
    */
    void fill_primitives(const DatFileReader& reader, const FArray4D<double>& xi_all){
        const double gm1_over_g = (reader.adiabatic_index() - 1) / reader.adiabatic_index();
        const bool has_lfac = reader.has_cell_centered("lfac");
        const bool has_rho = reader.has_cell_centered("rho");
        const bool has_p = reader.has_cell_centered("p");
        const int d_idx = this->cell_var_idx("d");
        const int lfac_idx = this->cell_var_idx("lfac");
        const int rho_idx = this->cell_var_idx("rho");
        const int p_idx = this->cell_var_idx("p");
        constexpr size_t v_idx = Base::V_FIELD_IDX();
        constexpr Idx<0> ii; constexpr Idx<1> jj;

        const auto sqrt_gamma = [this](const std::array<double, 3>& x){
            return this->metric().sqrt_gdet(Coordinates<MKS3D, double>{x});
        };
        FView5D<double> values = this->values({0, 0, 0});
        const int leaf_count = static_cast<int>(this->grid()->leaves().size());
        for (int l = 0; l < leaf_count; ++l){
            this->grid()->for_ijk_coords([&](const int i, const int j, const int k, const std::array<double, 3>& center, const std::array<double, 3>& dx){
                if (!has_lfac){
                    MetricTensor<double, MKS3D> gcov;
                    this->metric().fill_gcov(gcov, Coordinates<MKS3D, double>{detail::barycenter(center, dx, sqrt_gamma)});
                    Vector<double, 3> v;
                    for (size_t d = 0; d < 3; ++d){
                        v(d) = values(i, j, k, v_idx + d, l);
                    }
                    const double vsq = gcov(ii, jj) * v(ii) * v(jj);
                    values(i, j, k, lfac_idx, l) = 1/std::sqrt(1 - vsq);
                }
                // Clamped at 0: in cold gas ξ/Γ² ≈ ρ, and the subtraction can round to slightly below 0.
                // std::max keeps a NaN, so a bad cell is not hidden.
                const double lfac = values(i, j, k, lfac_idx, l);
                if (!has_rho){
                    values(i, j, k, rho_idx, l) = std::max(values(i, j, k, d_idx, l) / lfac, 0.0);
                }
                if (!has_p){
                    const double rho = values(i, j, k, rho_idx, l);
                    values(i, j, k, p_idx, l) = std::max((xi_all(i, j, k, l) / (lfac * lfac) - rho) * gm1_over_g, 0.0);
                }
            }, this->grid()->leaves()[l], {0, 0, 0});
        }
    }

    double time_; // simulation time of the snapshot
    double mks_h_;  // BHAC's coordpar(h_)
    double mks_r0_; // BHAC's coordpar(R0_)
};

} // namespace oct::bhac

// TODO Optimize cache locality, maybe by rearranging the order
// that data is stored in a topological group.
// Maybe (i, j, k, var, block) -> (var, i, j, k, block)
