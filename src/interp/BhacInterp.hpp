#pragma once


#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <fstream>
#include <numbers>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <interp/Octree.hpp>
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

// `key = value` lookup in a Fortran namelist file (e.g. amrvac.par). Keys are case-insensitive.
class Namelist{
public:
    explicit Namelist(const std::string& path){
        std::ifstream file(path);
        if (!file){
            throw std::runtime_error("Cannot open " + path);
        }
        std::ostringstream content;
        content << file.rdbuf();
        text_ = std::regex_replace(content.str(), std::regex("![^\n]*"), ""); // strip comments
    }

    // Value of `key` without quotes, or `fallback` if the key is absent
    std::string str(const std::string& key, const char* fallback = nullptr) const{
        const std::regex pattern("\\b" + key + R"(\s*=\s*('[^']*'|"[^"]*"|[^\s,/]+))", std::regex::icase);
        std::smatch match;
        if (std::regex_search(text_, match, pattern)){
            const std::string value = match[1];
            return (value.front() == '\'' || value.front() == '"') ? value.substr(1, value.size() - 2) : value;
        }
        if (fallback != nullptr){
            return fallback;
        }
        throw std::runtime_error("'" + key + "' not found in namelist file");
    }

    int integer(const std::string& key) const{
        return std::stoi(str(key));
    }

    double real(const std::string& key) const{
        std::string value = str(key);
        for (char& c : value){
            if (c == 'd' || c == 'D'){
                c = 'e'; // Fortran exponent, e.g. 0.5d0
            }
        }
        return std::stod(value);
    }

private:
    std::string text_;
};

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


class BhacGridLoader : public OctreeInterp{
public:
    using Base = OctreeInterp;
    // datfile: BHAC snapshot (.dat). parfile: the amrvac.par of the same run, which holds what the
    // .dat does not store: base resolution, domain, geometry and variable names.
    // mks_h, mks_r0: BHAC's coordpar(h_) and coordpar(R0_) of the run (coord=mks). They are set in its
    // amrvacusr.t, and stored in neither the .dat nor the .par. The spin is read from the .dat.
    BhacGridLoader(const std::string& parfile, const std::string& datfile, const double mks_h, const double mks_r0)
        : parfile_(parfile), datfile_(datfile),  par_(parfile), mks_h_(mks_h), mks_r0_(mks_r0) {
        if (!datfile.ends_with(".dat")){
            throw std::runtime_error("Expected .dat file from BHAC output");
        }
        // ---------- amrvac.par ----------
        // The derived fields below assume Kerr in MKS coordinates, which BHAC runs with typeaxial = 'spherical'
        const std::string geometry = par_.str("typeaxial", "slab");
        if (geometry != "spherical"){
            throw std::runtime_error("Unsupported typeaxial '" + geometry + "' in " + parfile + ", expected 'spherical' (coord=mks)");
        }
        if (!(std::abs(mks_h) < 1)){
            throw std::domain_error("The MKS parameter h must satisfy |h| < 1");
        }
        std::ifstream file = this->init_grid();
        metric_ = adm::KerrMKS3D<double>{{}, this->spin(), mks_h_, mks_r0_}; //NOLINT

        // The names of the .dat's cell-centred fields. Resistive runs have E among them, as E^i
        this->read_datfile_names();
        const bool rmhd = this->file_has("e_1");

        /*
        The stored fields. Without LOAD_ALL_DATA, only those the particle pusher needs: the contravariant
        magnetic field B^i, the covariant electric field E_i, and the fluid's v^i and Lorentz factor lfac, in
        this order. The rest of the .dat is read one block at a time, to derive E_i and v^i, and is not kept.

        v^i is the contravariant 3-velocity of the fluid, measured by the Eulerian observer.
        It is tangent to the slice (v^0 = 0). BHAC's primitive u^i is Γ v^i, not v^i.

        To get the full 4-vector u^mu in the same coordinates (e.g. MKS):

            u^mu = (Γ/lapse) * (1, lapse v^i - β^i)

        with Γ = lfac, and the lapse and β^i at the point where the metric is evaluated.
        */
#ifdef LOAD_ALL_DATA
        // The .dat's cell-centred fields, in file order, and then its face-centred magnetic field
        for (const std::string& name : file_names_){
            this->add_field(name, {0, 0, 0});
        }
        for (int s = 0; s < this->nws_; ++s){
            IndexType topology{0, 0, 0};
            topology[s] = 1; // bs(s+1) sits on the faces normal to direction s
            this->add_field("bs^" + std::to_string(s + 1), topology); // BHAC's staggered B^i, bs1_, bs2_, bs3_
        }

        // The rest of the cell-centered variables, which are derived from the ones in the .dat
        this->add_field("rho", {0, 0, 0}); // rest-mass density, in the fluid frame
        this->add_field("p", {0, 0, 0});   // gas pressure
        this->add_field("v^1", {0, 0, 0});
        this->add_field("v^2", {0, 0, 0});
        this->add_field("v^3", {0, 0, 0});
        if (!rmhd){ // in resistive runs, e_i is already among the .dat's fields
            this->add_field("e_1", {0, 0, 0});
            this->add_field("e_2", {0, 0, 0});
            this->add_field("e_3", {0, 0, 0});
        }
#else
        this->add_field("b^1", {0, 0, 0});
        this->add_field("b^2", {0, 0, 0});
        this->add_field("b^3", {0, 0, 0});
        this->add_field("e_1", {0, 0, 0});
        this->add_field("e_2", {0, 0, 0});
        this->add_field("e_3", {0, 0, 0});
        this->add_field("v^1", {0, 0, 0});
        this->add_field("v^2", {0, 0, 0});
        this->add_field("v^3", {0, 0, 0});
        this->add_field("lfac", {0, 0, 0});
#endif

        this->allocate_data();

        // ------------ Read the .dat, one block at a time ------------
        // Each leaf block is stored as [cells (nx, nw)][faces (nx+1, nws)], so the blocks' cells are not
        // contiguous in the file, and every read below seeks to its own offset. The cells of a block are
        // read into w(i, j, k, var), with var in file order, from which the stored fields are taken or derived.
        const auto cell_bytes = static_cast<std::streamoff>(8 * ncells_ * nw_);
        const auto face_bytes = static_cast<std::streamoff>(8 * nfaces_); // one staggered component
        const std::streamoff block_bytes = cell_bytes + nws_ * face_bytes;

        const std::array<int, 3> mb = this->grid()->meshblock();
        std::vector<double> w_buffer(ncells_ * nw_);
        const FView4D<const double> w(w_buffer.data(), mb[0], mb[1], mb[2], nw_);
#ifdef LOAD_ALL_DATA
        const TopologicalGroup* cells = this->find_group({0, 0, 0});
        // BHAC pads each face array to (nx+1)^3, with an unused index 0 in its cell-centred
        // directions (cell c is stored at c + 1), so the faces are copied over.
        std::vector<double> faces(this->nfaces_);
        const FView3D<const double> ws(faces.data(), mb[0] + 1, mb[1] + 1, mb[2] + 1);
#endif
        const FieldIdx idx = this->field_idx(rmhd);
        const int leaf_count = static_cast<int>(this->grid()->leaves().size());
        for (int l = 0; l < leaf_count; ++l){
            file.seekg(l * block_bytes);
            detail::read_raw(file, w_buffer.data(), w_buffer.size());
            FView4D<double> block = this->values({0, 0, 0}, l);
#ifdef LOAD_ALL_DATA
            for (int q = 0; q < this->nw_; ++q){ // var q is contiguous in both, as i, j, k run faster
                std::copy_n(w.ptr(0, 0, 0, q), ncells_, block.ptr(0, 0, 0, cells->var_idx(file_names_[q])));
            }
            for (int s = 0; s < this->nws_; ++s){
                IndexType tp{}; // Zero-initialized
                tp[s] = 1;
                FView4D<double> stag = this->values(tp, l);
                file.seekg(l * block_bytes + cell_bytes + s * face_bytes);
                detail::read_raw(file, faces.data(), faces.size());
                ndspan::for_each<ndspan::Fastest::Left>(
                    [&](const int i, const int j, const int k){
                        stag(i, j, k, 0) = ws(i + 1 - tp[0], j + 1 - tp[1], k + 1 - tp[2]); // bs(s+1) is var 0
                    }, stag.shape(0), stag.shape(1), stag.shape(2));
            }
#endif
            this->fill_derived_fields(block, w, l, idx, rmhd);
        }
        if (!file){
            throw std::runtime_error("Failed reading " + datfile);
        }
    }

    double time() const {
        return time_;
    }

    /// @brief The spin alpha = eqpar(a_), in units of M = eqpar(m_) = 1
    double spin() const {
        return eqpar_[a_idx];
    }

    /// @brief The spatial metric of the snapshot, in the grid's MKS coordinates,
    /// r = r0 + e^s and theta = vartheta + (h/2) sin(2 vartheta), with h = mks_h() and r0 = mks_r0().
    /// metric().sks() is the same metric in spherical KS
    const adm::KerrMKS3D<double>& metric() const {
        return metric_;
    }

    double mks_h() const {
        return mks_h_;
    }

    double mks_r0() const {
        return mks_r0_;
    }

private:

    // Initialized the grid and the member values of this class
    std::ifstream init_grid(){
        const std::string& datfile = this->datfile_;
        
        std::array<int, 3> mesh;
        std::array<double, 3> x_low, x_high;
        for (int d = 0; d < 3; ++d){
            const std::string n = std::to_string(d + 1);
            const double scale = (par_.str("typeaxial", "slab") == "spherical" && d > 0) ? 2 * std::numbers::pi : 1.0; // as BHAC does
            mesh[d] = par_.integer("nxlone" + n);
            x_low[d] = scale * par_.real("xprobmin" + n);
            x_high[d] = scale * par_.real("xprobmax" + n);
        }

        // ---------- trailer: [nx(3) | eqpar(npar) | nleafs levmax ndim ndir nw nws npar it | t] ----------
        std::ifstream file(datfile, std::ios::binary | std::ios::ate);
        if (!file){
            throw std::runtime_error("Cannot open " + datfile);
        }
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
        this->grid_ = std::make_shared<Grid>(mesh, meshblock, x_low, x_high, is_leaf, nnodes, nleafs, levmax);

        return file;
    }

    // The .dat's cell-centred fields, in file order, with its vector components renamed by the position of their index
    void read_datfile_names(){
        // In resistive runs, e1, e2, e3 are E^i in the file, which fill_derived_fields stores as E_i
        static const std::unordered_map<std::string, std::string> renamed{
            {"s1", "s_1"}, {"s2", "s_2"}, {"s3", "s_3"},
            {"b1", "b^1"}, {"b2", "b^2"}, {"b3", "b^3"},
            {"e1", "e_1"}, {"e2", "e_2"}, {"e3", "e_3"},
        };
        std::istringstream wnames_list(par_.str("wnames"));
        for (std::string name; wnames_list >> name;){
            const auto it = renamed.find(name);
            file_names_.push_back(it == renamed.end() ? name : it->second);
        }
        if (std::cmp_not_equal(nw_, file_names_.size())){
            throw std::runtime_error(datfile_ + " has nw = " + std::to_string(nw_) + ", but wnames in " + parfile_ + " lists " + std::to_string(file_names_.size()));
        }
    }

    bool file_has(const std::string& name) const {
        return std::ranges::find(file_names_, name) != file_names_.end();
    }

    // The index of `name` among the .dat's cell-centred fields
    int file_idx(const std::string& name) const {
        const auto it = std::ranges::find(file_names_, name);
        if (it == file_names_.end()){
            throw std::runtime_error(datfile_ + " has no field '" + name + "' (wnames in " + parfile_ + ")");
        }
        return static_cast<int>(it - file_names_.begin());
    }

    // Where fill_derived_fields reads its inputs, in the block w of the .dat, and writes its outputs, in a stored block
    struct FieldIdx{
        std::array<int, 3> s, b, e;      // S_i, B^i and, in resistive runs, E^i, in w
        int xi, lfac;           // in w
        std::array<int, 3> b_out, e_out, v_out; // B^i, E_i and v^i, stored
        int lfac_out;           // stored
#ifdef LOAD_ALL_DATA
        int d;                  // in w
        int rho_out, p_out;     // stored
#endif
    };

    FieldIdx field_idx(const bool efield_in_file) const {
        const TopologicalGroup* group = this->find_group({0, 0, 0});
        FieldIdx idx;
        idx.s = {this->file_idx("s_1"), this->file_idx("s_2"), this->file_idx("s_3")};
        idx.b = {this->file_idx("b^1"), this->file_idx("b^2"), this->file_idx("b^3")};
        if (efield_in_file){
            idx.e = {this->file_idx("e_1"), this->file_idx("e_2"), this->file_idx("e_3")};
        }
        idx.xi = this->file_idx("xi");
        idx.lfac = this->file_idx("lfac");
        idx.b_out = {group->var_idx("b^1"), group->var_idx("b^2"), group->var_idx("b^3")};
        idx.e_out = {group->var_idx("e_1"), group->var_idx("e_2"), group->var_idx("e_3")};
        idx.v_out = {group->var_idx("v^1"), group->var_idx("v^2"), group->var_idx("v^3")};
        idx.lfac_out = group->var_idx("lfac");
#ifdef LOAD_ALL_DATA
        idx.d = this->file_idx("d");
        idx.rho_out = group->var_idx("rho");
        idx.p_out = group->var_idx("p");
#endif
        return idx;
    }

    /*
    Fills the stored B^i, E_i, v^i and lfac of the leaf block `block`, from the block w of the .dat, and with LOAD_ALL_DATA
    also rho and p. The inputs are BHAC's D = Γρ, S_i (covariant), B^i (contravariant), Γ = lfac and
    ξ = Γ²ρh, and in resistive runs E^i. BHAC stores none of them densitized by sqrt(γ).
    The metric is evaluated at the cell barycenter, as BHAC does.

    Ideal gas (BHAC's GAMMA equation of state, h = 1 + γ/(γ-1) p/ρ), as in BHAC's Pressure routine:

        ρ = D / Γ,   p = (ξ/Γ² - ρ) (γ - 1)/γ,     both clamped at 0

    Ideal MHD (from Porth et al. 2017, with S_j = (ξ + B²) v_j - (v·B) B_j and S·B = ξ v·B):

        S·B = S_i B^i,   B² = γ_ij B^i B^j
        v^i = (γ^ij S_j + (S·B) B^i / ξ) / (ξ + B²)
        E_i = -sqrt(γ) [ijk] v^j B^k                               (E = -v × B)

    Resistive MHD (getvelocity in BHAC's rrmhd, with E^i from the file, which is stored lowered):

        v^i = γ^ij (S_j - sqrt(γ) [jkl] E^k B^l) / ξ,   E_i = γ_ij E^j
    */
    void fill_derived_fields(FView4D<double> block, const FView4D<const double>& w, const int leaf, const FieldIdx& idx, const bool efield_in_file) const {
#ifdef LOAD_ALL_DATA
        const double gamma = eqpar_[gamma_idx];
        const double gm1_over_g = (gamma - 1) / gamma;
#endif

        // TODO: epsilon is not a tensor, sqrt(g) * epsilon is. Diffeo should safeguard this at compile-time in the future.
        Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> epsilon;
        linalg::fill_levi_civita<3, 3>(epsilon);

        // Not i, j, k: inside the cell loop below those are the int cell indices, and a tensor
        // called with ints is plain (bounds-checked) element access, not an einsum.
        Idx<0> ii; Idx<1> jj; Idx<2> kk;

        const auto sqrt_gamma = [this](const std::array<double, 3>& x){
            return metric_.sqrt_gdet(Coordinates<MKS3D, double>{x});
        };

        MetricTensor<double, MKS3D> gcov;
        InverseMetricTensor<double, MKS3D> gcont;
        this->grid()->for_ijk_coords([&](const int i, const int j, const int k, const std::array<double, 3>& center, const std::array<double, 3>& dx){
            const Coordinates<MKS3D, double> x{detail::barycenter(center, dx, sqrt_gamma)};
            metric_.fill_gcov(gcov, x);

            gcov.get_inverse(gcont);
            const double sqrt_g = metric_.sqrt_gdet(x);

            Vector<double, 3> b;
            CoVector<double, 3> s;
            for (int d = 0; d < 3; ++d){
                s(d) = w(i, j, k, idx.s[d]);
                b(d) = w(i, j, k, idx.b[d]);
                block(i, j, k, idx.b_out[d]) = b(d);
            }
            const double xi = w(i, j, k, idx.xi);
            const double lfac = w(i, j, k, idx.lfac);
            block(i, j, k, idx.lfac_out) = lfac;

#ifdef LOAD_ALL_DATA
            // Clamped at 0: in cold gas ξ/Γ² ≈ ρ, and the subtraction can round to slightly below 0.
            // std::max keeps a NaN, so a bad cell is not hidden.
            const double rho = std::max(w(i, j, k, idx.d) / lfac, 0.0);
            block(i, j, k, idx.rho_out) = rho;
            block(i, j, k, idx.p_out) = std::max((xi / (lfac * lfac) - rho) * gm1_over_g, 0.0);
#endif

            Vector<double, 3> v;
            CoVector<double, 3> co_e; // E_i
            if (efield_in_file){
                Vector<double, 3> e; // E^k
                for (int d = 0; d < 3; ++d){
                    e(d) = w(i, j, k, idx.e[d]);
                }
                co_e(ii) = gcov(ii, jj) * e(jj);

                CoVector<double, 3> e_x_b; // (e cross b)_i
                e_x_b(ii) = sqrt_g * epsilon(ii, jj, kk) * e(jj) * b(kk);
                v(ii) = gcont(ii, jj) * (1/xi) * (s(jj) - e_x_b(jj));
            }else{
                const double sb = s(ii) * b(ii); // s_i * b^i
                const double bsq = gcov(ii, jj) * b(ii) * b(jj);
                Vector<double, 3> s_up;
                s_up(ii) = gcont(ii, jj) * s(jj);
                v(ii) = (1/(xi + bsq)) * (s_up(ii) + sb/xi * b(ii));

                co_e(ii) = - sqrt_g * epsilon(ii, jj, kk) * v(jj) * b(kk); // E_i = -(v cross b)_i
            }

            for (int d = 0; d < 3; ++d){
                block(i, j, k, idx.e_out[d]) = co_e(d);
                block(i, j, k, idx.v_out[d]) = v(d);
            }
        }, this->grid()->leaves()[leaf], {0, 0, 0});
    }

    // eqpar indices (0-based) of BHAC's gamma_, m_ and a_, for rmhd built without GLM, EPSINF and ELECTRONS
    static constexpr int gamma_idx = 0;
    static constexpr int m_idx = 2;
    static constexpr int a_idx = 3;

    std::string parfile_;
    std::string datfile_;
    detail::Namelist par_;
    double time_; // simulation time of the snapshot
    int nw_, nws_, npar_;
    size_t ncells_;
    size_t nfaces_;
    std::vector<double> eqpar_; // BHAC's equation parameters, from the .dat
    std::vector<std::string> file_names_; // the .dat's cell-centred fields, in file order (see read_datfile_names)
    adm::KerrMKS3D<double> metric_; // in the grid's MKS coordinates
    double mks_h_;  // BHAC's coordpar(h_)
    double mks_r0_; // BHAC's coordpar(R0_)
};

} // namespace oct::bhac

// TODO Optimize cache locality, maybe by rearranging the order
// that data is stored in a topological group.
// Maybe (i, j, k, var, block) -> (var, i, j, k, block)
