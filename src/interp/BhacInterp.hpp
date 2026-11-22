#pragma once


#include <array>
#include <bit>
#include <cmath>
#include <fstream>
#include <numbers>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <interp/Octree.hpp>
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
    using Base = OctreeInterp;

public:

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
        metric_ = adm::KerrSphericalKS<double>{.alpha = this->spin()};

        // Adds the cell-centered fields and the face-centered magnetic field
        this->read_datfile_fields();

        // Adding the rest of the cell-centered variables
        // which are derived from the ones in the dat file, but are not there
        this->add_field("rho", {0, 0, 0}); // rest-mass density, in the fluid frame
        this->add_field("p", {0, 0, 0});   // gas pressure

        /*
        Contravariant 3-velocity v^i of the fluid, measured by the Eulerian observer.
        It is tangent to the slice (v^0 = 0). BHAC's primitive u^i is Γ v^i, not v^i.

        To get the full 4-vector u^mu in the same coordinates (e.g. MKS):

            u^mu = (Γ/α) * (1, α v^i - β^i)

        with Γ = lfac, and α, β^i at the point where the metric is evaluated.
        */
        this->add_field("v1", {0, 0, 0});
        this->add_field("v2", {0, 0, 0});
        this->add_field("v3", {0, 0, 0});

        // Contravariant electric field E^i, as BHAC's resistive module stores it
        bool rmhd = false;
        try {
            this->add_field("e1", {0, 0, 0});
            this->add_field("e2", {0, 0, 0});
            this->add_field("e3", {0, 0, 0});
        } catch (const DublicateFieldError& /**/) {
            // Already there, no need to do anything
            // Most likely because of resistive grmhd
            rmhd = true;
        }
        
        this->allocate_data();

        // ------------ Fill in the data from the .dat file ------------
        // Each leaf block is stored as [cells (nx, nw)][faces (nx+1, nws)], so the blocks' cells are not
        // contiguous in the file, and every read below seeks to its own offset.
        const auto cell_bytes = static_cast<std::streamoff>(8 * ncells_ * nw_);
        const auto face_bytes = static_cast<std::streamoff>(8 * nfaces_); // one staggered component
        const std::streamoff block_bytes = cell_bytes + nws_ * face_bytes;

        // --------------- Fill cell-centered data-------------------
        FView5D<double> data = this->values({0, 0, 0});
        for (size_t b = 0; b < data.shape(4); ++b){
            file.seekg(b * block_bytes);
            detail::read_raw(file, data.ptr(0, 0, 0, 0, b), ncells_ * nw_);
        }

        // ------------- Fill staggered data ---------------
        // BHAC pads each face array to (nx+1)^3, with an unused index 0 in its cell-centred
        // directions (cell c is stored at c + 1), so the faces are copied over.
        const std::array<int, 3> mb = this->grid()->meshblock();
        std::vector<double> faces(this->nfaces_);
        const FView3D<const double> ws(faces.data(), mb[0] + 1, mb[1] + 1, mb[2] + 1);

        for (int s = 0; s < this->nws_; ++s){
            IndexType tp{}; // Zero-initialized
            tp[s] = 1;
            FView5D<double> data = this->values(tp);
            for (size_t b = 0; b < data.shape(4); ++b){
                file.seekg(b * block_bytes + cell_bytes + s * face_bytes);
                detail::read_raw(file, faces.data(), faces.size());
                ndspan::for_each<ndspan::Fastest::Left>(
                    [&](const int i, const int j, const int k){
                        data(i, j, k, 0, b) = ws(i + 1 - tp[0], j + 1 - tp[1], k + 1 - tp[2]); // bs(s+1) is var 0
                    }, data.shape(0), data.shape(1), data.shape(2));
            }
        }
        if (!file){
            throw std::runtime_error("Failed reading " + datfile);
        }

        this->fill_derived_fields(rmhd);
    }

    double time() const {
        return time_;
    }

    /// @brief The spin a = eqpar(a_), in units of M = eqpar(m_) = 1
    double spin() const {
        return eqpar_[a_idx];
    }

    /// @brief The spatial metric of the snapshot, in spherical KS coordinates. The grid is in MKS coordinates,
    /// r = r0 + e^s and theta = vartheta + (h/2) sin(2 vartheta), with h = mks_h() and r0 = mks_r0()
    const adm::KerrSphericalKS<double>& metric() const {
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

    // Does not allocate, only adds the fields in the dat files as name + topology
    void read_datfile_fields(){
        std::vector<std::string> wnames; // the file's cell-centred variables, in file order
        std::istringstream wnames_list(par_.str("wnames"));
        for (std::string name; wnames_list >> name;){
            wnames.push_back(name);
        }
        if (std::cmp_not_equal(nw_ ,wnames.size())){
            throw std::runtime_error(datfile_ + " has nw = " + std::to_string(nw_) + ", but wnames in " + parfile_ + " lists " + std::to_string(wnames.size()));
        }
        // ---------- fields, grouped by topology ----------
        // Groups are created in order of first appearance, so data[0] starts with the file's
        // cell-centred fields (in file order) and data[1 + s] with bs(s+1)
        for (const std::string& name : wnames){
            this->add_field(name, {0, 0, 0});
        }
        for (int s = 0; s < this->nws_; ++s){
            IndexType topology{0, 0, 0};
            topology[s] = 1; // bs(s+1) sits on the faces normal to direction s
            this->add_field("bs" + std::to_string(s + 1), topology); // BHAC's staggered indices bs1_, bs2_, bs3_
        }
    }

    /*
    Fills rho, p, v^i at every cell, and E^i unless it came from the file (resistive runs), from BHAC's
    D = Γρ, S_i (covariant), B^i (contravariant), Γ = lfac and ξ = Γ²ρh. BHAC stores none of them
    densitized by sqrt(γ). The metric is evaluated at the cell barycenter, as BHAC does.

    Ideal gas (BHAC's GAMMA equation of state, h = 1 + γ/(γ-1) p/ρ), as in BHAC's Pressure routine:

        ρ = D / Γ,   p = (ξ/Γ² - ρ) (γ - 1)/γ,     both clamped at 0

    Ideal MHD (from Porth et al. 2017, with S_j = (ξ + B²) v_j - (v·B) B_j and S·B = ξ v·B):

        S·B = S_i B^i,   B² = γ_ij B^i B^j
        v^i = (γ^ij S_j + (S·B) B^i / ξ) / (ξ + B²)
        E_i = -sqrt(γ) [ijk] v^j B^k,   E^i = γ^ij E_j            (E = -v × B)

    Resistive MHD (getvelocity in BHAC's rrmhd, with E^i from the file):

        v^i = γ^ij (S_j - sqrt(γ) [jkl] E^k B^l) / ξ
    */
    void fill_derived_fields(const bool efield_in_file){
        const TopologicalGroup* group = this->find_group({0, 0, 0});
        const IndexType v_idx = {group->var_idx("v1"), group->var_idx("v2"), group->var_idx("v3")};
        const IndexType b_idx = {group->var_idx("b1"), group->var_idx("b2"), group->var_idx("b3")};
        const IndexType s_idx = {group->var_idx("s1"), group->var_idx("s2"), group->var_idx("s3")};
        const IndexType e_idx = {group->var_idx("e1"), group->var_idx("e2"), group->var_idx("e3")};
        const int xi_idx = group->var_idx("xi");
        const int d_idx = group->var_idx("d");
        const int lfac_idx = group->var_idx("lfac");
        const int rho_idx = group->var_idx("rho");
        const int p_idx = group->var_idx("p");
        const double gamma = eqpar_[gamma_idx];
        const double gm1_over_g = (gamma - 1) / gamma;

        // TODO: epsilon is not a tensor, sqrt(g) * epsilon is. Diffeo should safeguard this at compile-time in the future.
        Tensor<double, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>, Ax<Loc::Dn, 3>> epsilon;
        linalg::fill_levi_civita<3, 3>(epsilon);

        // Not i, j, k: inside the cell loop below those are the int cell indices, and a tensor
        // called with ints is plain (bounds-checked) element access, not an einsum.
        Idx<0> ii; Idx<1> jj; Idx<2> kk;

        // (a × b)_i = sqrt(γ) [ijk] a^j b^k, covariant
        // const auto cross = [&epsilon](std::array<double, 3>& out, const double sqrt_g, const std::array<double, 3>& a, const std::array<double, 3>& b){
        //     out.fill(0);
        //     for (int i = 0; i < 3; ++i){
        //         for_each<Fastest::Left>([&](const int j, const int k){
        //             // epsilon(j, k, i) = epsilon(i, j, k), in the order that walks `epsilon` contiguously
        //             out[i] += sqrt_g * epsilon(j, k, i) * a[j] * b[k];
        //         }, 3, 3);
        //     }
        // };

        const auto sqrt_gamma = [this](const std::array<double, 3>& x){
            return this->sqrt_gamma_mks(Coordinates<ModifiedKerrSchild, double>{x});
        };


        MetricTensor<double, ModifiedKerrSchild> gcov;
        InverseMetricTensor<double, ModifiedKerrSchild> gcont;
        const Grid& grid = *this->grid();
        const int leaf_count = static_cast<int>(grid.leaves().size());
        for (int l = 0; l < leaf_count; ++l){
            FView4D<double> block = this->values({0, 0, 0}, l);
            grid.for_ijk_coords([&](const int i, const int j, const int k, const std::array<double, 3>& center, const std::array<double, 3>& dx){
                const Coordinates<ModifiedKerrSchild, double> x{detail::barycenter(center, dx, sqrt_gamma)};
                this->fill_gcov_mks(gcov, x);

                gcov.get_inverse(gcont);
                const double sqrt_g = this->sqrt_gamma_mks(x);

                Vector<double, 3> b;
                CoVector<double, 3> s;
                for (int d = 0; d < 3; ++d){
                    s(d) = block(i, j, k, s_idx[d]);
                    b(d) = block(i, j, k, b_idx[d]);
                }
                const double xi = block(i, j, k, xi_idx);

                // Clamped at 0: in cold gas ξ/Γ² ≈ ρ, and the subtraction can round to slightly below 0.
                // std::max keeps a NaN, so a bad cell is not hidden.
                const double lfac = block(i, j, k, lfac_idx);
                const double rho = std::max(block(i, j, k, d_idx) / lfac, 0.0);
                block(i, j, k, rho_idx) = rho;
                block(i, j, k, p_idx) = std::max((xi / (lfac * lfac) - rho) * gm1_over_g, 0.0);

                Vector<double, 3> v;
                if (efield_in_file){
                    Vector<double, 3> e; // E^k
                    for (int d = 0; d < 3; ++d){
                        e(d) = block(i, j, k, e_idx[d]);
                    }

                    CoVector<double, 3> e_x_b; // (e cross b)_i
                    e_x_b(ii) = sqrt_g * epsilon(ii, jj, kk) * e(jj) * b(kk);

                    v(ii) = gcont(ii, jj) * (1/xi) * (s(jj) - e_x_b(jj));
                }else{
                    const double sb = s(ii) * b(ii); // s_i * b^i
                    const double bsq = gcov(ii, jj) * b(ii) * b(jj);
                    Vector<double, 3> s_up;
                    s_up(ii) = gcont(ii, jj) * s(jj);
                    v(ii) = (1/(xi + bsq)) * (s_up(ii) + sb/xi * b(ii));

                    Vector<double, 3> e;
                    CoVector<double, 3> co_e; // E_i = -(v cross b)_i
                    co_e(ii) = - sqrt_g * epsilon(ii, jj, kk) * v(jj) * b(kk);
                    e(ii) = gcont(ii, jj) * co_e(jj); // E^i

                    for (int d = 0; d < 3; ++d){
                        block(i, j, k, e_idx[d]) = e(d);
                    }
                }

                for (int d = 0; d < 3; ++d){
                    block(i, j, k, v_idx[d]) = v(d);
                }
            }, grid.leaves()[l], {0, 0, 0});
        }
    }

    // ---------- metric_ in the grid's MKS coordinates: J = dx_ks/dx_mks is diagonal ----------

    /// @brief γ_ij at the MKS point x, as J^T γ_ks J
    void fill_gcov_mks(MetricTensor<double, ModifiedKerrSchild>& gcov, const Coordinates<ModifiedKerrSchild, double>& x) const {
        Coordinates<KerrSchildSpherical, double> x_ks;
        get_coords(x_ks, x, mks_h_, mks_r0_);
        Jacobian<double, KerrSchildSpherical, ModifiedKerrSchild> dxdX;
        get_dxdX(dxdX, x, mks_h_, mks_r0_);
        metric_.fill_gcov(gcov, dxdX, x_ks);
    }

    /// @brief sqrt(γ) at the MKS point x, as sqrt(γ_ks) |det J|
    double sqrt_gamma_mks(const Coordinates<ModifiedKerrSchild, double>& x) const {
        Coordinates<KerrSchildSpherical, double> x_ks;
        get_coords(x_ks, x, mks_h_, mks_r0_);
        Jacobian<double, KerrSchildSpherical, ModifiedKerrSchild> dxdX;
        get_dxdX(dxdX, x, mks_h_, mks_r0_);
        return metric_.sqrt_gdet(x_ks) * std::abs(dxdX(0, 0) * dxdX(1, 1) * dxdX(2, 2));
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
    adm::KerrSphericalKS<double> metric_;
    double mks_h_;  // BHAC's coordpar(h_)
    double mks_r0_; // BHAC's coordpar(R0_)


};

} // namespace oct::bhac

// TODO Optimize cache locality, maybe by rearranging the order
// that data is stored in a topological group.
// Maybe (i, j, k, var, block) -> (var, i, j, k, block)