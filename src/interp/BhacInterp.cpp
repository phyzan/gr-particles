#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <sstream>
#include <unordered_map>
#include <utility>

#include "BhacInterp.hpp"



namespace{

static_assert(std::endian::native == std::endian::little && sizeof(int) == 4,
              "BHAC .dat files are read as little-endian with 4-byte integers");

namespace {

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
std::array<Real, 3> barycenter(const std::array<Real, 3>& center, const std::array<Real, 3>& dx, SqrtGamma&& sqrt_gamma){
    constexpr std::array<Real, 3> simpson{1, 4, 1};
    std::array<Real, 3> moment{};
    Real volume = 0;
    for (int c = 0; c < 3; ++c){
        for (int b = 0; b < 3; ++b){
            for (int a = 0; a < 3; ++a){
                const std::array<int, 3> q{a, b, c}; // 0, 1, 2 -> lower face, center, upper face
                std::array<Real, 3> x;
                Real weight = 1;
                for (int d = 0; d < 3; ++d){
                    x[d] = center[d] + (q[d] - 1) * dx[d] / 2;
                    weight *= simpson[q[d]];
                }
                const Real dv = weight * sqrt_gamma(x);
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

} // namespace

/*
Builds the grid from BHAC's forest: the depth-first refinement flags (1 = leaf, 0 = refined) of every
root block, the roots in Fortran order (SFC_ON_BASE undefined) and the children of a block in the order
c = ic1 + 2*ic2 + 4*ic3. This is also the order the leaves are stored in the file, which is the order
StaticBlockForest gives their ids in.
*/
std::shared_ptr<OctGrid> build_grid(
    const std::array<int, 3>& base_mesh,
    const std::array<int, 3>& meshblock,
    const std::array<Real, 3>& x_low,
    const std::array<Real, 3>& x_high,
    const std::vector<int>& is_leaf,
    const size_t node_count,
    const size_t leaf_count,
    const int max_nest
){
    std::array<uint32_t, 3> mesh{}, mb{};
    for (size_t d = 0; d < 3; ++d){
        if (base_mesh[d] <= 0 || meshblock[d] <= 0){
            throw std::runtime_error("The base mesh and the block size must be positive");
        }
        mesh[d] = static_cast<uint32_t>(base_mesh[d]);
        mb[d] = static_cast<uint32_t>(meshblock[d]);
    }
    oct::BlockForest<Real, 3> forest(x_low, x_high, mesh, mb);

    size_t next = 0; // the next flag to read
    auto build_subtree = [&](const auto& self, oct::BlockTree<Real, 3>& block) -> void {
        if (next >= is_leaf.size()){
            throw std::runtime_error("The forest's refinement flags end before its last leaf");
        }
        if (is_leaf[next++] == 0){
            if (std::cmp_greater_equal(block.get_amr_lvl() + 1, max_nest)){
                throw std::runtime_error("The forest refines beyond its maximum level (levmax = " + std::to_string(max_nest) + ")");
            }
            for (oct::BlockTree<Real, 3>& child : *block.refine()){
                self(self, child);
            }
        }
    };
    for (oct::BlockTree<Real, 3>& root : forest.roots()){ // storage order, as the file stores them
        build_subtree(build_subtree, root);
    }

    auto grid = std::make_shared<OctGrid>(std::move(forest));
    if (next != node_count || grid->leaf_count() != leaf_count){
        throw std::runtime_error("Forest does not match the given leaf/node count");
    }
    return grid;
}

} // namespace


// ============================ DatFileReader ============================

DatFileReader::DatFileReader(std::string datfile, std::string wnames, const std::array<int, 3> base_mesh, const Real s_min, const Real s_max) : filename_(std::move(datfile)), file_(filename_, std::ios::binary | std::ios::ate){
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

    const auto [nleafs, levmax, ndim, ndir, nw, nws, npar, it] = read_raw<std::array<int, 8>>(file);
    this->time_ = read_raw<double>(file); // the file stores a double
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
    auto meshblock = read_raw<std::array<int, 3>>(file);

    // eqpar = [physics parameters (neqpar) | the run's own (nspecialpar)]. Without GLM, EPSINF and
    // ELECTRONS, BHAC's rmhd physics has gamma_=1, adiab_=2, m_=3, a_=4. Other builds shift m_ and a_.
    this->eqpar_.resize(static_cast<size_t>(npar));
    read_raw(file, eqpar_.data(), eqpar_.size());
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
    read_raw(file, is_leaf.data(), nnodes);

    const std::array<Real, 3> x_low = {s_min, 0, 0};
    const std::array<Real, 3> x_high = {s_max, std::numbers::pi, 2*std::numbers::pi};

    // Allocating a grid in the dat reader is requires so that the leaf count is known, to properly iterate over the raw bytes of the file
    this->grid_ = build_grid(base_mesh, meshblock, x_low, x_high, is_leaf, nnodes, static_cast<size_t>(nleafs), levmax);
    this->mx_nest_ = levmax;
    this->leaf_count_ = static_cast<int>(this->grid()->leaf_count());


    // ------------ Read the .dat, one block at a time ------------
    // Each leaf block is stored as [cells (nx, nw)][faces (nx+1, nws)], so the blocks' cells are not
    // contiguous in the file, and every read below seeks to its own offset. The cells of a block are
    // read into w(i, j, k, var), with var in file order, from which the stored fields are taken or derived.
    const auto cell_bytes = static_cast<std::streamoff>(8 * ncells_ * nw_);
    const auto face_bytes = static_cast<std::streamoff>(8 * nfaces_); // one staggered component
    this->block_bytes_ = cell_bytes + nws_ * face_bytes;
    buffer.resize(nfaces_); // max(ncells, nfaces), to fit any field it encounteres from a single leaf
}

const std::string& DatFileReader::datfile() const{
    return filename_;
}

std::vector<std::string>& DatFileReader::read_wnames(std::vector<std::string>& out, std::string wnames){
    std::istringstream list(std::move(wnames));
    for (std::string name; list >> name;){
        out.push_back(name);
    }
    return out;
}

const std::shared_ptr<OctGrid>& DatFileReader::grid() const {
    return grid_;
}

int DatFileReader::mx_nest() const {
    return mx_nest_;
}

Real DatFileReader::time() const {
    return time_;
}

Real DatFileReader::spin() const {
    return eqpar_[a_idx];
}

Real DatFileReader::adiabatic_index() const {
    return eqpar_[gamma_idx];
}

const std::vector<std::string>& DatFileReader::wnames() const {
    return wnames_;
}

bool DatFileReader::has_cell_centered(const std::string_view field) const {
    return std::ranges::find(wnames_, field) != wnames_.end();
}

bool DatFileReader::has_staggered_bfield() const {
    return nws_ == 3;
}

int DatFileReader::cell_centered_idx(const std::string_view field) const {
    const auto it = std::ranges::find(wnames_, field);
    if (it == wnames_.end()){
        throw std::runtime_error(filename_ + " has no field '" + std::string(field) + "' (wnames provided)");
    }
    return static_cast<int>(it - wnames_.begin());
}

void DatFileReader::read_to_buffer(const std::streamoff offset, const size_t n) const {
    file_.clear(); // a previous failed read must not make this one fail too
    file_.seekg(offset);
    read_raw(file_, buffer.data(), n);
    if (!file_){
        throw std::runtime_error("Failed reading " + filename_);
    }
}

bool DatFileReader::has_correct_shape(const FView3D<Real>& view) const {
    const std::array<uint32_t, 3> mb = this->grid()->meshblock();
    for (int d = 0; d < 3; ++d){
        if (std::cmp_not_equal(mb[d], view.shape(d))){
            return false;
        }
    }
    return true;
}


// ============================ BhacInterp ============================

template<MHD Physics>
BhacInterp<Physics>::BhacInterp(const DatFileReader& reader, const Real mks_h, const Real mks_r0, const bool em_fields_only)
    : Base({
        {}, reader.spin(), mks_h, mks_r0,}),
    mks_h_(mks_h), mks_r0_(mks_r0), rh_(adm::event_horizon(reader.spin())) {

    FieldPool pool = this->init_pool();

    if (!(std::abs(mks_h) < 1)){
        throw std::domain_error("The MKS parameter h must satisfy |h| < 1");
    }
    if (reader.has_cell_centered("e1") != (Physics == MHD::Resistive)){
        throw std::runtime_error(reader.datfile() + (Physics == MHD::Resistive ? " has no electric field, it is not a resistive run"
                                                                      : " has an electric field, it is a resistive run"));
    }
    this->time_ = reader.time();

    // ---------------- Register the fields ----------------
    std::vector<std::string> extra; // .dat fields that are stored as they are
    if (!em_fields_only){
        for (const std::string& name : reader.wnames()){
            if (!is_em_field(name)){ // B and E have already been added
                pool.add_field(stored_name(name), {0, 0, 0});
                extra.push_back(name);
            }
        }
        for (const char* prim : {"lfac", "rho", "p"}){
            if (!reader.has_cell_centered(prim)){
                pool.add_field(prim, {0, 0, 0});
            }
        }
        for (int s = 0; s < 3 && reader.has_staggered_bfield(); ++s){
            pool.add_field(staggered_name(s), face_index_type(s));
        }
    }
    
    // Construct the tree
    this->tree_ = std::make_shared<OctreeInterp>(reader.grid(), std::move(pool));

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
    const std::array<uint32_t, 3> mb = this->tree_->grid()->meshblock();
    FArray4D<Real> xi(mb[0], mb[1], mb[2], this->tree_->grid()->leaf_count());
    reader.fill_cell_centered([&](const int i, const int j, const int k, const int l) -> Real& {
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

template<MHD Physics>
Real BhacInterp<Physics>::time() const {
    return time_;
}

template<MHD Physics>
Real BhacInterp<Physics>::spin() const {
    return this->metric().alpha;
}

template<MHD Physics>
Real BhacInterp<Physics>::r_bh() const {
    return rh_;
}

template<MHD Physics>
Real BhacInterp<Physics>::mks_h() const {
    return mks_h_;
}

template<MHD Physics>
Real BhacInterp<Physics>::mks_r0() const {
    return mks_r0_;
}

template<MHD Physics>
bool BhacInterp<Physics>::is_em_field(const std::string& name){
    return name.size() == 2 && (name[0] == 'b' || name[0] == 'e') && name[1] >= '1' && name[1] <= '3';
}

template<MHD Physics>
std::string BhacInterp<Physics>::stored_name(const std::string& name){
    static const std::unordered_map<std::string, std::string> renamed{
        {"s1", "s_1"}, {"s2", "s_2"}, {"s3", "s_3"},
        {"b1", "b^1"}, {"b2", "b^2"}, {"b3", "b^3"},
        {"e1", "e_1"}, {"e2", "e_2"}, {"e3", "e_3"},
    };
    const auto it = renamed.find(name);
    return it == renamed.end() ? name : it->second;
}

template<MHD Physics>
std::string BhacInterp<Physics>::staggered_name(const int s){
    return "bs^" + std::to_string(s + 1);
}

template<MHD Physics>
IndexType BhacInterp<Physics>::face_index_type(const int s){
    IndexType index_type{0, 0, 0};
    index_type.set(s, 1);
    return index_type;
}

template<MHD Physics>
int BhacInterp<Physics>::cell_field_idx(const std::string& stored) const {
    return this->tree_->find_group({0, 0, 0})->field_idx(stored);
}

template<MHD Physics>
void BhacInterp<Physics>::load(const DatFileReader& reader, const std::string& name, const std::string& stored){
    FView5D<Real> values = this->tree_->values({0, 0, 0});
    const int q = this->cell_field_idx(stored);
    reader.fill_cell_centered(
        [&](const int i, const int j, const int k, const int l) -> Real& {
            return values(i, j, k, q, l);
        },
    name);
}

template<MHD Physics>
void BhacInterp<Physics>::load_staggered_bfield(const DatFileReader& reader){
    std::array<FView5D<Real>, 3> values{this->tree_->values(face_index_type(0)), this->tree_->values(face_index_type(1)), this->tree_->values(face_index_type(2))};
    std::array<int, 3> q;
    for (int s = 0; s < 3; ++s){
        q[s] = this->tree_->find_group(face_index_type(s))->field_idx(staggered_name(s));
    }
    reader.fill_staggered_bfield([&](const int i, const int j, const int k, const int l, const int s) -> Real& {
        return values[s](i, j, k, q[s], l);
    });
}

template<MHD Physics>
void BhacInterp<Physics>::fill_velocity(const FArray4D<Real>& xi_all){
    // Not i, j, k: inside the cell loop below those are the int cell indices, and a tensor
    // called with ints is plain (bounds-checked) element access, not an einsum.
    constexpr Idx<0> ii; constexpr Idx<1> jj; constexpr Idx<2> kk;

    const auto sqrt_gamma = [this](const std::array<Real, 3>& x){
        return this->metric().sqrt_gdet(Coordinates<MKS3D, Real>{x});
    };
    constexpr size_t b_idx = Base::B_FIELD_IDX();
    constexpr size_t v_idx = Base::V_FIELD_IDX();

    FView5D<Real> values = this->tree_->values({0, 0, 0});
    MetricTensor<Real, MKS3D> gcov;
    InverseMetricTensor<Real, MKS3D> gcont;
    const auto leaf_count = static_cast<int32_t>(this->tree_->grid()->leaf_count());
    for (int32_t l = 0; l < leaf_count; ++l){
        this->tree_->grid()->for_ijk_coords([&](const int i, const int j, const int k, const std::array<Real, 3>& center, const std::array<Real, 3>& dx){
            const Coordinates<MKS3D, Real> x{barycenter(center, dx, sqrt_gamma)};
            this->metric().fill_gcov(gcov, x);
            gcov.get_inverse(gcont);

            Vector<Real, 3> b, v;
            CoVector<Real, 3> s;
            for (size_t d = 0; d < 3; ++d){
                b(d) = values(i, j, k, b_idx + d, l);
                s(d) = values(i, j, k, v_idx + d, l);
            }
            const Real xi = xi_all(i, j, k, l);

            if constexpr (Physics == MHD::Resistive){
                constexpr size_t e_idx = Base::E_FIELD_IDX();
                const Real sqrt_g = this->metric().sqrt_gdet(x);
                Vector<Real, 3> e; // E^i
                for (size_t d = 0; d < 3; ++d){
                    e(d) = values(i, j, k, e_idx + d, l);
                }
                CoVector<Real, 3> co_e, e_x_b; // E_i, (E cross B)_i
                co_e(ii) = gcov(ii, jj) * e(jj);
                e_x_b(ii) = sqrt_g * Base::epsilon(ii, jj, kk) * e(jj) * b(kk);
                v(ii) = gcont(ii, jj) * (1/xi) * (s(jj) - e_x_b(jj));
                for (size_t d = 0; d < 3; ++d){
                    values(i, j, k, e_idx + d, l) = co_e(d);
                }
            } else {
                const Real sb = s(ii) * b(ii); // s_i * b^i
                const Real bsq = gcov(ii, jj) * b(ii) * b(jj);
                Vector<Real, 3> s_up;
                s_up(ii) = gcont(ii, jj) * s(jj);
                v(ii) = (1/(xi + bsq)) * (s_up(ii) + sb/xi * b(ii));
            }
            for (size_t d = 0; d < 3; ++d){
                values(i, j, k, v_idx + d, l) = v(d);
            }
        }, l, IndexType{0, 0, 0});
    }
}

template<MHD Physics>
void BhacInterp<Physics>::fill_primitives(const DatFileReader& reader, const FArray4D<Real>& xi_all){
    const Real gm1_over_g = (reader.adiabatic_index() - 1) / reader.adiabatic_index();
    const bool has_lfac = reader.has_cell_centered("lfac");
    const bool has_rho = reader.has_cell_centered("rho");
    const bool has_p = reader.has_cell_centered("p");
    const int d_idx = this->cell_field_idx("d");
    const int lfac_idx = this->cell_field_idx("lfac");
    const int rho_idx = this->cell_field_idx("rho");
    const int p_idx = this->cell_field_idx("p");
    constexpr size_t v_idx = Base::V_FIELD_IDX();
    constexpr Idx<0> ii; constexpr Idx<1> jj;

    const auto sqrt_gamma = [this](const std::array<Real, 3>& x){
        return this->metric().sqrt_gdet(Coordinates<MKS3D, Real>{x});
    };
    FView5D<Real> values = this->tree_->values({0, 0, 0});
    const auto leaf_count = static_cast<int32_t>(this->tree_->grid()->leaf_count());
    for (int32_t l = 0; l < leaf_count; ++l){
        this->tree_->grid()->for_ijk_coords([&](const int i, const int j, const int k, const std::array<Real, 3>& center, const std::array<Real, 3>& dx){
            if (!has_lfac){
                MetricTensor<Real, MKS3D> gcov;
                this->metric().fill_gcov(gcov, Coordinates<MKS3D, Real>{barycenter(center, dx, sqrt_gamma)});
                Vector<Real, 3> v;
                for (size_t d = 0; d < 3; ++d){
                    v(d) = values(i, j, k, v_idx + d, l);
                }
                const Real vsq = gcov(ii, jj) * v(ii) * v(jj);
                values(i, j, k, lfac_idx, l) = 1/std::sqrt(1 - vsq);
            }
            // Clamped at 0: in cold gas ξ/Γ² ≈ ρ, and the subtraction can round to slightly below 0.
            // std::max keeps a NaN, so a bad cell is not hidden.
            const Real lfac = values(i, j, k, lfac_idx, l);
            if (!has_rho){
                values(i, j, k, rho_idx, l) = std::max(values(i, j, k, d_idx, l) / lfac, static_cast<Real>(0.0));
            }
            if (!has_p){
                const Real rho = values(i, j, k, rho_idx, l);
                values(i, j, k, p_idx, l) = std::max((xi_all(i, j, k, l) / (lfac * lfac) - rho) * gm1_over_g, static_cast<Real>(0.0));
            }
        }, l, IndexType{0, 0, 0});
    }
}


// ------------------------- Explicit instantiations -------------------------

template class BhacInterp<MHD::Ideal>;
template class BhacInterp<MHD::Resistive>;

