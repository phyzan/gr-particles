#pragma once


#include <array>
#include <bit>
#include <fstream>
#include <numbers>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <interp/Octree.hpp>


namespace oct::bhac{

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

} // namespace detail


class BhacGridLoader : public OctreeInterp{
    using Base = OctreeInterp;

public:

    // datfile: BHAC snapshot (.dat). parfile: the amrvac.par of the same run, which holds what the
    // .dat does not store: base resolution, domain, geometry and variable names.
    BhacGridLoader(const std::string& parfile, const std::string& datfile) : parfile_(parfile), datfile_(datfile),  par_(parfile) {
        if (!datfile.ends_with(".dat")){
            throw std::runtime_error("Expected .dat file from BHAC output");
        }
        // ---------- amrvac.par ----------
        const std::string geometry = par_.str("typeaxial", "slab");
        if (geometry != "slab" && geometry != "spherical"){
            throw std::runtime_error("Unsupported typeaxial '" + geometry + "' in " + parfile);
        }
        std::ifstream file = this->init_grid();

        // Adds the cell-centered fields and the face-centered magnetic field
        this->read_datfile_fields();

        // Adding the rest of the cell-centered variables
        // which are derived from the ones in the dat file, but are not there
        this->add_field("rho", {0, 0, 0});
        this->add_field("p", {0, 0, 0});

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
        this->fill_group([&](FView5D<double> data){
            for (int b = 0; b < static_cast<int>(data.shape(4)); ++b){
                file.seekg(b * block_bytes);
                detail::read_raw(file, data.ptr(0, 0, 0, 0, b), ncells_ * nw_);
            }
        }, {0, 0, 0});

        // ------------- Fill staggered data ---------------
        // BHAC pads each face array to (nx+1)^3, with an unused index 0 in its cell-centred
        // directions (cell c is stored at c + 1), so the faces are copied over.
        const std::array<int, 3> mb = this->grid()->meshblock();
        std::vector<double> faces(this->nfaces_);
        const FView3D<const double> ws(faces.data(), mb[0] + 1, mb[1] + 1, mb[2] + 1);

        for (int s = 0; s < this->nws_; ++s){
            IndexType tp{}; // Zero-initialized
            tp[s] = 1;

            this->fill_group([&](FView5D<double> data){
                for (int b = 0; b < static_cast<int>(data.shape(4)); ++b){
                    file.seekg(b * block_bytes + cell_bytes + s * face_bytes);
                    detail::read_raw(file, faces.data(), faces.size());
                    ndspan::for_each<ndspan::Fastest::Left>(
                        [&](const int i, const int j, const int k){
                            data(i, j, k, 0, b) = ws(i + 1 - tp[0], j + 1 - tp[1], k + 1 - tp[2]); // bs(s+1) is var 0
                        }, data.shape(0), data.shape(1), data.shape(2));
                }
            }, tp);
        }
        if (!file){
            throw std::runtime_error("Failed reading " + datfile);
        }


        // =============== 3-velocity v^i =================
        

        // ==========================================================

        // ==================== Electric field ======================

        if (!rmhd) {
            // Use the cell-centered b1 b2 b3 to derive the electric field
        }
        



        // ==========================================================
    }

    double time() const {
        return time_;
    }


private:

    // Initialized the grid and the member values of this class
    std::ifstream init_grid(){
        const std::string& datfile = this->datfile_;
        
        std::array<int, 3> mesh;
        std::array<double, 3> x_low, x_high;
        for (int d = 0; d < 3; ++d){
            const std::string n = std::to_string(d + 1);
            // TODO The 2*pi rescaling should be taken care of carefully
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
        auto meshblock = detail::read_raw<std::array<int, 3>>(file); // the eqpar values after it are not needed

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

    std::string parfile_;
    std::string datfile_;
    detail::Namelist par_;
    double time_; // simulation time of the snapshot
    int nw_, nws_, npar_;
    size_t ncells_;
    size_t nfaces_;


};

} // namespace oct::bhac

// TODO Optimize cache locality, maybe by rearranging the order
// that data is stored in a topological group.
// Maybe (i, j, k, var, block) -> (var, i, j, k, block)