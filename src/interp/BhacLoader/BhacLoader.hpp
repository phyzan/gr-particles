#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <fstream>
#include <limits>
#include <numbers>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <interp/Octree.hpp>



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


class BhacGridLoader : public Grid{
public:
    // datfile: BHAC snapshot (.dat). parfile: the amrvac.par of the same run, which holds what the
    // .dat does not store: base resolution, domain, geometry and variable names.
    BhacGridLoader(const std::string& datfile, const std::string& parfile) : BhacGridLoader(datfile, parfile, {}) {}

    double time() const {
        return time_;
    }

protected:
    // Derived classes can pass extra fields (e.g. {{"p", {0, 0, 0}}}). They are added after the file's
    // fields, to the group of their topology, and the derived class must fill them out (they start as NaN).
    BhacGridLoader(const std::string& datfile, const std::string& parfile,
                   const std::vector<FieldId>& extra_fields) {
        if (!datfile.ends_with(".dat")){
            throw std::runtime_error("Expected .dat file from BHAC output");
        }

        // ---------- amrvac.par ----------
        const detail::Namelist par(parfile);
        const std::string geometry = par.str("typeaxial", "slab");
        if (geometry != "slab" && geometry != "spherical"){
            throw std::runtime_error("Unsupported typeaxial '" + geometry + "' in " + parfile);
        }
        for (int d = 0; d < 3; ++d){
            const std::string n = std::to_string(d + 1);
            const double scale = (geometry == "spherical" && d > 0) ? 2 * std::numbers::pi : 1.0; // as BHAC does
            base_res[d] = par.integer("nxlone" + n);
            x_low[d] = scale * par.real("xprobmin" + n);
            x_high[d] = scale * par.real("xprobmax" + n);
        }
        std::vector<std::string> wnames; // the file's cell-centred variables, in file order
        std::istringstream wnames_list(par.str("wnames"));
        for (std::string name; wnames_list >> name;){
            wnames.push_back(name);
        }

        // ---------- trailer: [nx(3) | eqpar(npar) | nleafs levmax ndim ndir nw nws npar it | t] ----------
        std::ifstream file(datfile, std::ios::binary | std::ios::ate);
        if (!file){
            throw std::runtime_error("Cannot open " + datfile);
        }
        const auto file_size = static_cast<size_t>(file.tellg());

        file.seekg(-40, std::ios::end);
        const auto [nleafs, levmax, ndim, ndir, nw, nws, npar, it] = detail::read_raw<std::array<int, 8>>(file);
        time_ = detail::read_raw<double>(file);
        if (!file || ndim != 3 || ndir != 3 || nleafs < 1 || levmax < 1 || nw < 1 || (nws != 0 && nws != 3) || npar < 0){ // nws = 3 with staggered B
            throw std::runtime_error(datfile + " is not a valid 3D BHAC snapshot");
        }
        if (nw != static_cast<int>(wnames.size())){
            throw std::runtime_error(datfile + " has nw = " + std::to_string(nw) + ", but wnames in " + parfile + " lists " + std::to_string(wnames.size()));
        }

        const size_t trailer = 40 + 4 * 3 + 8 * static_cast<size_t>(npar);
        if (file_size < trailer){
            throw std::runtime_error(datfile + " is truncated");
        }
        file.seekg(-static_cast<std::streamoff>(trailer), std::ios::end);
        nx = detail::read_raw<std::array<int, 3>>(file); // the eqpar values after it are not needed

        // ---------- the file size must match the header exactly ----------
        const size_t ncells = static_cast<size_t>(nx[0]) * nx[1] * nx[2];
        const size_t nfaces = static_cast<size_t>(nx[0] + 1) * (nx[1] + 1) * (nx[2] + 1);
        const size_t data_bytes = 8 * (ncells * nw + nfaces * nws) * nleafs;
        if (file_size < data_bytes + trailer || (file_size - data_bytes - trailer) % 4 != 0){
            throw std::runtime_error("Size of " + datfile + " does not match its header (corrupted or truncated?)");
        }
        const size_t nnodes = (file_size - data_bytes - trailer) / 4;

        // ---------- per-level geometry ----------
        max_amr_lvl_ = levmax - 1;
        std::array<int, 3> nb{};
        for (int d = 0; d < 3; ++d){
            if (nx[d] < 1 || base_res[d] % nx[d] != 0){
                throw std::runtime_error("nxlone" + std::to_string(d + 1) + " in " + parfile + " is not a multiple of the block size");
            }
            nb[d] = base_res[d] / nx[d];
        }
        dx.resize(levmax);
        for (int lvl = 0; lvl < levmax; ++lvl){
            for (int d = 0; d < 3; ++d){
                dx[lvl][d] = (x_high[d] - x_low[d]) / base_res[d] / (1 << lvl);
            }
        }

        // ---------- forest: one int per node, depth-first, nonzero = leaf ----------
        std::vector<int> is_leaf(nnodes);
        file.seekg(static_cast<std::streamoff>(data_bytes));
        detail::read_raw(file, is_leaf.data(), nnodes);

        nodes.resize(nnodes); // nodes[n] <-> is_leaf[n]
        leaves.reserve(nleafs);
        root_block_idx.resize(nb[0], nb[1], nb[2]);
        size_t next = 0;
        for (int k = 0; k < nb[2]; ++k){ // roots in Fortran loop order, i fastest (SFC_ON_BASE undefined)
            for (int j = 0; j < nb[1]; ++j){
                for (int i = 0; i < nb[0]; ++i){
                    root_block_idx(i, j, k) = build_subtree(is_leaf, next, 0, {i, j, k});
                }
            }
        }
        if (next != nnodes || leaves.size() != static_cast<size_t>(nleafs)){
            throw std::runtime_error("Forest of " + datfile + " does not match its header");
        }

        // ---------- fields, grouped by topology ----------
        // Groups are created in order of first appearance, so data[0] starts with the file's
        // cell-centred fields (in file order) and data[1 + s] with bs(s+1)
        for (const std::string& name : wnames){
            add_field(name, {0, 0, 0});
        }
        for (int s = 0; s < nws; ++s){
            IndexType topology{0, 0, 0};
            topology[s] = 1; // bs(s+1) sits on the faces normal to direction s
            add_field("bs" + std::to_string(s + 1), topology); // BHAC's staggered indices bs1_, bs2_, bs3_
        }
        for (const FieldId& field : extra_fields){
            add_field(field.name, field.topology);
        }
        size_t nfields = 0;
        for (TopologicalGroup& group : data){
            const IndexType& t = group.topology;
            group.values.resize(nx[0] + t[0], nx[1] + t[1], nx[2] + t[2], group.names.size(), leaves.size());
            std::fill_n(group.values.data(), group.values.size(), std::numeric_limits<double>::quiet_NaN()); // extra fields stay NaN until filled
            nfields += group.names.size();
        }
        nvars = nfields;

        // ---------- leaf blocks, in file order: [cells (nx, nw)][faces (nx+1, nws)] ----------
        // The cells are read straight into data[0]. BHAC pads each face array to (nx+1)^3, with an unused
        // index 0 in its cell-centred directions (cell c is stored at c + 1), so the faces are copied over.
        std::vector<double> faces(nfaces * nws);
        const ndspan::View<double, ndspan::Layout::F, 0, 0, 0, 0> ws(faces.data(), nx[0] + 1, nx[1] + 1, nx[2] + 1, nws);
        file.seekg(0);
        for (int b = 0; b < nleafs; ++b){
            detail::read_raw(file, data[0].values.ptr(0, 0, 0, 0, b), ncells * nw);
            detail::read_raw(file, faces.data(), faces.size());
            for (int s = 0; s < nws; ++s){
                const IndexType& t = data[1 + s].topology;
                FArray5D<double>& bs = data[1 + s].values;
                for (int k = 0; k < nx[2] + t[2]; ++k){
                    for (int j = 0; j < nx[1] + t[1]; ++j){
                        for (int i = 0; i < nx[0] + t[0]; ++i){
                            bs(i, j, k, 0, b) = ws(i + 1 - t[0], j + 1 - t[1], k + 1 - t[2], s);
                        }
                    }
                }
            }
        }
        if (!file){
            throw std::runtime_error("Failed reading " + datfile);
        }
    }

    double time_; // simulation time of the snapshot

private:

    // Builds the subtree whose depth-first flags start at is_leaf[next], returns its node index
    int build_subtree(const std::vector<int>& is_leaf, size_t& next, int lvl, const std::array<int, 3>& idx){
        const size_t n = next++;
        if (is_leaf.at(n) != 0){
            std::array<double, 3> xmin{};
            for (int d = 0; d < 3; ++d){
                xmin[d] = x_low[d] + idx[d] * nx[d] * dx.at(lvl)[d];
            }
            nodes[n].leaf = static_cast<int>(leaves.size());
            leaves.push_back({.amr_lvl=lvl, .block_idx=idx, .xmin=xmin});
        } else {
            for (int c = 0; c < 8; ++c){ // c = ic1 + 2*ic2 + 4*ic3
                nodes[n].child[c] = build_subtree(is_leaf, next, lvl + 1, {2 * idx[0] + (c & 1), 2 * idx[1] + ((c >> 1) & 1), 2 * idx[2] + (c >> 2)});
            }
        }
        return static_cast<int>(n);
    }

    // Adds a field to the group of its topology (creating the group if needed), with the next global index
    void add_field(const std::string& name, const IndexType& topology){
        if (std::ranges::any_of(topology, [](int t){ return t != 0 && t != 1; })){
            throw std::runtime_error("Topology of '" + name + "' must be 0 (cell-centred) or 1 (face-centred) in each direction");
        }
        int glob_idx = 0; // number of fields added so far
        for (const TopologicalGroup& g : data){
            if (std::ranges::find(g.names, name) != g.names.end()){
                throw std::runtime_error("Duplicate field name '" + name + "'");
            }
            glob_idx += static_cast<int>(g.names.size());
        }
        auto group = std::ranges::find(data, topology, &TopologicalGroup::topology);
        if (group == data.end()){
            group = data.emplace(data.end());
            group->topology = topology;
        }
        group->names.push_back(name);
        group->glob_idx.push_back(glob_idx);
    }

};
