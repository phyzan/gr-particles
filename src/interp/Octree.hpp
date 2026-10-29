#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>
#include "../../external/odecraft/external/ndspan/include/ndspan/ndspan.hpp"

template<typename T, size_t M=0, size_t N=0, size_t K=0>
using FArray3D = ndspan::Array<T, ndspan::Allocation::Auto, ndspan::Layout::F, M, N, K>;

template<typename T>
using FArray5D = ndspan::Array<T, ndspan::Allocation::Auto, ndspan::Layout::F, 0, 0, 0, 0, 0>;

struct Leaf{
    int amr_lvl; // 0...max_lvl (e.g. 0...2 for mxnest = 3, where mxnext = 1 means no AMR)
    std::array<int, 3> block_idx; // 0-based, converted from BHAC's 1-based
    std::array<double, 3> xmin; // lower corner, code-coordinates
};

struct Node{
    int leaf = -1; //Leaf idx, or -1 if refined
    std::array<int, 8> child = {-1, -1, -1, -1, -1, -1, -1, -1}; // column-major, // c = ic1 + 2*ic2 + 4*ic3

    bool is_leaf() const { return leaf >= 0;}
};



class Grid{
    /*
    Base class, leaving all data member uninitialized.
    Since each simulation code dumps the simulation data in
    a different way, a derived class can be made for that specific
    file type/format, and its their responsibility to fill out
    all (protected) data members.
    */
public:

    int max_amr_lvl() const {
        // <= mxnest - 1
        return max_amr_lvl_;
    }

    std::array<int, 3> nb() const {
        const size_t* shape = root_block_idx.shape();
        return {static_cast<int>(shape[0]), static_cast<int>(shape[1]), static_cast<int>(shape[2])};
    }

    Grid(const Grid&) = delete;
    Grid& operator=(const Grid&) = delete;
protected:
    Grid() = default;
    Grid(Grid&&) = default;
    Grid& operator=(Grid&&) = default;
    ~Grid() = default;
    
    int max_amr_lvl_;

    // ---------- Domain ---------
    std::array<int, 3> base_res; // e.g. 96 48 48
    std::array<double, 3> x_low;
    std::array<double, 3> x_high;
    // ---------------------------

    // ---------- Shared per-level data ----------
    std::vector<std::array<double, 3>> dx; //cell size per refinement level
    //--------------------------------------------

    // --------- Shared per leaf-block data ---------
    std::array<int, 3> nx; // resolution
    // (int -> name) map for 3D data 4-th index
    std::vector<std::string> var_names; // 3D quantities stored in each cell, e.g. "lfac"
    std::vector<std::string> svar_names; // same, but for staggered fields
    // (name -> int) reverse map
    std::unordered_map<std::string, int> var_idx;
    std::unordered_map<std::string, int> svar_idx;
    // ----------------------------------------------

    // octree layout
    FArray3D<int> root_block_idx; // node idx of each base block

    // octree data
    std::vector<Leaf> leaves; // depth-first, as stored
    std::vector<Node> nodes; // All tree nodes, including refined parents

    // Main 3D data
    FArray5D<double> data; // data(i, j, k, var, leaf), i varies faster
    FArray5D<double> sdata; // same, for staggered fields. Each dim ranges +1 compared to `data`
};



