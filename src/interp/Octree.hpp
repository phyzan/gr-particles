#pragma once

#include <utils.hpp>

// e.g. (0, 0, 0) for cell-centered
//      (1, 0, 0) for face-centered in the x-direction
using IndexType = std::array<int, 3>; // Name stolen from AMReX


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


struct TopologicalGroup{
    IndexType topology; // ID of the TopologicalGroup
    std::vector<std::string> names; // names[var] = str
    std::vector<int> glob_idx; // glob_idx[var] = index in the global pool of variables in the initialization order
    FArray5D<double> values; // values(i, j, k, var, leaf) = double
};

// A field that a derived class adds on top of the file's fields
struct FieldId{
    std::string name;
    IndexType topology;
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

    int find_leaf(const std::array<double, 3> coords) const {
        const std::array<int, 3> nblk = nb();
        std::array<double, 3> q; // position in units of the root block width
        for (int d = 0; d < 3; ++d){
            q[d] = nblk[d] * (coords[d] - x_low[d]) / (x_high[d] - x_low[d]);
            if (!(q[d] >= 0.0 && q[d] < nblk[d])){ // half-open; also rejects NaN
                return -1;
            }
        }
        int node_idx = root_block_idx(static_cast<int>(q[0]), static_cast<int>(q[1]), static_cast<int>(q[2]));

        // descend...
        Node node = nodes[node_idx];
        while (!node.is_leaf()){
            int c = 0;
            for (int d = 0; d < 3; ++d){
                q[d] *= 2.0; // one level down: block width halves, q doubles (exact)
                c |= (static_cast<int>(q[d]) & 1) << d; // lowest bit of the block index = ic_d
            }
            node = nodes[node.child[c]];
        }
        return node.leaf;        
    }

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
    // ----------------------------------------------

    // octree layout
    FArray3D<int> root_block_idx; // node idx of each base block

    // octree data
    std::vector<Leaf> leaves; // depth-first, as stored
    std::vector<Node> nodes; // All tree nodes, including refined parents

    // Main 3D data for each variable in every leaf
    std::vector<TopologicalGroup> data; // For different IndexTypes
    size_t nvars;

private:


    // Interpolates every field at `coords` (trilinear, in code coordinates) into `worker`, ordered by global
    // field index, then calls func(worker.data()). Returns false, without calling func, if coords is outside the grid.
    template<typename F>
    bool apply_func(double* out, const std::array<double, 3> coords) const {
        const int leaf_idx = find_leaf(coords);
        if (leaf_idx == -1){
            return false;
        } else {
            const Leaf leaf = leaves[leaf_idx]; // Cheap to copy
            const std::array<double, 3> dxl = dx[leaf.amr_lvl];

            for (const TopologicalGroup& group : data){
                // The stencil and the weights depend only on the topology, so the whole group shares them
                const IndexType index_type = group.topology;
                std::array<std::array<int, 2>, 3> cell; // cell[d] = {lower, upper} index along d
                std::array<double, 3> w; // weight of the upper index along d
                for (int d = 0; d < 3; ++d){
                    const int n = nx[d] + index_type[d]; // stored points along d
                    const double t = (coords[d] - leaf.xmin[d]) / dxl[d] - 0.5 * (1 - index_type[d]); // in storage indices
                    const int lower = static_cast<int>(std::floor(t));
                    w[d] = t - lower;
                    // Clamped into the block: exact along face-centred directions, where both block faces are stored.
                    // Along cell-centred ones it holds the border value within half a cell of the block border,
                    // until there are ghost cells.
                    cell[d] = {std::clamp(lower, 0, n - 1), std::clamp(lower + 1, 0, n - 1)};
                }
                std::array<double, 8> weight; // corner c = (c & 1, (c >> 1) & 1, c >> 2)
                for (int c = 0; c < 8; ++c){
                    weight[c] = ((c & 1) ? w[0] : 1 - w[0]) * ((c & 2) ? w[1] : 1 - w[1]) * ((c & 4) ? w[2] : 1 - w[2]);
                }
                for (int q = 0; q < static_cast<int>(group.glob_idx.size()); ++q){
                    // TODO This might not be very cache-friendly.
                    // Maybe the group.values should be arranged differently
                    double res = 0.0;
                    for (int c = 0; c < 8; ++c){
                        res += weight[c] * group.values(cell[0][c & 1], cell[1][(c >> 1) & 1], cell[2][c >> 2], q, leaf_idx);
                    }
                    out[group.glob_idx[q]] = res;
                }
            }

            return true;
        }
    }

    
};



