#pragma once

#include "input/init.hpp"
#include "interp/BhacInterp.hpp"
#include <ostream>
#include <vector>

std::ostream& write_log(std::ostream& out, const oct::bhac::DatFileReader& reader, const InParams& params);

std::ostream& write_header(std::ostream& os, const InParams& params, const oct::bhac::DatFileReader& reader);

template<typename CoordSys>
std::ostream& write_trajectory(std::ostream& os, const std::vector<geom::Coordinates<CoordSys, Real>>& x){
    os << "\n";
    for (size_t d = 0; d < 3; ++d){
        for (const auto & xi : x){
            os << xi[d] << " ";
        }
        os << "\n";
    }
    return os;
}

/// @brief A '#Streamlines' section, with the lines one after the other: each as a trajectory, with an empty line in between
template<typename CoordSys>
std::ostream& write_streamlines(std::ostream& os, const std::vector<std::vector<geom::Coordinates<CoordSys, Real>>>& lines){
    os << "\n#Streamlines";
    for (const auto& line : lines){
        write_trajectory(os, line);
    }
    return os;
}
