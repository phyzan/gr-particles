#include "output.hpp"


std::ostream& write_header(std::ostream& os, const InParams& params, const oct::bhac::DatFileReader& reader){
    os << "#Header\n";
    os << "spin = " << reader.spin() << "\n";
    return os;
}

std::ostream& write_trajectory(std::ostream& os, const std::vector<std::array<Real, 3>>& x){
    os << "\n";
    for (size_t d = 0; d < 3; ++d){
        for (const auto & xi : x){
            os << xi[d] << " ";
        }
        os << "\n";
    }
    return os;
}

std::ostream& write_log(std::ostream& out, const oct::bhac::DatFileReader& reader, const InParams& params){
    const std::array<int, 3> mb = reader.grid()->meshblock();
    const std::array<Real, 3> xmin = reader.grid()->xmin();
    const std::array<Real, 3> xmax = reader.grid()->xmax();

    geom::Coordinates<geom::MKS3D, Real> x_mks_min{xmin[0], xmin[1], xmin[2]};
    geom::Coordinates<geom::SKS3D, Real> x_sks_min;
    get_coords(x_sks_min, x_mks_min, reader.spin(), params.h, params.r0);

    geom::Coordinates<geom::MKS3D, Real> x_mks_max{xmax[0], xmax[1], xmax[2]};
    geom::Coordinates<geom::SKS3D, Real> x_sks_max;
    get_coords(x_sks_max, x_mks_max, reader.spin(), params.h, params.r0);

    out <<  "\n======= Initializing =======\n"
    <<  "file           = " << reader.datfile() << "\n"
    <<  "grid    (mks)  = " << "[" << xmin[0] << ", " << xmax[0] << "] x "
                        << "[" << xmin[1] << ", " << xmax[1] << "] x "
                        << "[" << xmin[2] << ", " << xmax[2] << "]\n"
    <<  "        (sks)  = " << "[" << x_sks_min[0] << ", " << x_sks_max[0] << "] x "
                        << "[" << x_sks_min[1] << ", " << x_sks_max[1] << "] x "
                        << "[" << x_sks_min[2] << ", " << x_sks_max[2] << "]\n"
    <<  "horizon (sks)  = " << geom::adm::event_horizon(reader.spin()) << "\n"
    <<  "spin           = " << reader.spin() << "\n"
    <<  "mxnest         = " << reader.grid()->mx_nest() << "\n"
    <<  "block          = " << "[" << mb[0] << ", " << mb[1] << ", " << mb[2] << "]\n"
    <<  "time           = " << reader.time() << " M\n"
    <<  "gamma          = " << reader.adiabatic_index()
    <<  "\n============================\n";

    return out;
}