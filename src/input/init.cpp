#include "input/init.hpp"
#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include "interp/BhacInterp.hpp"
#include "interp/em_interp.hpp"
#include "interp/utils.hpp"

#include <cmath>
#include <filesystem>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <odecraft/odecraft.hpp>
#include <tome/input.hpp>

using tome::ParameterInput;

namespace {


std::string str(const Real x){
    std::ostringstream out;
    out << x;
    return out.str();
}

// Throws std::invalid_argument(source: message) unless `ok`
void require(const bool ok, const std::string& source, const std::string& message){
    if (!ok){
        throw std::invalid_argument(source + ": " + message);
    }
}

bool positive(const Real x){
    return std::isfinite(x) && x > 0;
}

bool non_negative(const Real x){
    return std::isfinite(x) && x >= 0;
}

// A 3-vector parameter, `name` naming it in the error message
template<typename T>
std::array<T, 3> vector3(const std::vector<T>& v, const std::string& source, const std::string& name){
    require(v.size() == 3, source, name + " must have 3 entries, got " + std::to_string(v.size()));
    return {v[0], v[1], v[2]};
}

// The parameters of the ode solver of [section], validated. A literal, as ParameterInput takes no other keys
template<size_t N>
SolverParams read_solver(ParameterInput& pin, const std::string& source, const char (&section)[N]){
    SolverParams p;
    const std::string prefix = std::string(section) + ".";
    p.method = pin.get<std::string>({section, "method"});

    try{
        const ode::Steppers::Id id = ode::Steppers::getID(p.method);
        p.fixed_step = id == ode::Steppers::id<ode::tags::Euler> || id == ode::Steppers::id<ode::tags::RK4>;
    }
    catch (const std::invalid_argument& err){
        throw std::invalid_argument(source + ": " + prefix + "method: " + err.what());
    }

    if (p.fixed_step){
        // Checked with contains(), which does not mark them as used, so that they are reported here
        // as meaningless for this method, rather than by check_unused() as unknown parameters
        const ParameterInput::KeyPath adaptive_only[] = {
            {section, "rtol"}, {section, "atol"}, {section, "min_step"}, {section, "max_step"},};
        std::string given;
        for (const auto& key : adaptive_only){
            if (pin.contains(key)){
                given += (given.empty() ? "" : ", ") + key.str();
            }
        }
        require(given.empty(), source, given + " cannot be given for the fixed-step method " + p.method);

        p.first_step = pin.get<Real>({section, "first_step"}); // the step of the method
        require(positive(p.first_step), source,
                prefix + "first_step, the step of " + p.method + ", must be finite and positive, got " + str(p.first_step));
    } else {
        p.rtol = pin.get<Real>({section, "rtol"});
        p.atol = pin.get<Real>({section, "atol"});
        p.min_step = pin.get_or_add<Real>({section, "min_step"}, 0.0);
        p.max_step = pin.get_or_add<Real>({section, "max_step"}, 0.0);
        p.first_step = pin.get_or_add<Real>({section, "first_step"}, 0.0);

        require(positive(p.rtol), source, prefix + "rtol must be finite and positive, got " + str(p.rtol));
        require(non_negative(p.atol), source, prefix + "atol must be finite and non-negative, got " + str(p.atol));
        require(non_negative(p.min_step), source, prefix + "min_step must be finite and non-negative, got " + str(p.min_step));
        require(non_negative(p.max_step), source, prefix + "max_step must be finite and non-negative (0: no maximum), got " + str(p.max_step));
        require(p.max_step == 0 || p.max_step >= p.min_step, source,
                prefix + "max_step must be at least min_step, got " + str(p.max_step) + " < " + str(p.min_step));
        require(non_negative(p.first_step), source, prefix + "first_step must be finite and non-negative (0: automatic), got " + str(p.first_step));
    }
    return p;
}

} // namespace


oct::bhac::DatFileReader read_parameters(InParams& p, std::string_view filepath){
    const std::string source(filepath);
    ParameterInput pin{std::filesystem::path(filepath)};
    // ------- [io] -------
    p.datfile = pin.get<std::string>({"io", "datfile"});
    p.output = pin.get<std::string>({"io", "output"});
    p.wnames = pin.get<std::string>({"io", "wnames"});

    // ------- [grid] -------
    const std::vector<int> mesh = pin.get<std::vector<int>>({"grid", "mesh"});
    require(mesh.size() == 3, source, "grid.mesh must have 3 entries, got " + std::to_string(mesh.size()));
    for (size_t d = 0; d < 3; ++d){
        p.mesh[d] = mesh[d];
    }
    p.smin = pin.get<Real>({"grid", "xprobmin1"});
    p.smax = pin.get<Real>({"grid", "xprobmax1"});

    oct::bhac::DatFileReader reader(p.datfile, p.wnames, p.mesh, p.smin, p.smax);

    // ------- [grid.mks] ------
    p.h = pin.get<Real>({"grid", "mks", "h"});
    p.r0 = pin.get<Real>({"grid", "mks", "r0"});

    // ----- [integration] -----
    p.kerr_coords = pin.get<std::string>({"integration", "coordinates"});
    p.solver = read_solver(pin, source, "integration");
    p.step_count = pin.get<size_t>({"integration", "step_count"}); // a negative value cannot be read as size_t
    p.time = pin.get<Real>({"integration", "time"});
    p.r_min = pin.get_or_add<Real>({"integration", "r_min"}, geom::adm::event_horizon(reader.spin()));

    const Real grid_r_min = p.r0 + exp(reader.grid()->xmin()[0]);
    const Real grid_r_max = p.r0 + exp(reader.grid()->xmax()[0]);
    p.r_max = pin.get_or_add<Real>({"integration", "r_max"}, grid_r_max);

    // ----- [physics] -----
    p.q_over_m = pin.get<Real>({"physics", "q_over_m"});
    const std::string mhd = pin.get<std::string>({"physics", "mhd"});
    require(mhd == "ideal" || mhd == "resistive", source, "physics.mhd must be ideal or resistive, got '" + mhd + "'");
    p.mhd = (mhd == "ideal") ? oct::MHD::Ideal : oct::MHD::Resistive;

    // ----- [particle] -----
    p.position = vector3(pin.get<std::vector<Real>>({"particle", "position"}), source, "particle.position");
    p.velocity = vector3(pin.get<std::vector<Real>>({"particle", "velocity"}), source, "particle.velocity");

    // ----- [streamlines] -----
    StreamlineParams& lines = p.streamlines;
    lines.grid = vector3(pin.get<std::vector<int>>({"streamlines", "grid"}), source, "streamlines.grid");
    lines.r_min = pin.get_or_add<Real>({"streamlines", "r_min"}, grid_r_min);
    lines.r_max = pin.get_or_add<Real>({"streamlines", "r_max"}, grid_r_max);
    lines.min_length = pin.get<Real>({"streamlines", "min_length"});
    lines.max_length = pin.get<Real>({"streamlines", "max_length"});
    lines.ds = pin.get<Real>({"streamlines", "ds"});
    lines.solver = read_solver(pin, source, "streamlines");

    // ============ Validation ============

    require(!p.datfile.empty(), source, "io.datfile cannot be empty");
    require(!p.output.empty(), source, "io.output cannot be empty");
    require(!p.wnames.empty(), source, "io.wnames cannot be empty");

    for (size_t d = 0; d < 3; ++d){
        require(p.mesh[d] > 0, source, "grid.mesh entries must be positive, got " + std::to_string(p.mesh[d]));
    }
    require(std::isfinite(p.smin) && std::isfinite(p.smax) && p.smin < p.smax, source,
            "grid.xprobmin1 < grid.xprobmax1 is required, got " + str(p.smin) + " and " + str(p.smax));

    require(std::isfinite(p.h) && std::abs(p.h) < 1, source, "grid.mks.h must satisfy |h| < 1, got " + str(p.h));
    require(non_negative(p.r0), source, "grid.mks.r0 must be finite and non-negative, got " + str(p.r0));

    require(p.kerr_coords == "mks" || p.kerr_coords == "sks" || p.kerr_coords == "cks", source,
            "integration.coordinates must be mks, sks or cks, got '" + p.kerr_coords + "'");

    require(p.step_count >= 2, source, "integration.step_count, the number of stored samples including the initial and the final one, must be at least 2, got " + std::to_string(p.step_count));
    require(positive(p.time), source, "integration.time must be finite and positive, got " + str(p.time));

    // q_over_m: any value

    // Only the limits that hold for any spin: the spin is in the .dat file, not here. Whether the
    // position is inside the grid can only be checked once the grid is loaded.
    const auto& x = p.position;
    for (size_t d = 0; d < 3; ++d){
        require(std::isfinite(x[d]), source, "particle.position must be finite, got " + str(x[d]) + " at index " + std::to_string(d));
        require(std::isfinite(p.velocity[d]), source, "particle.velocity must be finite, got " + str(p.velocity[d]) + " at index " + std::to_string(d));
    }
    // position is (r, theta, phi_ks) in sks, whatever integration.coordinates is. r > r0 is needed for the
    // MKS grid, r = r0 + exp(s), and r0 >= 0 also excludes the singularity at r = 0
    require(x[0] > p.r0, source, "particle.position: r (sks) must be greater than grid.mks.r0 = " + str(p.r0) + ", got " + str(x[0]));
    if (p.kerr_coords == "cks"){
        require(x[1] >= 0 && x[1] <= std::numbers::pi, source, "particle.position: theta (sks) must be in [0, pi], got " + str(x[1]));
    } else {
        // The poles are coordinate singularities of sks and mks (g_phiphi = 0), but not of cks
        require(x[1] > 0 && x[1] < std::numbers::pi, source,
                "particle.position: theta (sks) must be in (0, pi) when integrating in " + p.kerr_coords + ", got " + str(x[1]));
    }
    // velocity is u_i (cks), whatever integration.coordinates is. Any covariant velocity u_i is valid, as
    // the Lorentz factor sqrt(1 + gamma^ij u_i u_j) >= 1 for any real u_i

    require(p.r_min > 0, source, "integration.r_min must be positive");
    require(p.r_max > p.r_min, source, "integration.r_max must be greater than integration.r_min");

    for (const int n : lines.grid){
        require(n >= 2, source, "streamlines.grid entries must be at least 2, got " + std::to_string(n));
    }
    require(lines.r_min >= grid_r_min && lines.r_max <= grid_r_max && lines.r_min < lines.r_max, source,
            "streamlines.r_min < streamlines.r_max is required, both in the grid, [" + str(grid_r_min) + ", " + str(grid_r_max)
            + "], got " + str(lines.r_min) + " and " + str(lines.r_max));
    require(non_negative(lines.min_length), source, "streamlines.min_length must be finite and non-negative, got " + str(lines.min_length));
    require(positive(lines.ds), source, "streamlines.ds must be finite and positive, got " + str(lines.ds));
    require(std::isfinite(lines.max_length) && lines.max_length > lines.ds, source,
            "streamlines.max_length must be finite and greater than streamlines.ds, got " + str(lines.max_length));
    require(lines.min_length < 2*lines.max_length, source,
            "streamlines.min_length must be less than 2*max_length, the longest a line can be, got " + str(lines.min_length));

    pin.check_unused();

    return reader;
}
