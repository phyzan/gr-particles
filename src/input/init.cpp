#include "input/init.hpp"
#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include "interp/BhacInterp.hpp"
#include "interp/em_interp.hpp"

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

std::string str(const double x){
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

bool positive(const double x){
    return std::isfinite(x) && x > 0;
}

bool non_negative(const double x){
    return std::isfinite(x) && x >= 0;
}

// A 3-vector parameter, `name` naming it in the error message
std::array<double, 3> vector3(const std::vector<double>& v, const std::string& source, const std::string& name){
    require(v.size() == 3, source, name + " must have 3 entries, got " + std::to_string(v.size()));
    return {v[0], v[1], v[2]};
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
    p.smin = pin.get<double>({"grid", "xprobmin1"});
    p.smax = pin.get<double>({"grid", "xprobmax1"});

    oct::bhac::DatFileReader reader(p.datfile, p.wnames, p.mesh, p.smin, p.smax);

    // ------- [grid.mks] ------
    p.h = pin.get<double>({"grid", "mks", "h"});
    p.r0 = pin.get<double>({"grid", "mks", "r0"});

    // ----- [integration] -----
    p.kerr_coords = pin.get<std::string>({"integration", "coordinates"});
    p.method = pin.get<std::string>({"integration", "method"});

    try{
        const ode::Steppers::Id id = ode::Steppers::getID(p.method);
        p.fixed_step = id == ode::Steppers::id<ode::tags::Euler> || id == ode::Steppers::id<ode::tags::RK4>;
    }
    catch (const std::invalid_argument& err){
        throw std::invalid_argument(source + ": integration.method: " + err.what());
    }

    if (p.fixed_step){
        // Checked with contains(), which does not mark them as used, so that they are reported here
        // as meaningless for this method, rather than by check_unused() as unknown parameters
        const ParameterInput::KeyPath adaptive_only[] = {
            {"integration", "rtol"}, {"integration", "atol"}, {"integration", "min_step"}, {"integration", "max_step"},};
        std::string given;
        for (const auto& key : adaptive_only){
            if (pin.contains(key)){
                given += (given.empty() ? "" : ", ") + key.str();
            }
        }
        require(given.empty(), source, given + " cannot be given for the fixed-step method " + p.method);

        p.first_step = pin.get<double>({"integration", "first_step"}); // the step of the method
    }else{
        p.rtol = pin.get<double>({"integration", "rtol"});
        p.atol = pin.get<double>({"integration", "atol"});
        p.min_step = pin.get_or_add<double>({"integration", "min_step"}, 0.0);
        p.max_step = pin.get_or_add<double>({"integration", "max_step"}, 0.0);
        p.first_step = pin.get_or_add<double>({"integration", "first_step"}, 0.0);
    }

    p.step_count = pin.get<size_t>({"integration", "step_count"}); // a negative value cannot be read as size_t
    p.time = pin.get<double>({"integration", "time"});
    p.r_min = pin.get_or_add<double>({"integration", "r_min"}, geom::adm::event_horizon(reader.spin()));

    const double smax = reader.grid()->xmax()[0];
    const double rmax = p.r0 + exp(smax);
    p.r_max = pin.get_or_add<double>({"integration", "r_max"}, rmax);


    // ----- [physics] -----
    p.q_over_m = pin.get<double>({"physics", "q_over_m"});
    const std::string mhd = pin.get<std::string>({"physics", "mhd"});
    require(mhd == "ideal" || mhd == "resistive", source, "physics.mhd must be ideal or resistive, got '" + mhd + "'");
    p.mhd = (mhd == "ideal") ? oct::MHD::Ideal : oct::MHD::Resistive;

    // ----- [particle] -----
    p.position = vector3(pin.get<std::vector<double>>({"particle", "position"}), source, "particle.position");
    p.velocity = vector3(pin.get<std::vector<double>>({"particle", "velocity"}), source, "particle.velocity");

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

    if (p.fixed_step){
        require(positive(p.first_step), source,
                "integration.first_step, the step of " + p.method + ", must be finite and positive, got " + str(p.first_step));
    }
    else{
        require(positive(p.rtol), source, "integration.rtol must be finite and positive, got " + str(p.rtol));
        require(non_negative(p.atol), source, "integration.atol must be finite and non-negative, got " + str(p.atol));
        require(non_negative(p.min_step), source, "integration.min_step must be finite and non-negative, got " + str(p.min_step));
        require(non_negative(p.max_step), source, "integration.max_step must be finite and non-negative (0: no maximum), got " + str(p.max_step));
        require(p.max_step == 0 || p.max_step >= p.min_step, source,
                "integration.max_step must be at least min_step, got " + str(p.max_step) + " < " + str(p.min_step));
        require(non_negative(p.first_step), source, "integration.first_step must be finite and non-negative (0: automatic), got " + str(p.first_step));
    }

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
    if (p.kerr_coords == "sks"){
        // (r, theta, phi_ks): r = 0 is the singularity, and the poles are coordinate singularities (g_phiphi = 0)
        require(x[0] > 0, source, "particle.position: r must be positive in sks, got " + str(x[0]));
        require(x[1] > 0 && x[1] < std::numbers::pi, source, "particle.position: theta must be in (0, pi) in sks, got " + str(x[1]));
    }
    else if (p.kerr_coords == "mks"){
        // (s, vartheta, phi_ks), with r = r0 + exp(s) > r0 for any s, and vartheta = 0, pi on the poles
        require(x[1] > 0 && x[1] < std::numbers::pi, source, "particle.position: vartheta must be in (0, pi) in mks, got " + str(x[1]));
    }
    // cks (x, y, z): the ring singularity depends on the spin. Any covariant velocity u_i is valid, as
    // the Lorentz factor sqrt(1 + gamma^ij u_i u_j) >= 1 for any real u_i

    require(p.r_min > 0, source, "integration.r_min must be positive");
    require(p.r_max > p.r_min, source, "integration.r_max must be greater than integration.r_min");

    pin.check_unused();

    return reader;
}
