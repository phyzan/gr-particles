#pragma once

#include "interp/BhacInterp.hpp"
#include "interp/em_interp.hpp"
#include "interp/utils.hpp"
#include <array>
#include <cstddef>
#include <string>
#include <string_view>

/*
The run's parameters, as read_parameters() reads them from a TOML file:

    [io]
    datfile = "/path/to/file.dat"
    output = "/path/to/file"
    wnames = "d s1 s2 s3 tau b1 b2 b3 Ds dtr1 lfac xi"   # as in BHAC's amrvac.par

    [grid]
    mesh = [96, 48, 48]          # domain_nx1, domain_nx2, domain_nx3
    xprobmin1 = 0.19325
    xprobmax1 = 6.214608

    [grid.mks]
    h = 0.35
    r0 = 0.0

    [integration]
    coordinates = "cks"          # mks, sks or cks
    method = "RK45"
    rtol = 1e-12                 # adaptive methods only, required
    atol = 1e-12                 # adaptive methods only, required
    min_step = 0.0               # adaptive methods only, optional (0: no minimum)
    max_step = 0.0               # adaptive methods only, optional (0: no maximum)
    first_step = 0.0             # adaptive: optional (0: automatic). Fixed-step (Euler, RK4): the step, required
    step_count = 1000            # samples stored, at t = 0, ..., time (evenly spaced, both ends included), >= 2
    time = 1.0
    r_min = 2
    r_max = 300

    [physics]
    q_over_m = 1e6
    mhd = "ideal"                # or "resistive"

    [particle]                   # initial conditions, whatever integration.coordinates is
    position = [5.0, 0.1, 0.0]   # x^i in sks: (r, theta, phi_ks)
    velocity = [0.0, 0.0, 0.0]   # u_i in cks: the covariant spatial components (u_x, u_y, u_z) of the 4-velocity

    [streamlines]                # of the magnetic field. Lengths are in mks: along (log(r - r0), vartheta, phi_ks)
    grid = [30, 30, 30]          # points of the seeding grid along (s, vartheta, phi_ks), >= 2 each
    r_min = 1.5                  # sks, optional (default: the inner edge of the grid)
    r_max = 30                   # sks, optional (default: the outer edge of the grid)
    min_length = 1.0             # shorter lines are dropped
    max_length = 10.0            # of a line, to each side of its seed
    ds = 0.05                    # the distance between the stored points of a line
    method = "RK45"              # this and the ones below: as in [integration]
    rtol = 1e-6
    atol = 1e-6
    min_step = 0.0
    max_step = 0.0
    first_step = 0.0
*/

using oct::Real;

// The parameters of an ode solver, the same in every section that has one
struct SolverParams{
    std::string method;
    bool fixed_step = false; // whether `method` takes fixed steps (Euler, RK4)
    Real rtol = 0;
    Real atol = 0;
    Real min_step = 0;
    Real max_step = 0;
    Real first_step = 0;
};

struct StreamlineParams{
    std::array<int, 3> grid{};
    Real r_min = 0; // sks
    Real r_max = 0; // sks
    Real min_length = 0;
    Real max_length = 0;
    Real ds = 0;
    SolverParams solver;
};

struct InParams{

    // ----- [io] -----
    std::string datfile;
    std::string output;
    std::string wnames;

    // ----- [grid] -----
    std::array<int, 3> mesh{};
    Real smin = 0; // xprobmin1
    Real smax = 0; // xprobmax1

    // ----- [grid.mks] -----
    Real h = 0;
    Real r0 = 0;

    // ----- [integration] -----
    std::string kerr_coords;
    SolverParams solver;
    size_t step_count = 0;
    Real time = 0;
    Real r_min = 0;
    Real r_max = 0;

    // ----- [physics] -----
    Real q_over_m = 0;
    oct::MHD mhd = oct::MHD::Ideal;

    // ----- [particle] -----
    std::array<Real, 3> position{}; // x^i in sks: (r, theta, phi_ks), whatever kerr_coords is
    std::array<Real, 3> velocity{}; // u_i, covariant, in cks: (u_x, u_y, u_z), whatever kerr_coords is

    // ----- [streamlines] -----
    StreamlineParams streamlines;

};

/// @brief Reads and validates the parameters in the TOML file `filepath`.
/// @throws std::invalid_argument for an invalid value, rtol, atol, min_step or max_step given to a
/// fixed-step method, or an unknown method. std::runtime_error for a missing or unknown parameter.
oct::bhac::DatFileReader read_parameters(InParams& p, std::string_view filepath);
