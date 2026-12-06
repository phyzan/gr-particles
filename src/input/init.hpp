#pragma once

#include "interp/BhacInterp.hpp"
#include "interp/em_interp.hpp"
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

    [particle]                   # initial conditions, in integration.coordinates
    position = [5.0, 0.1, 0.0]   # x^i: (x, y, z) in cks, (r, theta, phi_ks) in sks, (s, vartheta, phi_ks) in mks
    velocity = [0.0, 0.0, 0.0]   # u_i, the covariant spatial components of the 4-velocity
*/
struct InParams{

    // ----- [io] -----
    std::string datfile;
    std::string output;
    std::string wnames;

    // ----- [grid] -----
    std::array<int, 3> mesh{};
    double smin = 0; // xprobmin1
    double smax = 0; // xprobmax1

    // ----- [grid.mks] -----
    double h = 0;
    double r0 = 0;

    // ----- [integration] -----
    std::string kerr_coords;
    std::string method;
    bool fixed_step = false; // whether `method` takes fixed steps (Euler, RK4)
    double rtol = 0;
    double atol = 0;
    double min_step = 0;
    double max_step = 0;
    double first_step = 0;
    size_t step_count = 0;
    double time = 0;
    double r_min = 0;
    double r_max = 0;

    // ----- [physics] -----
    double q_over_m = 0;
    oct::MHD mhd = oct::MHD::Ideal;

    // ----- [particle] -----
    std::array<double, 3> position{}; // x^i, in kerr_coords
    std::array<double, 3> velocity{}; // u_i, covariant, in kerr_coords

};

/// @brief Reads and validates the parameters in the TOML file `filepath`.
/// @throws std::invalid_argument for an invalid value, rtol, atol, min_step or max_step given to a
/// fixed-step method, or an unknown method. std::runtime_error for a missing or unknown parameter.
oct::bhac::DatFileReader read_parameters(InParams& p, std::string_view filepath);
