#include "diffeo/coordinates/KerrCoords.hpp"
#include "diffeo/coordinates/coordinates.hpp"
#include "diffeo/coordinates/transformations.hpp"
#include "diffeo/spacetimes/KerrBlackHole.hpp"
#include "input/init.hpp"
#include "interp/em_interp.hpp"
#include "odecraft/Events/Events.hpp"
#include <iostream>
#include <ostream>
#include <pusher/grid_to_native.hpp>
#include <interp/BhacInterp.hpp>
#include <odecraft/odecraft.hpp>
#include <stdexcept>


using SD = ode::contracts::VectorDescriptor<6>;


template<oct::MHD Physics>
struct PhysicsCase{};

using mhd_variant_t = std::variant<PhysicsCase<oct::MHD::Ideal>, PhysicsCase<oct::MHD::Resistive>>;
using coord_variant_t = std::variant<MKS3D, CKS3D, SKS3D>;

// f(rhs)
template<typename KerrCoordSys, oct::MHD Physics, typename Callable, typename EmInterp>
auto from_rhs(Callable&& f, const EmInterp& interp, const double q_over_m, const double alpha, const double h, const double r0){
    if constexpr (std::is_same_v<KerrCoordSys, MKS3D>) {
        return f(lorentz_force_from_grid<Physics>(interp, q_over_m));
    } else if constexpr (std::is_same_v<KerrCoordSys, SKS3D>) {
        return f(lorentz_force_from_grid<Physics>(interp, adm::KerrSKS3D<double>{{}, alpha}, q_over_m, alpha, h, r0)); // NOLINT(readability-trailing-comma): false positive on the base-class {}
    } else if constexpr (std::is_same_v<KerrCoordSys, CKS3D>){
        return f(lorentz_force_from_grid<Physics>(interp, adm::KerrCKS3D<double>{{}, alpha}, q_over_m, alpha, h, r0)); // NOLINT(readability-trailing-comma): false positive on the base-class {}
    } else {
        static_assert(sizeof(KerrCoordSys) == 0, "Kerr coordinate system not registered");
    }
}

template<oct::MHD Physics, typename KerrCoordSys>
ode::BoxedSolver<double, SD, ode::UtilPolicy::RichVirtual> get_integrator(const oct::bhac::DatFileReader& reader, const InParams& params){

    oct::bhac::BhacGridLoader<Physics> bhac_interp(reader, params.h, params.r0, true);

    const double alpha = reader.spin();
    const double h = params.h;
    const double r0 = params.r0;

    // ------- Reaching the inner radius event ------
    ode::BoxedEvent<double, State<double>> inner_event = ode::make_precise_event<double, State<double>>(
        "Inner radius",
        [rmin_sqr = params.r_min*params.r_min, alpha, h, r0](double /*t*/, const State<double>& q){
            Coordinates<KerrCoordSys, double> x{q[0], q[1], q[2]};
            const double rsq = kerr_radius_sqr(x, alpha, h, r0);
            return rsq - rmin_sqr;
        },
        1e-14, -1);
    
    ode::BoxedEvent<double, State<double>> outer_event = ode::make_precise_event<double, State<double>>(
        "Outer radius",
        [=, rmax_sqr = params.r_max*params.r_max](double /*t*/, const State<double>& q){
            Coordinates<KerrCoordSys, double> x{q[0], q[1], q[2]};
            const double rsq = kerr_radius_sqr(x, alpha, h, r0);
            return rsq - rmax_sqr;
        },
        1e-14, 1);

    return from_rhs<KerrCoordSys, Physics>(
        [&](auto rhs){
            const ode::Steppers::Id id = ode::Steppers::getID(params.method);

            std::array<double, 6> q0{
                params.position[0],
                params.position[1],
                params.position[2],
                params.velocity[0],
                params.velocity[1],
                params.velocity[2],
            };

            std::array<double, 6> rtol_full, atol_full;
            rtol_full.fill(params.rtol);
            atol_full.fill(params.atol);

            return ode::Steppers::make<ode::UtilPolicy::RichVirtual, SD>(
                id,
                std::move(rhs),
                0.0,
                q0,
                rtol_full, atol_full,
                params.min_step,
                params.max_step,
                params.first_step,
                1,
                ode::make_event_list<double, State<double>>(std::move(inner_event), std::move(outer_event))
            );
        },
        bhac_interp, params.q_over_m, alpha, h, r0);
}


std::ostream& write_log(std::ostream& out, const oct::bhac::DatFileReader& reader, const InParams& params){
    const std::array<int, 3> mb = reader.grid()->meshblock();
    const std::array<double, 3> xmin = reader.grid()->xmin();
    const std::array<double, 3> xmax = reader.grid()->xmax();

    Coordinates<MKS3D, double> x_mks_min{xmin[0], xmin[1], xmin[2]};
    Coordinates<SKS3D, double> x_sks_min;
    get_coords(x_sks_min, x_mks_min, reader.spin(), params.h, params.r0);

    Coordinates<MKS3D, double> x_mks_max{xmax[0], xmax[1], xmax[2]};
    Coordinates<SKS3D, double> x_sks_max;
    get_coords(x_sks_max, x_mks_max, reader.spin(), params.h, params.r0);

    out <<  "\n======= Initializing =======\n"
    <<  "file           = " << reader.datfile() << "\n"
    <<  "grid    (mks)  = " << "[" << xmin[0] << ", " << xmax[0] << "] x "
                        << "[" << xmin[1] << ", " << xmax[1] << "] x "
                        << "[" << xmin[2] << ", " << xmax[2] << "]\n"
    <<  "        (sks)  = " << "[" << x_sks_min[0] << ", " << x_sks_max[0] << "] x "
                        << "[" << x_sks_min[1] << ", " << x_sks_max[1] << "] x "
                        << "[" << x_sks_min[2] << ", " << x_sks_max[2] << "]\n"
    <<  "horizon (sks)  = " << adm::event_horizon(reader.spin()) << "\n"
    <<  "spin           = " << reader.spin() << "\n"
    <<  "mxnest         = " << reader.grid()->mx_nest() << "\n"
    <<  "block          = " << "[" << mb[0] << ", " << mb[1] << ", " << mb[2] << "]\n"
    <<  "time           = " << reader.time() << " M\n"
    <<  "gamma          = " << reader.adiabatic_index()
    <<  "\n============================\n";

    return out;
}

int main(int argc, char** argv){
    if (argc != 2){
        throw std::runtime_error("Exactly one argument must be provided, the path to the .toml input file");
    }
    std::string_view file(argv[1]);
    InParams params;
    oct::bhac::DatFileReader reader = read_parameters(params, file);

    write_log(std::cout, reader, params) << std::endl;

    mhd_variant_t mhd;
    if (params.mhd == oct::MHD::Ideal){
        mhd = PhysicsCase<oct::MHD::Ideal>{};
    } else {
        mhd = PhysicsCase<oct::MHD::Resistive>{};
    }

    coord_variant_t coord_t;
    if (params.kerr_coords == "mks"){
        coord_t = MKS3D{};
    } else if (params.kerr_coords == "sks"){
        coord_t = SKS3D{};
    } else { // cks3D
        coord_t = CKS3D{};
    }

    ode::BoxedSolver<double, SD, ode::UtilPolicy::RichVirtual> integrator = std::visit([&]<oct::MHD Physics, typename KerrCoordSys>(PhysicsCase<Physics> /**/, KerrCoordSys /**/){
        return get_integrator<Physics, KerrCoordSys>(reader, params);
    }, mhd, coord_t);

    // x(t_k) at t_k = time*k/(step_count - 1), k = 0, ..., step_count - 1: the initial and the final
    // position included. Stops at the first failed step, keeping only the samples computed until then.
    std::vector<std::array<double, 3>> x_traj;
    x_traj.reserve(params.step_count);
    x_traj.push_back(params.position);

    bool success = true;
    double wall_clock_time_ms = ode::timeit_ms([&](){
        std::array<double, 6> q;
        for (size_t k = 1; k < params.step_count && success; ++k){
            // t_k computed directly, not by adding up a step, so rounding does not accumulate.
            // k/(step_count - 1) is exactly 1 for the last sample, which is then at exactly `time`
            const double t_k = params.time * (static_cast<double>(k) / static_cast<double>(params.step_count - 1));
            integrator->do_advance_to_event(t_k);
            success = integrator->get_is_running() && !integrator->get_at_event();
            if (success){
                integrator->get_current_vector(q); // the state at t_k, interpolated if the solver stepped past it
                x_traj.push_back({q[0], q[1], q[2]});
            }
        }
    });

    Coordinates<SKS3D, double> x_sks;
    State<double> q;
    integrator->get_current_vector(q);
    std::visit([&]<typename KerrCoordSys>(KerrCoordSys /**/){
        if constexpr (std::is_same_v<KerrCoordSys, SKS3D>){
            x_sks = {q[0], q[1], q[2]};
        } else {
            Coordinates<KerrCoordSys, double> x{q[0], q[1], q[2]};
            get_coords(x_sks, x, reader.spin(), params.h, params.r0);
        }
    }, coord_t);

    if (!success){
        std::cout << "Integration terminated prematurely after " << wall_clock_time_ms << " ms." << "\nIntegration state:\n";
        integrator->show_state(std::cout) << "\n";
        std::cout << "Final position in Spherical Kerr-Schild (r, theta, phi) coordinates: ";
        std::cout << x_sks[0] << " " << x_sks[1] << " " << x_sks[2] << "\n";

        // State<double> qdot;
        // integrator->get_rhs(qdot, 0, q);
        // SD::console(std::cout, qdot);
    } else {
        std::cout << "Integration succeeded in " << wall_clock_time_ms << " ms.";
    }

    return 0;
}
