#include "input/init.hpp"
#include <pusher/grid_to_native.hpp>
#include <interp/BhacInterp.hpp>
#include <odecraft/odecraft.hpp>
#include <stdexcept>


using SD = ode::contracts::VectorDescriptor<6>;

template<oct::MHD Physics>
ode::BoxedSolver<double, SD, ode::UtilPolicy::Virtual> get_integrator(const InParams& params){
    oct::bhac::DatFileReader reader(params.datfile, params.wnames, params.mesh, params.smin, params.smax);

    oct::bhac::BhacGridLoader<Physics> bhac_interp(reader, params.h, params.r0, true);

    auto get_it = [&](auto rhs){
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
        return ode::Steppers::make<ode::UtilPolicy::Virtual, SD>(
            id,
            std::move(rhs),
            0.0,
            q0,
            rtol_full, atol_full,
            params.min_step,
            params.max_step,
            params.first_step
        );
    };

    if (params.kerr_coords == "mks"){
        auto rhs = lorentz_force_from_grid<Physics>(bhac_interp, params.q_over_m);
        return get_it(rhs);
    } else if (params.kerr_coords == "cks"){
        const double alpha = bhac_interp.metric().alpha;
        auto rhs = lorentz_force_from_grid<Physics>(bhac_interp, adm::KerrCKS3D<double>{.alpha=alpha}, params.q_over_m, alpha, params.h, params.r0);
        return get_it(rhs);
    } else {
        // sks
        const double alpha = bhac_interp.metric().alpha;
        auto rhs = lorentz_force_from_grid<Physics>(bhac_interp, adm::KerrSKS3D<double>{.alpha=alpha}, params.q_over_m, params.h, params.r0);
        return get_it(rhs);
    }
    
    
}

int main(int argc, char** argv){
    InParams params;
    if (argc != 2){
        throw std::runtime_error("Exactly one argument must be provided, the path to the .toml input file");
    } else {
        std::string_view file(argv[1]);
        params = read_parameters(file);
    }

    ode::BoxedSolver<double, SD, ode::UtilPolicy::Virtual> integrator;

    if (params.mhd == oct::MHD::Ideal){
        integrator = get_integrator<oct::MHD::Ideal>(params);
    } else {
        integrator = get_integrator<oct::MHD::Resistive>(params);
    }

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
            success = integrator->do_advance_until(t_k);
            if (success){
                integrator->get_current_vector(q); // the state at t_k, interpolated if the solver stepped past it
                x_traj.push_back({q[0], q[1], q[2]});
            }
        }
    });

    if (!success){
        std::cout << "Integration did not succeed after " << wall_clock_time_ms << " ms." << "\nIntegration state:\n"; 
        integrator->show_state(std::cout) << "\n";
    } else {
        std::cout << "Integration succeeded in " << wall_clock_time_ms << " ms.";
    }

    return 0;
}