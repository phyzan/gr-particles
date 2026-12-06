#include <cstddef>
#include <diffeo/diffeo.hpp>
#include "input/init.hpp"
#include "interp/em_interp.hpp"
#include <fstream>
#include <iostream>
#include <ostream>
#include <pusher/grid_to_native.hpp>
#include <interp/BhacInterp.hpp>
#include <odecraft/odecraft.hpp>
#include <stdexcept>
#include <output/output.hpp>


using SD = ode::contracts::VectorDescriptor<6>;


template<oct::MHD Physics>
struct PhysicsCase{};

using mhd_variant_t = std::variant<PhysicsCase<oct::MHD::Ideal>, PhysicsCase<oct::MHD::Resistive>>;
using coord_variant_t = std::variant<MKS3D, CKS3D, SKS3D>;

// f(rhs)
template<typename KerrCoordSys, oct::MHD Physics, typename Callable, typename EmInterp>
auto from_rhs(Callable&& f, const EmInterp& interp, const Real q_over_m, const Real alpha, const Real h, const Real r0){
    if constexpr (std::is_same_v<KerrCoordSys, MKS3D>) {
        return f(lorentz_force_from_grid<Physics>(interp, q_over_m));
    } else if constexpr (std::is_same_v<KerrCoordSys, SKS3D>) {
        return f(lorentz_force_from_grid<Physics>(interp, adm::KerrSKS3D<Real>{{}, alpha}, q_over_m, alpha, h, r0)); // NOLINT(readability-trailing-comma): false positive on the base-class {}
    } else if constexpr (std::is_same_v<KerrCoordSys, CKS3D>){
        return f(lorentz_force_from_grid<Physics>(interp, adm::KerrCKS3D<Real>{{}, alpha}, q_over_m, alpha, h, r0)); // NOLINT(readability-trailing-comma): false positive on the base-class {}
    } else {
        static_assert(sizeof(KerrCoordSys) == 0, "Kerr coordinate system not registered");
    }
}

/**
 @brief The initial state (x^i, u_i) in KerrCoordSys, from params.position in SKS and params.velocity, the covariant u_i, in CKS.
 x = x(x_sks), and u_i = (dx_cks^j/dx^i) u_j^cks, as u is a covector
*/
template<typename KerrCoordSys>
State initial_state(const InParams& params, const Real alpha){
    const Coordinates<SKS3D, Real> x_sks{params.position[0], params.position[1], params.position[2]};
    Coordinates<KerrCoordSys, Real> x;
    if constexpr (std::is_same_v<KerrCoordSys, SKS3D>){
        x = x_sks;
    } else {
        get_coords(x, x_sks, alpha, params.h, params.r0);
    }
    
    const auto& u = params.velocity;
    CoVector<Real, 3> co_u = {u[0], u[1], u[2]}; // u_i in cks, then in KerrCoordSys
    if constexpr (!std::is_same_v<KerrCoordSys, CKS3D>){
        constexpr Idx<0> I; constexpr Idx<1> J;

        Jacobian<Real, CKS3D, KerrCoordSys> jac; // dx_cks/dx at x
        get_dxdX(jac, x, alpha, params.h, params.r0);

        const CoVector<Real, 3> co_u_cks = co_u;
        co_u(I) = jac(J, I) * co_u_cks(J);
    }
    return {x[0], x[1], x[2], co_u(0), co_u(1), co_u(2)};
}

template<oct::MHD Physics, typename KerrCoordSys>
oct::bhac::BhacGridLoader<Physics> set_integrator(ode::BoxedSolver<Real, SD, ode::UtilPolicy::RichVirtual>& out, const oct::bhac::DatFileReader& reader, const InParams& params){

    oct::bhac::BhacGridLoader<Physics> bhac_interp(reader, params.h, params.r0, true);

    const Real alpha = reader.spin();
    const Real h = params.h;
    const Real r0 = params.r0;

    // ------- Reaching the inner radius event ------
    ode::BoxedEvent<Real, State> inner_event = ode::make_precise_event<Real, State>(
        "Inner radius",
        [rmin_sqr = params.r_min*params.r_min, alpha, h, r0](Real /*t*/, const State& q){
            Coordinates<KerrCoordSys, Real> x{q[0], q[1], q[2]};
            const Real rsq = kerr_radius_sqr(x, alpha, h, r0);
            return rsq - rmin_sqr;
        },
        1e-14, -1);
    
    ode::BoxedEvent<Real, State> outer_event = ode::make_precise_event<Real, State>(
        "Outer radius",
        [=, rmax_sqr = params.r_max*params.r_max](Real /*t*/, const State& q){
            Coordinates<KerrCoordSys, Real> x{q[0], q[1], q[2]};
            const Real rsq = kerr_radius_sqr(x, alpha, h, r0);
            return rsq - rmax_sqr;
        },
        1e-14, 1);

    out = from_rhs<KerrCoordSys, Physics>(
        [&](auto rhs){
            const ode::Steppers::Id id = ode::Steppers::getID(params.method);

            const State q0 = initial_state<KerrCoordSys>(params, alpha);

            std::array<Real, 6> rtol_full, atol_full;
            rtol_full.fill(params.rtol);
            atol_full.fill(params.atol);

            return ode::Steppers::make<ode::UtilPolicy::RichVirtual, SD>(
                id,
                std::move(rhs),
                static_cast<Real>(0.0),
                q0,
                rtol_full, atol_full,
                params.min_step,
                params.max_step,
                params.first_step,
                1,
                ode::make_event_list<Real, State>(std::move(inner_event), std::move(outer_event))
            );
        },
        bhac_interp, params.q_over_m, alpha, h, r0);
    return bhac_interp;
}

template<typename Action>
std::ostream& perform_heavy_block(Action&& action, const char* pre_msg, const char* post_msg, std::ostream& os){
    os << "\n---------------------\n" << pre_msg << std::endl;
    action();
    os << post_msg << "\n---------------------\n" << std::endl;
    return os;
}

int main(int argc, char** argv){
    if (argc != 2){
        throw std::runtime_error("Exactly one argument must be provided, the path to the .toml input file");
    }
    std::string_view file(argv[1]);

    InParams params;
    std::unique_ptr<oct::bhac::DatFileReader> reader;
    perform_heavy_block([&](){
        reader = std::make_unique<oct::bhac::DatFileReader>(read_parameters(params, file));
    }, "Loading AMR tree from the .dat file", "AMR tree loaded!", std::cout);

    std::ofstream file_out(params.output);
    if (!file_out.is_open()){
        std::cerr << "Failed to open the output file '" << params.output << "'\n";
        return 1;
    }

    // ------- Getting physics/integration variants ------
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
    // ----------------------------------------------------

    write_log(std::cout, *reader, params) << std::endl;

    ode::BoxedSolver<Real, SD, ode::UtilPolicy::RichVirtual> integrator;
    perform_heavy_block([&](){
        std::visit([&]<oct::MHD Physics, typename KerrCoordSys>(PhysicsCase<Physics> /**/, KerrCoordSys /**/){
            // Unused for now, but explicitly written for visibility, for future use.
            [[maybe_unused]] oct::bhac::BhacGridLoader<Physics> bhac_interp = set_integrator<Physics, KerrCoordSys>(integrator, *reader, params);
        }, mhd, coord_t);
    }, "Interpolating 3D data", "Interpolation complete", std::cout);


    // x(t_k) at t_k = time*k/(step_count - 1), k = 0, ..., step_count - 1: the initial and the final
    // position included. Stops at the first failed step, keeping only the samples computed until then.
    std::vector<std::array<Real, 3>> x_traj;
    x_traj.reserve(params.step_count);
    const State& q0 = integrator->get_ics_vector();
    x_traj.push_back({q0[0], q0[1], q0[2]});

    double wall_clock_time_ms;

    perform_heavy_block([&](){
        wall_clock_time_ms = ode::timeit_ms([&](){
            for (size_t k = 1; k < params.step_count; ++k){
                // t_k computed directly, not by adding up a step, so rounding does not accumulate.
                // k/(step_count - 1) is exactly 1 for the last sample, which is then at exactly `time`
                const Real t_k = params.time * (static_cast<Real>(k) / static_cast<Real>(params.step_count - 1));
                integrator->do_advance_to_event(t_k);

                bool success = integrator->get_is_running() && !integrator->get_at_event();
                if (success){
                    std::array<Real, 6> q;
                    integrator->get_current_vector(q); // the state at t_k, interpolated if the solver stepped past it
                    x_traj.push_back({q[0], q[1], q[2]});
                } else {
                    break;
                }
            }
        });
    }, "Integrating trajectory", "Integration completed!", std::cout);

    Coordinates<SKS3D, Real> x_sks;
    State q;
    integrator->get_current_vector(q);
    std::visit([&]<typename KerrCoordSys>(KerrCoordSys /**/){
        if constexpr (std::is_same_v<KerrCoordSys, SKS3D>){
            x_sks = {q[0], q[1], q[2]};
        } else {
            Coordinates<KerrCoordSys, Real> x{q[0], q[1], q[2]};
            get_coords(x_sks, x, reader->spin(), params.h, params.r0);
        }
    }, coord_t);

    std::cout << "Integration wall clock time: " << wall_clock_time_ms << " ms." << "\nIntegration state:\n";
    integrator->show_state(std::cout) << "\n";
    std::cout << "Final position in Spherical Kerr-Schild (r, theta, phi) coordinates: ";
    std::cout << x_sks[0] << " " << x_sks[1] << " " << x_sks[2] << "\n";

    perform_heavy_block([&](){
        write_header(file_out, params, *reader);
        write_trajectory(file_out, x_traj);
    }, "Writing in the output file...", "Done!", std::cout);

    return 0;
}
