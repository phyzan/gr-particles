#include <cstddef>
#include <fstream>
#include <iostream>
#include <ostream>
#include <stdexcept>
#include <variant>
#include <pusher/grid_to_native.hpp>
#include <interp/BhacInterp.hpp>
#include <odecraft/odecraft.hpp>
#include <diffeo/diffeo.hpp>
#include <output/output.hpp>


template<oct::MHD Physics>
struct PhysicsCase{};

using mhd_variant_t = std::variant<PhysicsCase<oct::MHD::Ideal>, PhysicsCase<oct::MHD::Resistive>>;
using coord_variant_t = std::variant<MKS3D, CKS3D, SKS3D>;

template<typename Action>
std::ostream& perform_heavy_block(Action&& action, const char* pre_msg, const char* post_msg, std::ostream& os){
    os << "\n---------------------\n" << pre_msg << std::endl;
    action();
    os << post_msg << "\n---------------------\n" << std::endl;
    return os;
}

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
State<Real, KerrCoordSys> initial_state(const InParams& params, const Real alpha){
    const Coordinates<SKS3D, Real> x_sks{params.position[0], params.position[1], params.position[2]};
    State<Real, KerrCoordSys> res;
    if constexpr (std::is_same_v<KerrCoordSys, SKS3D>){
        res.x = x_sks;
    } else {
        get_coords(res.x, x_sks, alpha, params.h, params.r0);
    }
    
    const auto& u = params.velocity;
    res.co_u = {u[0], u[1], u[2]}; // u_i in cks, then in KerrCoordSys
    if constexpr (!std::is_same_v<KerrCoordSys, CKS3D>){
        constexpr Idx<0> I; constexpr Idx<1> J;

        Jacobian<Real, CKS3D, KerrCoordSys> jac; // dx_cks/dx at x
        get_dxdX(jac, res.x, alpha, params.h, params.r0);

        const CoVector<Real, 3> co_u_cks = res.co_u;
        res.co_u(I) = jac(J, I) * co_u_cks(J);
    }
    return res;
}

template<oct::MHD Physics, typename KerrCoordSys>
Pusher<KerrCoordSys> get_pusher(const oct::bhac::BhacInterp<Physics>& bhac_interp, const InParams& params, const Real alpha){
    
    const Real h = params.h;
    const Real r0 = params.r0;

    // ------- Reaching the inner radius event ------
    ode::BoxedEvent<Real, State<Real, KerrCoordSys>> inner_event = ode::make_precise_event<Real, State<Real, KerrCoordSys>>(
        "Inner radius",
        [rmin_sqr = params.r_min*params.r_min, alpha, h, r0](Real /*t*/, const State<Real, KerrCoordSys>& q){
            const Real rsq = kerr_radius_sqr(q.x, alpha, h, r0);
            return rsq - rmin_sqr;
        },
        1e-14, -1);
    
    ode::BoxedEvent<Real, State<Real, KerrCoordSys>> outer_event = ode::make_precise_event<Real, State<Real, KerrCoordSys>>(
        "Outer radius",
        [=, rmax_sqr = params.r_max*params.r_max](Real /*t*/, const State<Real, KerrCoordSys>& q){

            const Real rsq = kerr_radius_sqr(q.x, alpha, h, r0);
            return rsq - rmax_sqr;
        },
        1e-14, 1);

    return from_rhs<KerrCoordSys, Physics>(
        [&](auto rhs){
            const ode::Steppers::Id id = ode::Steppers::getID(params.method);

            const State<Real, KerrCoordSys> q0 = initial_state<KerrCoordSys>(params, alpha);

            // rtol weighs the size of each coordinate, so it is a State, and atol bounds the
            // errors, displacements, so it is an RhsState
            State<Real, KerrCoordSys> rtol_full;
            RhsState<Real, KerrCoordSys> atol_full;
            rtol_full.x.data.fill(params.rtol);
            rtol_full.co_u.fastor().fill(params.rtol);
            atol_full.xdot.fastor().fill(params.atol);
            atol_full.co_udot.fastor().fill(params.atol);

            return ode::Steppers::make<ode::UtilPolicy::RichVirtual, SD<KerrCoordSys>>(
                id,
                std::move(rhs),
                static_cast<Real>(0.0),
                q0,
                rtol_full, atol_full,
                params.min_step,
                params.max_step,
                params.first_step,
                1,
                ode::make_event_list<Real, State<Real, KerrCoordSys>>(std::move(inner_event), std::move(outer_event))
            );
        },
        bhac_interp, params.q_over_m, alpha, h, r0);
}

template<typename KerrCoordSys>
std::ostream& integrate(std::ostream& out, Pusher<KerrCoordSys>& pusher, const InParams& params, const Real alpha){
    // x(t_k) at t_k = time*k/(step_count - 1), k = 0, ..., step_count - 1: the initial and the final
    // position included. Stops at the first failed step, keeping only the samples computed until then.
    std::vector<Coordinates<CKS3D, Real>> orbit_cks; // storing in cks
    orbit_cks.reserve(params.step_count);

    Coordinates<CKS3D, Real> x_cks;
    get_coords(x_cks, pusher->get_ics_vector().x, alpha, params.h, params.r0);
    orbit_cks.push_back(x_cks);

    double wall_clock_time_ms;

    perform_heavy_block([&](){
        wall_clock_time_ms = ode::timeit_ms([&](){
            for (size_t k = 1; k < params.step_count; ++k){
                // t_k computed directly, not by adding up a step, so rounding does not accumulate.
                // k/(step_count - 1) is exactly 1 for the last sample, which is then at exactly `time`
                const Real t_k = params.time * (static_cast<Real>(k) / static_cast<Real>(params.step_count - 1));
                pusher->do_advance_to_event(t_k);

                bool success = pusher->get_is_running() && !pusher->get_at_event();
                if (success){
                    State<Real, KerrCoordSys> q;
                    pusher->get_current_vector(q); // the state at t_k, interpolated if the solver stepped past it

                    get_coords(x_cks, q.x, alpha, params.h, params.r0);
                    orbit_cks.push_back(x_cks);
                } else {
                    break;
                }
            }
        });
    }, "Integrating trajectory", "Integration completed!", std::cout);

    write_trajectory(out, orbit_cks);

    std::cout << "Integration wall clock time: " << wall_clock_time_ms << " ms." << "\nIntegration state:\n";
    pusher->show_state(std::cout) << "\n";
    return out;
}

template<oct::MHD Physics, typename KerrCoordSys>
int template_main(std::ostream& out, const oct::bhac::DatFileReader& reader, const InParams& params){

    // ----- Interpolate 3D data -----
    std::unique_ptr<oct::bhac::BhacInterp<Physics>> bhac_interp;
    perform_heavy_block([&](){
        bhac_interp = std::make_unique<oct::bhac::BhacInterp<Physics>>(reader, params.h, params.r0, true);
    }, "Interpolating 3D data", "Interpolation complete", std::cout);


    // ------ Integrate trajectory ------

    Pusher<KerrCoordSys> pusher = get_pusher<Physics, KerrCoordSys>(*bhac_interp, params, reader.spin());
    integrate<KerrCoordSys>(out, pusher, params, reader.spin());

    return 0;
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
    } else {
        write_header(file_out, params, *reader);
        file_out << "\n#Data";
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

    return std::visit([&]<typename KerrCoordSys, oct::MHD Physics>(KerrCoordSys /**/, PhysicsCase<Physics> /**/){
        return template_main<Physics, KerrCoordSys>(file_out, *reader, params);
    }, coord_t, mhd);
}


/*
TODO

change the input.toml:
Instead of taking a single particle,
take two seed numbers: one for particles and one for magnetic lines
integrate multiple lines with the magnetic seed
integrate multiple particles with the particle seed

for the output file, use a mutex for parallel integration and thread-safe writing.
*/