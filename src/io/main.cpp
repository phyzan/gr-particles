#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>

#include <pusher/mks_odesys.hpp>
#include <interp/BhacInterp.hpp>
#include <odecraft/odecraft.hpp>


using SD = ode::contracts::VectorDescriptor<6>;

int main(int argc, char** argv){

    if (argc != 2){
        std::cerr << "Usage: " << argv[0] << " <file.dat>\n";
        return 1;
    }
    constexpr oct::MHD Physics = oct::MHD::Ideal;

    // ---------------- Snapshot, as in its amrvac.par ----------------
    const std::string datfile = argv[1];
    const std::array<int, 3> base_mesh = {96, 48, 48}; // nxlone1, nxlone2, nxlone3
    const std::string wnames = "d s1 s2 s3 tau b1 b2 b3 Ds dtr1 lfac xi";
    const double smin = 0.19325; // xprobmin1
    const double smax = 6.214608; // xprobmax1
    const double h = 0.35;
    const double r0 = 0.0;

    const double q_over_m = 1000000;
    const double rtol = 1e-12;
    const double atol = 1e-12;

    std::shared_ptr<oct::EMInterpolator<Physics, adm::KerrMKS3D<double>>> tree =
        std::make_shared<oct::bhac::BhacGridLoader<Physics>>(datfile, wnames, base_mesh, smin, smax, h, r0, true);

    const adm::KerrMKS3D<double>& metric_mks = tree->metric();
    const double alpha = metric_mks.alpha;

    // ---------------- Initial conditions: comoving with the fluid ----------------
    const double r = 5;
    const double theta = 0.1;
    const double phi = 0;

    const Coordinates<SKS3D, double> x0_sks{r, theta, phi};
    Coordinates<MKS3D, double> x0_mks;
    get_coords(x0_mks, x0_sks, h, r0);

    Vector<double, 3> b_x0, v_x0;
    if (!tree->interp_bv(b_x0, v_x0, x0_mks)){
        std::cerr << "The initial position is outside the grid\n";
        return 1;
    }

    constexpr Idx<0> I; constexpr Idx<1> J;

    MetricTensor<double, MKS3D> gcov;
    metric_mks.fill_gcov(gcov, x0_mks);

    const double vsq = gcov(I, J) * v_x0(I) * v_x0(J);
    if (!(vsq < 1)){ // possible between cell centers, as v^i is interpolated
        std::cerr << "The interpolated fluid velocity is superluminal at the initial position\n";
        return 1;
    }
    const double lfac_x0 = 1/std::sqrt(1 - vsq);

    CoVector<double, 3> co_u_mks;
    co_u_mks(I) = lfac_x0 * gcov(I, J) * v_x0(J);

    Jacobian<double, CKS3D, MKS3D> jac;
    get_dxdX(jac, x0_mks, alpha, h, r0);
    const Jacobian<double, MKS3D, CKS3D> jac_inv = jac.inv();

    CoVector<double, 3> co_u_cks;
    co_u_cks(I) = jac_inv(J, I) * co_u_mks(J);

    Coordinates<CKS3D, double> x0_cks;
    get_coords(x0_cks, x0_mks, alpha, h, r0);

    const std::array<double, 6> q0 = {
        x0_cks[0], x0_cks[1], x0_cks[2],
        co_u_cks(0), co_u_cks(1), co_u_cks(2)};

    std::array<double, 6> rtol_full, atol_full;
    rtol_full.fill(rtol);
    atol_full.fill(atol);

    // ---------------- Integration ----------------
    auto rhs = lorentz_force_from_mks_grid<Physics>(tree, q_over_m);

    const ode::Steppers::Id id = ode::Steppers::getID("RK45");

    ode::BoxedSolver<double, SD, ode::UtilPolicy::Virtual> integrator =
        ode::Steppers::make<ode::UtilPolicy::Virtual, SD>(
            id,
            std::move(rhs),
            0.0,
            q0,
            rtol_full, atol_full
        );

    // Enter advances one step. Stops at the end of the input, or when the solver does (e.g. outside the grid)

    while (true){
        integrator->show_state(std::cout);
        if (std::cin.get() == std::char_traits<char>::eof()){
            return 0;
        }
        for (int i = 0; i<100000; ++i){
            integrator->do_advance();
        }

    }
}
