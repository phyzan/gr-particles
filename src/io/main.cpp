#include <iostream>
#include <pusher/mks_odesys.hpp>
#include <interp/BhacInterp.hpp>
#include <odecraft/odecraft.hpp>


using SD = ode::contracts::VectorDescriptor<6>;

int main(){

    const double alpha = 0.9375;
    const double h = 0.35;
    const double r0 = 0.0;
    const double q_over_m = 1000000;
    const double rtol = 1e-12;
    const double atol = 1e-12;

    std::shared_ptr<oct::OctreeInterp> tree = std::make_shared<oct::bhac::BhacGridLoader>("/home/foivos/Documents/amrvac.par", "/home/foivos/Documents/data0607.dat", h, r0);

    const size_t v_idx = tree->field_idx("v^1");
    const size_t lfac_idx = tree->field_idx("lfac");

    std::vector<double> worker(tree->fields().size());

    double r = 5;
    double theta = 0.1;
    double phi = 0;

    Coordinates<SKS3D, double> x0_sks{r, theta, phi};
    Coordinates<MKS3D, double> x0_mks;

    get_coords(x0_mks, x0_sks, h, r0);

    tree->interp(worker.data(), x0_mks.data);

    const Vector<double, 3> v_x0 = {worker[v_idx], worker[v_idx+1], worker[v_idx+2]};
    const double lfac_x0 = worker[lfac_idx];

    constexpr Idx<0> I; constexpr Idx<1> J;

    adm::KerrMKS3D<double> metric_mks{.alpha=alpha, .h=h, .r0=r0};
    MetricTensor<double, MKS3D> gcov;
    metric_mks.fill_gcov(gcov, x0_mks);

    CoVector<double, 3> co_u_x0;
    co_u_x0(I) = lfac_x0 * gcov(I, J) * v_x0(J);

    Jacobian<double, CKS3D, MKS3D> jac;
    get_dxdX(jac, x0_mks, alpha, h, r0);
    const Jacobian<double, MKS3D, CKS3D> jac_inv = jac.inv();

    CoVector<double, 3> co_u_cks;
    co_u_cks(I) = jac_inv(J, I) * co_u_x0(J);

    Coordinates<CKS3D, double> x0_cks;
    get_coords(x0_cks, x0_mks, alpha, h, r0);

    std::array<double, 6> q0 = {
        x0_cks[0], x0_cks[1], x0_cks[2],
        co_u_cks(0), co_u_cks(1), co_u_cks(2),};

    
    std::array<double, 6> rtol_full = {rtol, rtol, rtol, rtol, rtol, rtol};
    std::array<double, 6> atol_full = {atol, atol, atol, atol, atol, atol};

    GRLorentz<double, adm::KerrCKS3D<double>, EMGetterMKSGrid> rhs = lorentz_force_from_mks_grid(tree, alpha, h, r0, q_over_m);

    ode::Steppers::Id id = ode::Steppers::getID("RK45");

    ode::BoxedSolver<double, SD, ode::UtilPolicy::Virtual> integrator =
        ode::Steppers::make<ode::UtilPolicy::Virtual, SD>(
            id,
            std::move(rhs),
            0.0,
            q0,
            rtol_full, atol_full
        );

    while (true){
        integrator->do_advance();
        integrator->show_state(std::cout);
        std::cin.get();
    }

    // ode::BoxedSolver<double, SD, ode::UtilPolicy::Virtual> integrator = ode::make_vsolver<SD>(
    //     ode::tags::RK45, OdeType ode, T t0, state_t<T, SD> q0, Args &&args...)
}