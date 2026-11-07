#pragma once

#include "coords/coords.hpp"
#include "linalg.hpp"
#include "ndspan/core/ndview.hpp"

namespace grel{


template<typename T, typename CoordSys>
class MetricTensor{
public:
    static constexpr size_t N = CoordSys::N;
    MetricTensor() = default;

    MetricTensor(const FArray2D<T, N, N>& matrix) : mat(matrix) {}

    MetricTensor(FView2D<T, N, N> matrix) : mat(matrix.data()) {}

    template<std::integral Int>
    const T& operator()(Int i, Int j) const {
        return mat(i, j);
    }

    template<std::integral Int>
    T& operator()(Int i, Int j){
        return mat(i, j);
    }

    auto& raw_matrix() & {
        return mat;
    }

    const auto& raw_matrix() const& {
        return mat;
    }

    auto&& raw_matrix() && {
        return std::move(mat);
    }

private:
    // Storing as column-major since many codes use this convention
    // and this way it can be directly passed here
    FArray2D<T, N, N> mat;
};


template<typename Derived, typename CoordSystem>
struct BaseMetric{

    using CoordSys = CoordSystem;

    template<typename T>
    using Coords = Coordinates<CoordSys, T>;

    static constexpr size_t N = CoordSys::N;

    // =========== MUST OVERRIDDE ===========

    /// @brief Get g_ij(x)
    template<typename T>
    void fill_gcov(MetricTensor<T, CoordSys>& out, const Coords<T>& x) const {
        static_assert(sizeof(T)==0, "Must override fill_gcov");
    }

    /*
    A derived fill_gcov hides this class's overload of g_ij(x'), so the derived class must also state

    using BaseMetric<Derived, CoordSys>::fill_gcov;
    */
    // ======================================

    template<typename T>
    void fill_gcont(MetricTensor<T, CoordSys>& out, const Coords<T>& x) const {
        MetricTensor<T, CoordSys> gcov;
        THIS->fill_gcov(gcov, x);
        linalg::invert_mat(out.raw_matrix(), gcov.raw_matrix());
    }

    /// @brief The absolute value of the determinant
    template<typename T>
    T gcov_det(const Coords<T>& x) const {
        MetricTensor<T, CoordSys> gcov;
        THIS->fill_gcov(gcov, x);
        return abs(linalg::detLU(gcov.raw_matrix()));
    }

    template<typename T>
    T sqrt_gdet(const Coords<T>& x) const {
        return sqrt(gcov_det(x));
    }

    /**
    @brief Get g_ij(x').
    @param out Matrix to fill with g_ij in the new coordinates
    @param dxdX The jacobian dx/dx' at the same point
    @param x The coordinates to compute g_ij(x) at, in the original coordinate system
    */
    template<typename T, typename NewCoordSys>
    void fill_gcov(
        MetricTensor<T, NewCoordSys>& out,
        const Jacobian<T, CoordSys, NewCoordSys>& dxdX,
        const Coordinates<CoordSys, T>& x) const {

        // get g_ij
        MetricTensor<T, CoordSys> gcov;
        THIS->fill_gcov(gcov, x);

        // out = J^T g J, in two N^3 steps. Every array is column-major, so the innermost loops only
        // walk contiguous columns: first tmp = g J, then out(mu, nu) = J(:, mu) . tmp(:, nu).
        FArray2D<T, N, N> tmp;
        tmp.fill(T(0));
        for (size_t nu = 0; nu < N; ++nu){
            for (size_t b = 0; b < N; ++b){
                const T r = dxdX(b, nu);
                for (size_t a = 0; a < N; ++a){
                    tmp(a, nu) += gcov(a, b) * r;
                }
            }
        }

        // Reusing gcov to compute g'cov.
        FArray2D<T, N, N>& gcov_prime = gcov.raw_matrix();
        for (size_t nu = 0; nu < N; ++nu){
            for (size_t mu = 0; mu < N; ++mu){
                T s{0};
                for (size_t a = 0; a < N; ++a){
                    s += dxdX(a, mu) * tmp(a, nu);
                }
                gcov_prime(mu, nu) = s;
            }
        }

        // Copy gcov_prime into `out`
        out.raw_matrix() = gcov_prime;
    }

};

} // namespace grel