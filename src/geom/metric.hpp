#pragma once

#include "coords/coords.hpp"
#include "linalg.hpp"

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

    /// @brief g_ij f^i h^j on a covariant metric (or g^ij f_i h_j on a contravariant one)
    T contract_with(const std::array<T, N>& f_cont, const std::array<T, N>& g_cont) const {
        std::array<T, N> fcov;
        this->lower(fcov, f_cont);

        T res{0};
        for (size_t i = 0; i < N; ++i){
            res += fcov[i] * g_cont[i];
        }
        return res;
    }

    /// @brief f_i = g_ij f^j. Call on a covariant metric (from fill_gcov)
    void lower(std::array<T, N>& f_cov, const std::array<T, N>& f_cont) const {
        this->mat_vec(f_cov, f_cont);
    }

    /// @brief f^i = g^ij f_j. Call on a contravariant metric (from fill_gcont)
    void raise(std::array<T, N>& f_cont, const std::array<T, N>& f_cov) const {
        this->mat_vec(f_cont, f_cov);
    }

    const FArray2D<T, N, N>& raw_matrix() const {
        return mat;
    }

    FArray2D<T, N, N>& raw_matrix() {
        return mat;
    }

private:
    // out_i = mat_ij in_j. `out` is overwritten, so it must not alias `in`
    void mat_vec(std::array<T, N>& out, const std::array<T, N>& in) const {
        out.fill(T(0));
        // i fastest, to walk the column-major `mat` contiguously
        for_each<Fastest::Left>([&](const int i, const int j){
            out[i] += mat(i, j) * in[j];
        }, N, N);
    }

    // Storing as column-major since many codes use this convention
    // and this way it can be directly passed here
    FArray2D<T, N, N> mat;
};


template<typename Derived, typename T, typename CoordSystem>
struct BaseMetric{

    using CoordSys = CoordSystem;

    using Coords = Coordinates<CoordSys, T>;

    static constexpr size_t N = CoordSys::N;

    // =========== MUST OVERRIDDE ===========

    /// @brief Get g_ij(x)
    void fill_gcov(MetricTensor<T, CoordSys>& out, const Coords& x) const {
        static_assert(sizeof(T)==0, "Must override fill_gcov");
    }

    /*
    A derived fill_gcov hides this class's overload of g_ij(x'), so the derived class must also state

    using BaseMetric<Derived, CoordSys>::fill_gcov;
    */
    // ======================================

    void fill_gcont(MetricTensor<T, CoordSys>& out, const Coords& x) const {
        MetricTensor<T, CoordSys> gcov;
        THIS->fill_gcov(gcov, x);
        linalg::invert_mat(out.raw_matrix(), gcov.raw_matrix());
    }

    /// @brief The signed value of the determinant
    T gcov_det(const Coords& x) const {
        MetricTensor<T, CoordSys> gcov;
        THIS->fill_gcov(gcov, x);
        return linalg::detLU(gcov.raw_matrix());
    }

    /// @brief sqrt(|g|)
    T sqrt_gdet(const Coords& x) const {
        return sqrt(abs(THIS->gcov_det(x)));
    }

    /**
    @brief Get g_ij(x').
    @param out Matrix to fill with g_ij in the new coordinates
    @param dxdX The jacobian dx/dx' at the same point
    @param x The coordinates to compute g_ij(x) at, in the original coordinate system
    */
    template<typename NewCoordSys>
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