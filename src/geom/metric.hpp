#pragma once

#include "coords/coords.hpp"
#include "linalg.hpp"

namespace grel{


template<typename Derived, typename CoordSystem>
struct BaseMetric{

    using CoordSys = CoordSystem;

    template<typename T>
    using Coords = Coordinates<CoordSys, T>;

    static constexpr size_t N = CoordSys::N;

    // =========== MUST OVERRIDDE ===========
    template<typename T>
    static void fill_gcov(FArray2D<T, N, N>& out, const Coords<T>& coords){
        static_assert(sizeof(T)==0, "Must override fill_gcov");
    }
    // ======================================

    template<typename T>
    static void fill_gcont(FArray2D<T, N, N>& out, const Coords<T>& coords){
        FArray2D<T, N, N> gcov;
        Derived::fill_gcov(gcov, coords);
        linalg::invert_mat(out, gcov);
    }

    template<typename T>
    static T gcov_det(const Coords<T>& coords){
        FArray2D<T, N, N> out;
        Derived::fill_gcov(out, coords);
        return linalg::detLU(out);
    }

};


template<typename T, typename Metric>
class LocalMetric{
public:
    static constexpr size_t N = Metric::N;

    using CoordSys = Metric::CoordSys;

    template<typename U>
    using Coords = Coordinates<CoordSys, U>;

    LocalMetric(const Coords<T>& coords) : coords_(coords) {
        Metric::fill_gcov(g_cov, coords);
    }

    template<typename NewCoordSys>
    void get_gcov(FArray2D<T, N, N>& out) const {
        using Transform = CoordTransform<CoordSys, NewCoordSys>;

        Coordinates<NewCoordSys, T> xprime;
        Transform::fill_xprime(xprime, coords_);

        FArray2D<T, N, N> jac;
        Transform::fill_jac(jac, xprime);

        // out = J^T g J, in two N^3 steps. Every array is column-major, so the innermost loops only
        // walk contiguous columns: first tmp = g J, then out(mu, nu) = J(:, mu) . tmp(:, nu).
        FArray2D<T, N, N> tmp;
        tmp.fill(T(0));
        for (size_t nu = 0; nu < N; ++nu){
            for (size_t b = 0; b < N; ++b){
                const T r = jac(b, nu);
                for (size_t a = 0; a < N; ++a){
                    tmp(a, nu) += g_cov(a, b) * r;
                }
            }
        }

        for (size_t nu = 0; nu < N; ++nu){
            for (size_t mu = 0; mu < N; ++mu){
                T s{0};
                for (size_t a = 0; a < N; ++a){
                    s += jac(a, mu) * tmp(a, nu);
                }
                out(mu, nu) = s;
            }
        }
    }

private:
    Coords<T> coords_;
    FArray2D<T, N, N> g_cov;
};

} // namespace grel