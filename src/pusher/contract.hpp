#pragma once

#include <array>
#include <cstddef>
#include <iomanip>
#include <ostream>
#include <tuple>
#include <type_traits>
#include <utility>
#include <odecraft/Contracts/DenseDescriptor.hpp>
#include "diffeo/coordinates/coordinates.hpp"
#include "diffeo/einsum/tensors.hpp"
#include "odecraft/Core/SolverFactory.hpp"

/// @brief The floating-point type of the particle pusher: the ODE state, the input parameters and the output
using Real = double;


/// @brief The phase-space state of a particle: its position x^i and its covariant 4-velocity u_i
template<typename T, typename CoordSys>
struct State{
    geom::Coordinates<CoordSys, T> x;
    geom::CoVector<T, 3> co_u;
};


/*
The odecraft state descriptor of a ParticleState, viewed as the flat 6-vector (x^0, x^1, x^2, u_0, u_1, u_2).

The Jacobian is the dense 6x6 matrix of VectorDescriptor<6>, J(i, j) = df_i/dq_j in that order. Its
linear algebra is reused by copying the states into std::array<S, 6> and back. The Jacobian fills
(for_each_column/for_each_row) cannot copy: the solvers write to the elements they get (e.g. the
finite differences perturb q_j in place before calling the rhs), so they walk the state through at().
*/
template<typename CoordSys>
struct ParticleDescriptor{

    static_assert(CoordSys::N == 3, "ParticleState holds 3 spatial coordinates");

    static constexpr size_t N = 6;

    template<typename T>
    using value_type = T;

    template<typename S>
    using state_type = State<S, CoordSys>;

    template<typename S>
    using array_type = std::array<S, N>;

    // The i-th element of the flat state: x^i for i < 3, u_{i-3} otherwise
    template<typename St>
    static decltype(auto) at(St&& state, size_t i){
        return (i < 3) ? state.x[i] : state.co_u(i - 3);
    }

    template<typename S>
    static array_type<S> to_array(const state_type<S>& state){
        array_type<S> out;
        for (size_t i = 0; i < N; ++i){
            out[i] = at(state, i);
        }
        return out;
    }

    template<typename S>
    static void from_array(state_type<S>& out, const array_type<S>& arr){
        for (size_t i = 0; i < N; ++i){
            at(out, i) = arr[i];
        }
    }

    template<typename T>
    static T norm_sqr(const value_type<T>& s){
        return s*s;
    }

    template<typename To, typename From>
    static void resize_like(state_type<To>& /*dst*/, const state_type<From>& /*ref*/){
        // static shape, do nothing
    }

    template<typename F, typename First, typename... Rest>
    static void for_each(F&& f, First&& proto, Rest&&... rest){
        // x first, then u: the same order as at()
        for (size_t d = 0; d < 3; ++d){
            f(proto.x[d], rest.x[d]...);
        }
        for (size_t d = 0; d < 3; ++d){
            f(proto.co_u(d), rest.co_u(d)...);
        }
    }

    template<typename F, typename V>
    static bool all_true(F&& f, const state_type<V>& state){
        for (size_t i = 0; i < N; ++i){
            if (!f(at(state, i))){
                return false;
            }
        }
        return true;
    }

    template<typename V>
    static std::ostream& console(std::ostream& out, const state_type<V>& state){
        // x^i on the first line, u_i on the second, in columns. The second line is indented to the
        // value column of odecraft's ShowState, which prints "\tq         : " before the state.
        // Width: sign, precision digits, '.', and an exponent up to "e-100"
        const auto w = static_cast<int>(out.precision()) + 7;
        const auto& x = state.x;
        const auto& u = state.co_u;
        out << std::setw(w) << x[0U] << " " << std::setw(w) << x[1U] << " " << std::setw(w) << x[2U] << "\n"
            << "\t            "
            << std::setw(w) << u(0) << " " << std::setw(w) << u(1) << " " << std::setw(w) << u(2);
        return out;
    }

    struct JD{

        using Base = typename ode::contracts::VectorDescriptor<N>::JD;

        template<typename S>
        using jacobian_matrix = typename Base::template jacobian_matrix<S>;

        template<typename S, typename From>
        static void resize_like(jacobian_matrix<S>& /*J*/, const state_type<From>& /*ref*/){
            // static shape, do nothing
        }

        template<typename F, typename V>
        static bool all_true(F&& f, const jacobian_matrix<V>& J){
            return Base::all_true(std::forward<F>(f), J);
        }

        // out = std::tie(J_0, J_1, ...): g(states[j]...) returns column j of every J_k as a tuple of states
        template<typename Prim, typename Sec, typename... J, typename... Q>
        static void for_each_column(Prim&& f, Sec&& g, std::tuple<J&...> out, Q&&... states){
            for (size_t j = 0; j < N; ++j){
                decltype(auto) cols_j = g(at(states, j)...);
                static_assert(std::tuple_size_v<std::remove_cvref_t<decltype(cols_j)>> == sizeof...(J), "g must return one column per matrix");
                [&]<size_t... k>(std::index_sequence<k...>){
                    (fill_column(f, std::get<k>(out), j, std::get<k>(cols_j)), ...);
                }(std::index_sequence_for<J...>{});
            }
        }

        // The same transposed: g(states[i]...) returns row i of every J_k
        template<typename Prim, typename Sec, typename... J, typename... Q>
        static void for_each_row(Prim&& f, Sec&& g, std::tuple<J&...> out, Q&&... states){
            for (size_t i = 0; i < N; ++i){
                decltype(auto) rows_i = g(at(states, i)...);
                static_assert(std::tuple_size_v<std::remove_cvref_t<decltype(rows_i)>> == sizeof...(J), "g must return one row per matrix");
                [&]<size_t... k>(std::index_sequence<k...>){
                    (fill_row(f, std::get<k>(out), i, std::get<k>(rows_i)), ...);
                }(std::index_sequence_for<J...>{});
            }
        }

        // out = c*src. out may be src.
        template<typename T>
        static void scale(jacobian_matrix<value_type<T>>& out, const T& c, const jacobian_matrix<value_type<T>>& src){
            Base::template scale<T>(out, c, src);
        }

        struct linalg{

            using pivots_type = typename Base::linalg::pivots_type;

            // out = J * v. out must not be v.
            template<typename T>
            static void dot(state_type<value_type<T>>& out, const jacobian_matrix<value_type<T>>& J, const state_type<value_type<T>>& v){
                array_type<value_type<T>> res;
                Base::linalg::template dot<T>(res, J, to_array(v));
                from_array(out, res);
            }

            // out += a*J*v. out must not be v.
            template<typename T>
            static void dot_add(state_type<value_type<T>>& out, const T& a, const jacobian_matrix<value_type<T>>& J, const state_type<value_type<T>>& v){
                array_type<value_type<T>> res = to_array(out);
                Base::linalg::template dot_add<T>(res, a, J, to_array(v));
                from_array(out, res);
            }

            // out = I - c*J. out may be J.
            template<typename T>
            static void identity_minus(jacobian_matrix<value_type<T>>& out, const T& c, const jacobian_matrix<value_type<T>>& J){
                Base::linalg::template identity_minus<T>(out, c, J);
            }

            template<typename T>
            static bool lu_factor(jacobian_matrix<value_type<T>>& A, pivots_type& piv){
                return Base::linalg::template lu_factor<T>(A, piv);
            }

            // x = A^-1 * b. x may be b.
            template<typename T>
            static void lu_solve(state_type<value_type<T>>& x, const jacobian_matrix<value_type<T>>& LU, const pivots_type& piv, const state_type<value_type<T>>& b){
                array_type<value_type<T>> res = to_array(b);
                Base::linalg::template lu_solve<T>(res, LU, piv, res);
                from_array(x, res);
            }
        };

    private:

        // f(J(i, j), col[i]) down column j
        template<typename Prim, typename S, typename V>
        static void fill_column(Prim& f, jacobian_matrix<S>& J, size_t j, const V& col){
            for (size_t i = 0; i < N; ++i){
                f(J(i, j), at(col, i));
            }
        }

        // f(J(i, j), row[j]) along row i
        template<typename Prim, typename S, typename V>
        static void fill_row(Prim& f, jacobian_matrix<S>& J, size_t i, const V& row){
            for (size_t j = 0; j < N; ++j){
                f(J(i, j), at(row, j));
            }
        }

    };

};

template<typename CoordSys>
using SD = ParticleDescriptor<CoordSys>;

template<typename CoordSys>
using Pusher = ode::BoxedSolver<Real, SD<CoordSys>, ode::UtilPolicy::RichVirtual>;