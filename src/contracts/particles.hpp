#pragma once

#include <array>
#include <cstddef>
#include <iomanip>
#include <ostream>
#include <tuple>
#include <type_traits>
#include <utility>
#include <odecraft/Contracts/DenseDescriptor.hpp>
#include <diffeo/diffeo.hpp>


/// @brief The phase-space state of a particle: its position x^i and its covariant 4-velocity u_i
template<typename T, typename CoordSys>
struct State{
    geom::Coordinates<CoordSys, T> x;
    geom::CoVector<T, 3> co_u;
};


/// @brief The rate of a State, the rhs of its ode: dx^i/dt, a vector, and du_i/dt, a covector.
/// Its components are in the coordinate basis of CoordSys, so it belongs to that system's States.
template<typename T, typename CoordSys>
struct RhsState{
    geom::Vector<T, 3> xdot;
    geom::CoVector<T, 3> co_udot;
};


/*
The odecraft system descriptor of a particle: its states are State, points of phase space, and its
rhs-states RhsState, their rates. Both are viewed as the flat 6-vector
(x^0, x^1, x^2, u_0, u_1, u_2), and get_x/get_u reach the members of either, so one loop walks any
mix of them.

The Jacobian is the dense 6x6 matrix of VectorDescriptor<6>, J(i, j) = df_i/dq_j in that order. Its
linear algebra is reused by copying the states and rhs-states into std::array<S, 6> and back. The Jacobian
fills (for_each_column/for_each_row) cannot copy: the solvers write to the elements they get (e.g.
the finite differences perturb q_j in place before calling the rhs), so they walk the states through
at().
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
    using rhs_type = RhsState<S, CoordSys>;

    template<typename S>
    using array_type = std::array<S, N>;

private:

    // ------------------------------
    template<typename T>
    static const T& get_x(const state_type<T>& q, size_t d){
        return q.x[d];
    }

    template<typename T>
    static T& get_x(state_type<T>& q, size_t d){
        return q.x[d];
    }

    template<typename T>
    static const T& get_x(const rhs_type<T>& q, size_t d){
        return q.xdot[d];
    }

    template<typename T>
    static T& get_x(rhs_type<T>& q, size_t d){
        return q.xdot[d];
    }

    template<typename T>
    static const T& get_u(const state_type<T>& q, size_t d){
        return q.co_u[d];
    }

    template<typename T>
    static T& get_u(state_type<T>& q, size_t d){
        return q.co_u[d];
    }

    template<typename T>
    static const T& get_u(const rhs_type<T>& q, size_t d){
        return q.co_udot[d];
    }

    template<typename T>
    static T& get_u(rhs_type<T>& q, size_t d){
        return q.co_udot[d];
    }
    // --------------------------------

    // f(get_x(q, d)...) for each d, then f(get_u(q, d)...): the same order as at()
    template<typename F, typename... Q>
    static void each(F& f, Q&... q){
        for (size_t d = 0; d < 3; ++d){
            f(get_x(q, d)...);
        }
        for (size_t d = 0; d < 3; ++d){
            f(get_u(q, d)...);
        }
    }

    // The descriptor of the states (Type = State) or of the rhs-states (Type = RhsState)
    template<template<typename, typename> class Type>
    struct PartDescriptor{

        template<typename S>
        using state_type = Type<S, CoordSys>;

        template<typename To, typename From>
        static void resize_like(state_type<To>& /*dst*/, const state_type<From>& /*ref*/){
            // static shape, do nothing
        }

        template<typename F, typename First, typename... Rest>
        static void for_each(F&& f, First&& proto, Rest&&... rest){
            each(f, proto, rest...);
        }

        template<typename F, typename First, typename... Rest>
        static bool all_true(F&& f, First&& proto, Rest&&... rest){
            for (size_t i = 0; i < N; ++i){
                if (!f(at(proto, i), at(rest, i)...)){
                    return false;
                }
            }
            return true;
        }

        template<typename V>
        static std::ostream& console(std::ostream& out, const state_type<V>& state){
            // x on the first line, u on the second, in columns. The second line is indented to the
            // value column of odecraft's ShowState, which prints "\tq         : " before the state.
            // Width: sign, precision digits, '.', and an exponent up to "e-100"
            const auto w = static_cast<int>(out.precision()) + 7;
            out << std::setw(w) << get_x(state, 0) << " " << std::setw(w) << get_x(state, 1) << " " << std::setw(w) << get_x(state, 2) << "\n"
                << "\t            "
                << std::setw(w) << get_u(state, 0) << " " << std::setw(w) << get_u(state, 1) << " " << std::setw(w) << get_u(state, 2);
            return out;
        }
    };

public:

    using state_dtor = PartDescriptor<State>;
    using rhs_dtor = PartDescriptor<RhsState>;

    // The i-th element of a state or an rhs-state: x^i for i < 3, u_{i-3} otherwise
    template<typename Q>
    static decltype(auto) at(Q&& q, size_t i){
        return (i < 3) ? get_x(q, i) : get_u(q, i - 3);
    }

    // Of a state or an rhs-state, as at()
    template<typename Q>
    static auto to_array(const Q& v){
        array_type<std::remove_cvref_t<decltype(at(v, 0))>> out;
        for (size_t i = 0; i < N; ++i){
            out[i] = at(v, i);
        }
        return out;
    }

    template<typename Q, typename S>
    static void from_array(Q& out, const array_type<S>& arr){
        for (size_t i = 0; i < N; ++i){
            at(out, i) = arr[i];
        }
    }

    template<typename T>
    static T norm_sqr(const value_type<T>& s){
        return s*s;
    }

    // States and rhs-states together, e.g. y_new = y + h*f
    template<typename F, typename SP, typename RP, typename... Q, typename... R>
    static void mixed_for_each(F&& f, SP&& state_proto, RP&& rhs_proto, std::tuple<Q...> states, std::tuple<R...> rhs_states){
        std::apply([&](auto&... q){
            std::apply([&](auto&... r){
                each(f, state_proto, q..., rhs_proto, r...);
            }, rhs_states);
        }, states);
    }

    template<typename To, typename From>
    static void resize_like(rhs_type<To>& /*dst*/, const state_type<From>& /*ref*/){
        // static shape, do nothing
    }

    struct JD{

        using Base = typename ode::contracts::VectorDescriptor<N>::JD;

        template<typename S>
        using jacobian_matrix = typename Base::template jacobian_matrix<S>;

        template<typename S, typename From>
        static void resize_like(jacobian_matrix<S>& /*J*/, const state_type<From>& /*ref*/){
            // static shape, do nothing
        }

        template<typename F, typename First, typename... Rest>
        static void for_each(F&& f, First&& J, Rest&&... rest){
            Base::for_each(std::forward<F>(f), std::forward<First>(J), std::forward<Rest>(rest)...);
        }

        template<typename F, typename First, typename... Rest>
        static bool all_true(F&& f, First&& J, Rest&&... rest){
            return Base::all_true(std::forward<F>(f), std::forward<First>(J), std::forward<Rest>(rest)...);
        }

        // out = std::tie(J_0, J_1, ...): states and rhs-states in any mix, such that g(states[j]...)
        // returns column j of every J_k as a tuple of rhs-states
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

        // The same transposed: g(rhs_states[i]...) returns row i of every J_k, each of the state's shape
        template<typename Prim, typename Sec, typename... J, typename... F>
        static void for_each_row(Prim&& f, Sec&& g, std::tuple<J&...> out, F&&... rhs_states){
            for (size_t i = 0; i < N; ++i){
                decltype(auto) rows_i = g(at(rhs_states, i)...);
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

        // The vectors multiplied, and solved for, are states, and the products and right-hand sides rhs-states
        struct linalg{

            using pivots_type = typename Base::linalg::pivots_type;

            // out = J * v
            template<typename T>
            static void dot(rhs_type<value_type<T>>& out, const jacobian_matrix<value_type<T>>& J, const state_type<value_type<T>>& v){
                array_type<value_type<T>> res;
                Base::linalg::template dot<T>(res, J, to_array(v));
                from_array(out, res);
            }

            // out += a*J*v
            template<typename T>
            static void dot_add(rhs_type<value_type<T>>& out, const T& a, const jacobian_matrix<value_type<T>>& J, const state_type<value_type<T>>& v){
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

            // x = A^-1 * b
            template<typename T>
            static void lu_solve(state_type<value_type<T>>& x, const jacobian_matrix<value_type<T>>& LU, const pivots_type& piv, const rhs_type<value_type<T>>& b){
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
