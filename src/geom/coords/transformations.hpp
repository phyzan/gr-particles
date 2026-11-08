#pragma once

#include "coords.hpp"
#include "utils.hpp"
#include <cassert>

#include <limits>


namespace grel{

// =========== Cartesian3D ============
struct Cartesian3D : BaseCoordSys<3> {};

template<typename T>
struct Coordinates<Cartesian3D, T> : BaseCoordinates<Cartesian3D, T>{
    T& x() {return this->data[0];}
    T& y() {return this->data[1];}
    T& z() {return this->data[2];}

    const T& x() const {return this->data[0];}
    const T& y() const {return this->data[1];}
    const T& z() const {return this->data[2];}
};
// ====================================

// =========== Cylindrical3D ==========
struct Cylindrical3D : BaseCoordSys<3> {};

template<typename T>
struct Coordinates<Cylindrical3D, T> : BaseCoordinates<Cylindrical3D, T>{
    T& rho() {return this->data[0];}
    T& phi() {return this->data[1];}
    T& z() {return this->data[2];}

    const T& rho() const {return this->data[0];}
    const T& phi() const {return this->data[1];}
    const T& z() const {return this->data[2];}
};
// ====================================


// ============ Spherical =============
struct Spherical : BaseCoordSys<3> {};

template<typename T>
struct Coordinates<Spherical, T> : BaseCoordinates<Spherical, T>{
    T& r() {return this->data[0];}
    T& theta() {return this->data[1];}
    T& phi() {return this->data[2];}

    const T& r() const {return this->data[0];}
    const T& theta() const {return this->data[1];}
    const T& phi() const {return this->data[2];}
};
// ====================================


// ========== Spherical MKS ===========
/*
BHAC's modified Kerr-Schild coordinates (coord=mks), (s, vartheta, phi):
    r = R0 + exp(s),   theta = vartheta + (h/2) sin(2 vartheta)

h = 0 is uniform in theta, and larger h concentrates cells at the midplane. This is not the
HARM convention, so h values cannot be copied between the two.

h and r0 are members of the coordinates. Any Coordinates<SphericalMKS, T> passed to a transformation
or a Jacobian must have them set, even when its coordinate values are not used.
*/


struct SphericalMKS : BaseCoordSys<3> {};

template<typename T>
struct ParameterHolder<SphericalMKS, T>{
    T h, r0;
};

template<typename T>
struct Coordinates<SphericalMKS, T> : BaseCoordinates<SphericalMKS, T>{

    using Base = BaseCoordinates<SphericalMKS, T>;

    Coordinates(std::array<T, 3> coords, param_t<T> H, param_t<T> R0) : Base{std::move(coords), {std::move(H), std::move(R0)}} {
        assert(-1 < h() && h() < 1 && "Invalid value for h in MKS coordinates");
        assert(r0() >= 0 && "Invalid value for R0 in MKS coordinates");
    }

    Coordinates() = default;

    T& s() {return this->data[0];}
    T& vartheta() {return this->data[1];}
    T& phi() {return this->data[2];}

    const T& s() const {return this->data[0];}
    const T& vartheta() const {return this->data[1];}
    const T& phi() const {return this->data[2];}

    const auto& h() const {
        return this->params.h;
    }

    const auto& r0() const {
        return this->params.r0;
    }
};
// ====================================



// ============= Cartesian3D <-> Cylindrical3D =============

template<typename T>
void get_coords(Coordinates<Cartesian3D, T>& xA, const Coordinates<Cylindrical3D, T>& xB){
    xA.x() = xB.rho() * cos(xB.phi());
    xA.y() = xB.rho() * sin(xB.phi());
    xA.z() = xB.z();
}

template<typename T>
void get_coords(Coordinates<Cylindrical3D, T>& xA, const Coordinates<Cartesian3D, T>& xB){
    /*
    rho = sqrt(x^2 + y^2)
    phi = atan2(y, x), in [0, 2pi)
    z = z
    */
    xA.rho() = sqrt(xB.x()*xB.x() + xB.y()*xB.y());
    xA.phi() = atan2(xB.y(), xB.x()); // (-pi, pi]
    if (xA.phi() < 0){
        auto pi = lazex::constants<T>::pi();
        xA.phi() += 2*pi;
        if (xA.phi() >= 2*pi){ // within ~1e-16 below the x axis, 2pi + phi rounds to 2pi
            xA.phi() -= 2*pi;
        }
    }
    xA.z() = xB.z();
}


// ============= Cartesian3D <-> Spherical =============
template<typename T>
static void get_coords(Coordinates<Cartesian3D, T>& xA, const Coordinates<Spherical, T>& xB){
    xA.x() = xB.r() * sin(xB.theta()) * cos(xB.phi());
    xA.y() = xB.r() * sin(xB.theta()) * sin(xB.phi());
    xA.z() = xB.r() * cos(xB.theta());
}

template<typename T>
static void get_coords(Coordinates<Spherical, T>& xA, const Coordinates<Cartesian3D, T>& xB){
    /*
    r = sqrt(x^2 + y^2 + z^2)
    theta = atan2(sqrt(x^2 + y^2), z), in [0, pi]
    phi = atan2(y, x), in [0, 2pi)
    */
    const T rho = sqrt(xB.x()*xB.x() + xB.y()*xB.y());
    xA.r() = sqrt(xB.x()*xB.x() + xB.y()*xB.y() + xB.z()*xB.z());
    xA.theta() = atan2(rho, xB.z()); // Unlike acos(z/r), this is accurate near the poles
    xA.phi() = atan2(xB.y(), xB.x()); // (-pi, pi]
    if (xA.phi() < 0){
        auto pi = lazex::constants<T>::pi();
        xA.phi() += 2*pi;
        if (xA.phi() >= 2*pi){ // within ~1e-16 below the x axis, 2pi + phi rounds to 2pi
            xA.phi() -= 2*pi;
        }
    }
}

// ============= Spherical <-> SphericalMKS =============

namespace mks::detail{
/*
Solves theta = vartheta + (h/2) sin(2 vartheta) for vartheta. With x = 2 vartheta and
epsilon = 2 theta, this is epsilon = x + h sin(x), whose right side is increasing for |h| < 1.
The root is within |h| of epsilon, because x - epsilon = -h sin(x), so any theta can be given.
*/
template<typename T>
T vartheta_of(const T theta, const param_t<T> h){
    const T tol = 8 * std::numeric_limits<T>::epsilon();
    const T epsilon = 2*theta;
    T lo = epsilon - abs(h);
    T hi = epsilon + abs(h);
    for (int i = 0; i < 100 && hi - lo > tol; ++i){
        const T x = (lo + hi)/2;
        if (epsilon - x - h*sin(x) > 0){
            lo = x;
        }
        else{
            hi = x;
        }
    }

    // Bisection only finds the value, because the gradient of a Dual does not pass through
    // the comparison. One Newton step keeps the value and gives the correct gradient.
    T vartheta = (lo + hi)/4;
    vartheta -= (vartheta + h/2 * sin(2*vartheta) - theta) / (1 + h * cos(2*vartheta));
    return vartheta;
}
} // namespace grel::mks::detail

/// @brief Compute x(x')
template<typename T>
void get_coords(Coordinates<Spherical, T>& xA, const Coordinates<SphericalMKS, T>& xB){
    xA.r() = xB.r0() + exp(xB.s());
    xA.theta() = xB.vartheta() + xB.h()/2 * sin(2*xB.vartheta());
    xA.phi() = xB.phi();
}


///@brief Compute x'(x)
template<typename T>
void get_coords(Coordinates<SphericalMKS, T>& xA, const Coordinates<Spherical, T>& xB){
    xA.s() = log(xB.r() - xA.r0());
    xA.vartheta() = mks::detail::vartheta_of(xB.theta(), xA.h());
    xA.phi() = xB.phi();
}

/// @brief Compute J = dx{mks}/dx'{sph}. Faster than the Dual overload, which would pass Duals through get_coords
template<typename T>
void get_dxdX(Jacobian<T, SphericalMKS, Spherical>& jac, const Coordinates<Spherical, T>& x_sph, Parameters<SphericalMKS, T> p_mks){
    // Computing the inverse jacobian first.

    // `x_sph` has the requested spherical coordinates
    Coordinates<SphericalMKS, T> x_mks{};
    x_mks.params = std::move(p_mks);
    get_coords(x_mks, x_sph); // Now `x_mks` is complete
    jac.raw_matrix().fill(T(0));

    jac(0, 0) = exp(-x_mks.s());
    jac(1, 1) = 1/(1 + x_mks.h()*cos(2*x_mks.vartheta()));
    jac(2, 2) = 1;
}

} // namespace grel
