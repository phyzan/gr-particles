#pragma once

#include "coords.hpp"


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

template<>
class CoordTransform<Cartesian3D, Cylindrical3D>
    : public BaseCoordTransform<Cartesian3D, Cylindrical3D>
{
public:

    /// @brief Compute x(x')
    template<typename T>
    static void fill_x(Coords<T>& x, const NewCoords<T>& xp){
        x.x() = xp.rho() * cos(xp.phi());
        x.y() = xp.rho() * sin(xp.phi());
        x.z() = xp.z();
    }

    ///@brief Compute x'(x)
    template<typename T>
    static void fill_xprime(NewCoords<T>& xp, const Coords<T>& x){
        /*
        rho = sqrt(x^2 + y^2)
        phi = atan2(y, x), in [0, 2pi)
        z = z
        */
        xp.rho() = sqrt(x.x()*x.x() + x.y()*x.y());
        xp.phi() = atan2(x.y(), x.x()); // (-pi, pi]
        if (xp.phi() < 0){
            auto pi = lazex::constants<T>::pi();
            xp.phi() += 2*pi;
            if (xp.phi() >= 2*pi){ // within ~1e-16 below the x axis, 2pi + phi rounds to 2pi
                xp.phi() -= 2*pi;
            }
        }
        xp.z() = x.z();
    }
};

} // namespace grel
