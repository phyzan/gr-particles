#pragma once

#include "metric.hpp"

namespace grel{



template<typename T>
struct CartesianCoords : BaseCoordSys<CartesianCoords<T>, T, 3>{

    T& x() {return this->coords[0];}
    T& y() {return this->coords[1];}
    T& z() {return this->coords[2];}

    const T& x() const {return this->coords[0];}
    const T& y() const {return this->coords[1];}
    const T& z() const {return this->coords[2];}
};

template<typename T>
struct CylindricalCoords : BaseCoordSys<CylindricalCoords<T>, T, 3>{

    T& rho() {return this->coords[0];}
    T& phi() {return this->coords[1];}
    T& z() {return this->coords[2];}

    const T& rho() const {return this->coords[0];}
    const T& phi() const {return this->coords[1];}
    const T& z() const {return this->coords[2];}

};

template<>
class CoordTransform<CartesianCoords, CylindricalCoords>
    : public BaseCoordTransform<CoordTransform<CartesianCoords, CylindricalCoords>, 3, CartesianCoords, CylindricalCoords>
{
    using Base = BaseCoordTransform<CoordTransform<CartesianCoords, CylindricalCoords>, 3, CartesianCoords, CylindricalCoords>;

public:

    /// @brief Compute x(x')
    template<typename T>
    static void fill_x(CartesianCoords<T>& x, const CylindricalCoords<T>& xp){
        x.x() = xp.rho() * cos(xp.phi());
        x.y() = xp.rho() * sin(xp.phi());
        x.z() = xp.z();
    }

    ///@brief Compute x'(x)
    template<typename T>
    static void fill_xprime(CylindricalCoords<T>& xp, const CartesianCoords<T>& x){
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
