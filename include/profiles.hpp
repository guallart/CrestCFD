#pragma once

#include "vector.hpp"

#include <cmath>

inline Vector getInletVelocityProfile(const Vector& position) {
    const double u_ref = 10.0;    // Reference velocity at reference height
    const double z_ref = 100.0;   // Reference height (meters)
    const double z_0 = 0.03;      // Roughness length (meters)
    
    double z = std::max(position.z, z_0); 
    double u_z = u_ref * (std::log(z / z_0) / std::log(z_ref / z_0));

    return Vector(u_z, 0.0, 0.0);
}