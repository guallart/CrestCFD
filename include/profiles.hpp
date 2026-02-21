#pragma once

#include "vector.hpp"

#include <cmath>

inline void xVelocityInlet(const Vector &position, Conserved &U) {
	const double u_ref = 10.0;	// Reference velocity at reference height
	const double z_ref = 100.0; // Reference height (meters)
	const double z_0 = 0.03;	// Roughness length (meters)

	double z = std::max(position.z, z_0);
	double u_z = u_ref * (std::log(z / z_0) / std::log(z_ref / z_0));

	U.setToAdiabaticEq(position.z);
    U.ru = U.rho * u_z;
    U.E += U.ru * U.ru / U.rho;
}

inline void staticInlet(const Vector &position, Conserved &U) {
	U.setToAdiabaticEq(position.z);
}

inline void xVelocityWithPhiSource(const Vector &position, Conserved &U) {
	U.setToAdiabaticEq(position.z);
	U.setVelocity(10.0, 0.0, 0.0);

	double x = position.x;
	double y = position.y;
	double z = position.z;

	if (x < 0.1 && std::abs(y - 0.5) < 0.25 && std::abs(z - 0.5) < 0.25) {
		U.rphi = 100.0;
	}
}