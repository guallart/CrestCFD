#pragma once

#include "crest_cfd/config.hpp"
#include "crest_cfd/core/primitive.hpp"
#include "crest_cfd/core/vector.hpp"

#include <cmath>
#include <iostream>

struct Conserved {
	double rho, ru, rv, rw, E, rphi;

	Conserved() : rho(0.0), ru(0.0), rv(0.0), rw(0.0), E(0.0), rphi(0.0) {}
	Conserved(double rho, double ru, double rv, double rw, double E, double rphi)
		: rho(rho), ru(ru), rv(rv), rw(rw), E(E), rphi(rphi) {}

	inline double getPressure() const {
		double kineticEnergy = 0.5 * (ru * ru + rv * rv + rw * rw) / rho;
		return (GAMMA - 1.0) * (E - kineticEnergy);
	}

	inline double getEnergy(double pressure) const {
		double kineticEnergy = 0.5 * (ru * ru + rv * rv + rw * rw) / rho;
		return pressure / (GAMMA - 1.0) + kineticEnergy;
	}

	inline double getSpeedOfSound() const {
		return std::sqrt(GAMMA * getPressure() / rho);
	}

	inline double getSpeedOfSoundFromPressure(double pressure) const {
		return std::sqrt(GAMMA * pressure / rho);
	}

	inline double getVelocityMagSq() const {
		return (ru * ru + rv * rv + rw * rw) / (rho * rho);
	}

	static Conserved AdiabaticEq(double z) {
		Conserved U;
		U.setToAdiabaticEq(z);
		return U;
	}

	static double AdiabaticEqPressure(double z) {
		constexpr double R = UNIVERSAL_GAS_CONSTANT / AIR_MOLAR_MASS;
		constexpr double g = GRAVITY;
		constexpr double T0 = TEMPERATURE_SEA_LEVEL;
		constexpr double p0 = PRESSURE_SEA_LEVEL;
		constexpr double lapseFactor = ((GAMMA - 1.0) / GAMMA) * (g / (R * T0));

		double base = 1.0 - (lapseFactor * z);
		return p0 * std::pow(base, GAMMA / (GAMMA - 1.0));
	}

	static double AdiabaticEqRho(double z) {
		constexpr double R = UNIVERSAL_GAS_CONSTANT / AIR_MOLAR_MASS;
		constexpr double g = GRAVITY;
		constexpr double T0 = TEMPERATURE_SEA_LEVEL;
		constexpr double p0 = PRESSURE_SEA_LEVEL;
		constexpr double lapseFactor = ((GAMMA - 1.0) / GAMMA) * (g / (R * T0));
		constexpr double rho0 = p0 / (R * T0);

		double base = 1.0 - (lapseFactor * z);
		return rho0 * std::pow(base, 1.0 / (GAMMA - 1.0));
	}

	void setToAdiabaticEq(double z) {
		constexpr double R = UNIVERSAL_GAS_CONSTANT / AIR_MOLAR_MASS;
		constexpr double g = GRAVITY;
		constexpr double T0 = TEMPERATURE_SEA_LEVEL;
		constexpr double p0 = PRESSURE_SEA_LEVEL;
		constexpr double lapseFactor = ((GAMMA - 1.0) / GAMMA) * (g / (R * T0));
		constexpr double rho0 = p0 / (R * T0);

		double base = 1.0 - (lapseFactor * z);

		rho = rho0 * std::pow(base, 1.0 / (GAMMA - 1.0));
		ru = 0.0;
		rv = 0.0;
		rw = 0.0;
		E = p0 * std::pow(base, GAMMA / (GAMMA - 1.0)) / (GAMMA - 1.0);
		rphi = 0.0;
	}

	void setVelocity(double u, double v, double w) {
		double oldKineticEnergy = 0.5 * (ru * ru + rv * rv + rw * rw) / rho;
		ru = rho * u;
		rv = rho * v;
		rw = rho * w;
		E += 0.5 * rho * (u * u + v * v + w * w) - oldKineticEnergy;
	}

	void setVelocity(const Vector &vel) {
		setVelocity(vel.x, vel.y, vel.z);
	}

	Primitive toPrimitive() const {
		double u = ru / rho;
		double v = rv / rho;
		double w = rw / rho;
		double p = getPressure();
		return Primitive(rho, u, v, w, p, rphi);
	}

	inline void fromPrimitive(const Primitive &prim) {
		double kineticEnergy = 0.5 * rho * (prim.u * prim.u + prim.v * prim.v + prim.w * prim.w);

		rho = prim.rho;
		ru = rho * prim.u;
		rv = rho * prim.v;
		rw = rho * prim.w;
		E = prim.p / (GAMMA - 1.0) + kineticEnergy;
	}

	friend Conserved operator+(Conserved lhs, const Conserved &rhs) {
		lhs += rhs;
		return lhs;
	}

	friend Conserved operator-(Conserved lhs, const Conserved &rhs) {
		lhs -= rhs;
		return lhs;
	}

	friend Conserved operator*(Conserved lhs, double s) {
		lhs *= s;
		return lhs;
	}

	friend Conserved operator*(double s, Conserved rhs) {
		rhs *= s;
		return rhs;
	}

	friend Conserved operator/(Conserved lhs, double s) {
		lhs /= s;
		return lhs;
	}

	Conserved &operator=(const Conserved &v) = default;

	Conserved &operator+=(const Conserved &v) {
		rho += v.rho;
		ru += v.ru;
		rv += v.rv;
		rw += v.rw;
		E += v.E;
		rphi += v.rphi;
		return *this;
	}

	Conserved &operator-=(const Conserved &v) {
		rho -= v.rho;
		ru -= v.ru;
		rv -= v.rv;
		rw -= v.rw;
		E -= v.E;
		rphi -= v.rphi;
		return *this;
	}

	Conserved &operator*=(double s) {
		rho *= s;
		ru *= s;
		rv *= s;
		rw *= s;
		E *= s;
		rphi *= s;
		return *this;
	}

	Conserved &operator/=(double s) {
		double invS = 1.0 / s;
		rho *= invS;
		ru *= invS;
		rv *= invS;
		rw *= invS;
		E *= invS;
		rphi *= invS;
		return *this;
	}

	bool operator==(const Conserved &other) const {
		return rho == other.rho && ru == other.ru && rv == other.rv && rw == other.rw && E == other.E && rphi == other.rphi;
	}

	inline void min(const Conserved &other) {
		rho = std::min(rho, other.rho);
		ru = std::min(ru, other.ru);
		rv = std::min(rv, other.rv);
		rw = std::min(rw, other.rw);
		E = std::min(E, other.E);
		rphi = std::min(rphi, other.rphi);
	}

	inline void max(const Conserved &other) {
		rho = std::max(rho, other.rho);
		ru = std::max(ru, other.ru);
		rv = std::max(rv, other.rv);
		rw = std::max(rw, other.rw);
		E = std::max(E, other.E);
		rphi = std::max(rphi, other.rphi);
	}

	friend std::ostream &operator<<(std::ostream &os, const Conserved &v) {
		os << "[" << v.rho << ", " << v.ru << ", " << v.rv << ", " << v.rw << ", " << v.E << ", " << v.rphi << "]";
		return os;
	}
};