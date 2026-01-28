#pragma once

#include "config.hpp"
#include <cmath>
#include <iostream>

struct Conserved {
	double rho, ru, rv, rw, E;

	Conserved() : rho(0.0), ru(0.0), rv(0.0), rw(0.0), E(0.0) {}
	Conserved(double rho, double ru, double rv, double rw, double E) : rho(rho), ru(ru), rv(rv), rw(rw), E(E) {}

	double pressure() const {
        if (rho <= 0.0) return 0.0;

        double kineticEnergy = 0.5 * (ru * ru + rv * rv + rw * rw) / rho;
        double pressure = (GAMMA - 1.0) * (E - kineticEnergy);

        return pressure;
    }

	void add(const Conserved &other) {
		rho += other.rho;
		ru += other.ru;
		rv += other.rv;
		rw += other.rw;
		E += other.E;
	}

	void sub(const Conserved &other) {
		rho -= other.rho;
		ru -= other.ru;
		rv -= other.rv;
		rw -= other.rw;
		E -= other.E;
	}

	void mul(double scalar) {
		rho *= scalar;
		ru *= scalar;
		rv *= scalar;
		rw *= scalar;
		E *= scalar;
	}

	void div(double scalar) {
		if (scalar != 0) {
			rho /= scalar;
			ru /= scalar;
			rv /= scalar;
			rw /= scalar;
			E /= scalar;
		}
	}

	Conserved operator+(const Conserved &v) const {
		return {rho + v.rho, ru + v.ru, rv + v.rv, rw + v.rw, E + v.E};
	}

	Conserved operator-(const Conserved &v) const {
		return {rho - v.rho, ru - v.ru, rv - v.rv, rw - v.rw, E - v.E};
	}

	bool operator==(const Conserved &other) const {
		return rho == other.rho && ru == other.ru && rv == other.rv && rw == other.rw && E == other.E;
	}

	friend std::ostream &operator<<(std::ostream &os, const Conserved &v) {
		os << "[" << v.rho << ", " << v.ru << ", " << v.rv << ", " << v.rw << ", " << v.E << "]";
		return os;
	}
};