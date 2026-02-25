#pragma once

#include "crest_cfd/core/vector.hpp"

struct Gradients {
	Vector rho, u, v, w, p, rphi;

	Gradients() : rho(0, 0, 0), u(0, 0, 0), v(0, 0, 0), w(0, 0, 0), p(0, 0, 0), rphi(0, 0, 0) {}

	void reset() {
		rho = Vector(0, 0, 0);
		u = Vector(0, 0, 0);
		v = Vector(0, 0, 0);
		w = Vector(0, 0, 0);
		p = Vector(0, 0, 0);
		rphi = Vector(0, 0, 0);
	}
};
