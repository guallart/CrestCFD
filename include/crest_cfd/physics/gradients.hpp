#pragma once

#include "crest_cfd/core/vector.hpp"

struct Gradients {
	Vector rho, u, v, w, p, rphi;

	Gradients() = default;

	void reset() {
		rho.x = rho.y = rho.z = 0.0;
		u.x = u.y = u.z = 0.0;
		v.x = v.y = v.z = 0.0;
		w.x = w.y = w.z = 0.0;
		p.x = p.y = p.z = 0.0;
		rphi.x = rphi.y = rphi.z = 0.0;
	}
};