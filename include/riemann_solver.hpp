#pragma once
#include "mesh.hpp"

class RiemannSolver {
  public:
	virtual ~RiemannSolver() = default;

	virtual void computeFluxes(Mesh &mesh) = 0;
};

class RusanovSolver : public RiemannSolver {
  public:
	void computeFluxes(Mesh &mesh) override {
#pragma omp parallel for
		for (auto &f : mesh.faces) {
			Vector vL = Vector(f.UL.ru, f.UL.rv, f.UL.rw) / f.UL.rho;
			Vector vR = Vector(f.UR.ru, f.UR.rv, f.UR.rw) / f.UR.rho;
			double vnL = vL.dot(f.normal);
			double vnR = vR.dot(f.normal);
			double pressureR = f.UR.getPressure();
			double pressureL = f.UL.getPressure();
			double cL = f.UL.getSpeedOfSoundFromPressure(pressureL);
			double cR = f.UR.getSpeedOfSoundFromPressure(pressureR);
			double Smax = std::max(std::abs(vnL) + cL, std::abs(vnR) + cR);

			Conserved FL =
				Conserved(f.UL.rho * vnL, f.UL.ru * vnL + pressureL * f.normal.x, f.UL.rv * vnL + pressureL * f.normal.y,
						  f.UL.rw * vnL + pressureL * f.normal.z, (f.UL.E + pressureL) * vnL, f.UL.rphi * vnL);

			Conserved FR =
				Conserved(f.UR.rho * vnR, f.UR.ru * vnR + pressureR * f.normal.x, f.UR.rv * vnR + pressureR * f.normal.y,
						  f.UR.rw * vnR + pressureR * f.normal.z, (f.UR.E + pressureR) * vnR, f.UR.rphi * vnR);

			f.flux = 0.5 * (FL + FR) - 0.5 * Smax * (f.UR - f.UL);
		}
	}
};