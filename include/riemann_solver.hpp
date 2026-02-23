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

class HLLCSolver : public RiemannSolver {
  public:
	void computeFluxes(Mesh &mesh) override {
#pragma omp parallel for
		for (Face &f : mesh.faces) {
			double nx = f.normal.x;
			double ny = f.normal.y;
			double nz = f.normal.z;

			double rhoL = f.UL.rho;
			double uL = f.UL.ru / rhoL;
			double vL = f.UL.rv / rhoL;
			double wL = f.UL.rw / rhoL;
			double EL = f.UL.E;
			double pL = f.UL.getPressure();
			double cL = f.UL.getSpeedOfSoundFromPressure(pL);
			double unL = uL * nx + vL * ny + wL * nz;

			double rhoR = f.UR.rho;
			double uR = f.UR.ru / rhoR;
			double vR = f.UR.rv / rhoR;
			double wR = f.UR.rw / rhoR;
			double ER = f.UR.E;
			double pR = f.UR.getPressure();
			double cR = f.UR.getSpeedOfSoundFromPressure(pR);
			double unR = uR * nx + vR * ny + wR * nz;

			double sqrtRhoL = std::sqrt(rhoL);
			double sqrtRhoR = std::sqrt(rhoR);
			double invSqrtSum = 1.0 / (sqrtRhoL + sqrtRhoR);

			double uRoe = (sqrtRhoL * uL + sqrtRhoR * uR) * invSqrtSum;
			double vRoe = (sqrtRhoL * vL + sqrtRhoR * vR) * invSqrtSum;
			double wRoe = (sqrtRhoL * wL + sqrtRhoR * wR) * invSqrtSum;
			double unRoe = uRoe * nx + vRoe * ny + wRoe * nz;

			double hL = (EL + pL) / rhoL;
			double hR = (ER + pR) / rhoR;
			double hRoe = (sqrtRhoL * hL + sqrtRhoR * hR) * invSqrtSum;

			double cRoeSq = (GAMMA - 1.0) * (hRoe - 0.5 * (uRoe * uRoe + vRoe * vRoe + wRoe * wRoe));
			double cRoe = std::sqrt(std::max(0.0, cRoeSq));

			double SL = std::min(unL - cL, unRoe - cRoe);
			double SR = std::max(unR + cR, unRoe + cRoe);

			double rhouL = rhoL * (SL - unL);
			double rhouR = rhoR * (SR - unR);
			double Sstar = (pR - pL + rhouL * unL - rhouR * unR) / (rhouL - rhouR);

			if (SL >= 0.0) {
				f.flux = Conserved(rhoL * unL, rhoL * uL * unL + pL * nx, rhoL * vL * unL + pL * ny,
								   rhoL * wL * unL + pL * nz, (EL + pL) * unL, f.UL.rphi * unL);
			} else if (SR <= 0.0) {
				f.flux = Conserved(rhoR * unR, rhoR * uR * unR + pR * nx, rhoR * vR * unR + pR * ny,
								   rhoR * wR * unR + pR * nz, (ER + pR) * unR, f.UR.rphi * unR);
			} else {
                // Subsonic regions: L* or R*
				if (Sstar >= 0.0) {
					// L* region
					Conserved FL(rhoL * unL, rhoL * uL * unL + pL * nx, rhoL * vL * unL + pL * ny, rhoL * wL * unL + pL * nz,
								 (EL + pL) * unL, f.UL.rphi * unL);

					double factor = rhoL * (SL - unL) / (SL - Sstar);
					Conserved UstarL(factor, factor * (uL + (Sstar - unL) * nx), factor * (vL + (Sstar - unL) * ny),
									 factor * (wL + (Sstar - unL) * nz),
									 factor * (EL / rhoL + (Sstar - unL) * (Sstar + pL / (rhoL * (SL - unL)))),
									 f.UL.rphi * (SL - unL) / (SL - Sstar)
					);

					f.flux = FL + (UstarL - f.UL) * SL;
				} else {
					// R* region
					Conserved FR(rhoR * unR, rhoR * uR * unR + pR * nx, rhoR * vR * unR + pR * ny, rhoR * wR * unR + pR * nz,
								 (ER + pR) * unR, f.UR.rphi * unR);

					double factor = rhoR * (SR - unR) / (SR - Sstar);
					Conserved UstarR(factor, factor * (uR + (Sstar - unR) * nx), factor * (vR + (Sstar - unR) * ny),
									 factor * (wR + (Sstar - unR) * nz),
									 factor * (ER / rhoR + (Sstar - unR) * (Sstar + pR / (rhoR * (SR - unR)))),
									 f.UR.rphi * (SR - unR) / (SR - Sstar)
					);

					f.flux = FR + (UstarR - f.UR) * SR;
				}
			}
		}
	}
};