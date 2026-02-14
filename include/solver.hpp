#pragma once

#include "cell.hpp"
#include "conserved.hpp"
#include "face.hpp"
#include "mesh.hpp"
#include "profiles.hpp"
#include "vector.hpp"

#include <functional>

class Solver {
  public:
	Mesh &mesh;
	double time = 0.0;
	double dt;
	double charDist;
	std::function<void(const Vector &, Conserved &)> setInletBC;
	std::vector<double> cellLimiters;
	std::vector<Conserved> UOld;

	Solver(Mesh &mesh) : mesh(mesh) {
		charDist = std::min(mesh.dx, mesh.dy);
		cellLimiters.resize(mesh.cells.size(), 1.0);
		UOld.resize(mesh.cellCount);
	}

	void init() {
		mesh.initAtmosphericEquilibrium();
	}

	double computeTimeStep() {
		double maxWaveSpeed = EPSILON;
		for (const Cell &c : mesh.getCells()) {
			double u = std::sqrt(c.U.getVelocityMagSq());
			double soundSpeed = c.U.getSpeedOfSound();
			maxWaveSpeed = std::max(maxWaveSpeed, u + soundSpeed);
		}

		double dt = CFL * charDist / maxWaveSpeed;
		return std::min(dt, MAX_DT);
	}

	// --- Venkatakrishnan Helper ---
	// delta_lim: The max allowed difference (U_max - U_c) or (U_min - U_c)
	// delta_proj: The projected difference (grad * r)
	// epsilon_sq: Threshold parameter to prevent limiting small oscillations
	double venkatakrishnan(double delta_lim, double delta_proj, double epsilon_sq) {
		// If the projected change is tiny, don't limit (avoid div by zero)
		if (std::abs(delta_proj) < 1e-12)
			return 1.0;

		// Standard Venkatakrishnan formula
		double num = (delta_lim * delta_lim + epsilon_sq) * delta_proj + 2.0 * (delta_proj * delta_proj) * delta_lim;
		double den = (delta_lim * delta_lim + 2.0 * (delta_proj * delta_proj) + delta_lim * delta_proj + epsilon_sq) *
					 delta_proj;

		return num / den;
	}

	void computeSlopeLimiters() {
		constexpr double K = 5.0;

		std::vector<double> rhoMin(mesh.cells.size());
		std::vector<double> rhoMax(mesh.cells.size());

		for (size_t i = 0; i < mesh.cells.size(); ++i) {
			rhoMin[i] = mesh.cells[i].U.rho;
			rhoMax[i] = mesh.cells[i].U.rho;
		}

		for (const Face &f : mesh.faces) {
			double rhoL = mesh.cells[f.cellL].U.rho;
			double rhoR = mesh.cells[f.cellR].U.rho;

			rhoMin[f.cellL] = std::min(rhoMin[f.cellL], rhoL);
			rhoMin[f.cellR] = std::min(rhoMin[f.cellR], rhoR);
			rhoMax[f.cellL] = std::max(rhoMax[f.cellL], rhoL);
			rhoMax[f.cellR] = std::max(rhoMax[f.cellR], rhoR);
		}

		for (size_t i = 0; i < mesh.cells.size(); ++i) {
			Cell &c = mesh.cells[i];

			double phi_c = 1.0;
			double dx_sq = c.volume;
			double dx = std::sqrt(dx_sq);
			double epsilon_sq = std::pow(K * dx, 3);

			for (size_t fIdx : c.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				Vector r_vec = f.center - c.center;
				double delta_proj = c.grads.rho.dot(r_vec);
				double phi_f = 1.0;

				if (delta_proj > EPSILON) {
					double delta_max = rhoMax[i] - c.U.rho;
					phi_f = venkatakrishnan(delta_max, delta_proj, epsilon_sq);
				} else if (delta_proj < -EPSILON) {
					double delta_min = rhoMin[i] - c.U.rho;
					phi_f = venkatakrishnan(delta_min, delta_proj, epsilon_sq);
				}

				phi_c = std::min(phi_c, phi_f);
			}

			cellLimiters[i] = std::max(0.0, phi_c);
		}
	}

	void reconstructAtFaces() {
		for (Face &f : mesh.faces) {
			Cell &cL = mesh.cells[f.cellL];
			Cell &cR = mesh.cells[f.cellR];

			double phiL = cellLimiters[f.cellL];
			double phiR = cellLimiters[f.cellR];

			Vector r_L = f.center - cL.center;
			f.UL.rho = cL.U.rho + phiL * cL.grads.rho.dot(r_L);
			f.UL.ru = cL.U.ru + phiL * cL.grads.ru.dot(r_L);
			f.UL.rv = cL.U.rv + phiL * cL.grads.rv.dot(r_L);
			f.UL.rw = cL.U.rw + phiL * cL.grads.rw.dot(r_L);
			f.UL.E = cL.U.E + phiL * cL.grads.E.dot(r_L);

			Vector r_R = f.center - cR.center;
			f.UR.rho = cR.U.rho + phiR * cR.grads.rho.dot(r_R);
			f.UR.ru = cR.U.ru + phiR * cR.grads.ru.dot(r_R);
			f.UR.rv = cR.U.rv + phiR * cR.grads.rv.dot(r_R);
			f.UR.rw = cR.U.rw + phiR * cR.grads.rw.dot(r_R);
			f.UR.E = cR.U.E + phiR * cR.grads.E.dot(r_R);
		}
	}

	void computeGradients() {
		for (Cell &c : mesh.getAllCells()) {
			c.grads.reset();
		}

		for (const auto &face : mesh.faces) {
			Cell &cL = mesh.cells[face.cellL];
			Cell &cR = mesh.cells[face.cellR];

			double distL = (cL.center - face.center).normSq();
			double distR = (cR.center - face.center).normSq();
			double w = distR / (distL + distR);

			double avgRho = w * cL.U.rho + (1 - w) * cR.U.rho;
			double avgRu = w * cL.U.ru + (1 - w) * cR.U.ru;
			double avgRv = w * cL.U.rv + (1 - w) * cR.U.rv;
			double avgRw = w * cL.U.rw + (1 - w) * cR.U.rw;
			double avgE = w * cL.U.E + (1 - w) * cR.U.E;

			Vector geometricFlux = face.normal * face.area;

			cL.grads.rho += geometricFlux * avgRho;
			cL.grads.ru += geometricFlux * avgRu;
			cL.grads.rv += geometricFlux * avgRv;
			cL.grads.rw += geometricFlux * avgRw;
			cL.grads.E += geometricFlux * avgE;

			cR.grads.rho -= geometricFlux * avgRho;
			cR.grads.ru -= geometricFlux * avgRu;
			cR.grads.rv -= geometricFlux * avgRv;
			cR.grads.rw -= geometricFlux * avgRw;
			cR.grads.E -= geometricFlux * avgE;
		}

		for (Cell &c : mesh.getCells()) {
			c.grads.rho *= c.volumeInv;
			c.grads.ru *= c.volumeInv;
			c.grads.rv *= c.volumeInv;
			c.grads.rw *= c.volumeInv;
			c.grads.E *= c.volumeInv;
		}

		for (Cell &g : mesh.getGhostCells()) {
			g.grads.reset();
		}
	}

	void computeFluxesRusanov() {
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

			Conserved FL = Conserved(f.UL.rho * vnL, f.UL.ru * vnL + pressureL * f.normal.x,
									 f.UL.rv * vnL + pressureL * f.normal.y, f.UL.rw * vnL + pressureL * f.normal.z,
									 (f.UL.E + pressureL) * vnL);

			Conserved FR = Conserved(f.UR.rho * vnR, f.UR.ru * vnR + pressureR * f.normal.x,
									 f.UR.rv * vnR + pressureR * f.normal.y, f.UR.rw * vnR + pressureR * f.normal.z,
									 (f.UR.E + pressureR) * vnR);

			f.flux = 0.5 * (FL + FR) - 0.5 * Smax * (f.UR - f.UL);
		}
	}

	void setBoundaryConditions() {
		for (Cell &ghost : mesh.getGhostCells()) {
			const Face &f = mesh.faces[ghost.facesIdx[0]];

			if (f.type == FaceType::Inlet) {
				// setInletBC(ghost.center, ghost.U);
				const Cell &inner = mesh.cells[ghost.innerCellIdx];
				ghost.setSlipWallBC(inner, f.normal);
			} else if (f.type == FaceType::Outlet) {
				// const Cell &inner = mesh.cells[ghost.innerCellIdx];
				// ghost.setOutletBC(inner);
				const Cell &inner = mesh.cells[ghost.innerCellIdx];
				ghost.setSlipWallBC(inner, f.normal);
			} else if (f.type == FaceType::Sky) {
				// ghost.setSkyBC();
				const Cell &inner = mesh.cells[ghost.innerCellIdx];
				ghost.setSlipWallBC(inner, f.normal);
			} else { // f.type == FaceType::Terrain
				const Cell &inner = mesh.cells[ghost.innerCellIdx];
				ghost.setSlipWallBC(inner, f.normal);
			}
		}
	}

	void computeResiduals() {
		setBoundaryConditions();
		computeGradients();
		computeSlopeLimiters();
		reconstructAtFaces();
		computeFluxesRusanov();
	}

	void applyRKStage(double dt, double alpha, double beta) {
		for (size_t i = 0; i < mesh.cellCount; ++i) {
			Cell &c = mesh.cells[i];

			Conserved fluxDivergence;
			for (size_t fIdx : c.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				double sign = c.id == f.cellL ? -1.0 : 1.0;
				fluxDivergence += sign * f.flux * f.area;
			}

			Conserved dU_dt_flux = fluxDivergence * c.volumeInv;
			Conserved source;
			source.rw = -c.U.rho * GRAVITY;
			source.E = -c.U.rw * GRAVITY;

			Conserved L_U = dU_dt_flux + source;

			c.U = alpha * UOld[i] + beta * (c.U + L_U * dt);
		}
	}

	double updateStep() {
		double dt = computeTimeStep();

		for (size_t i = 0; i < mesh.cellCount; ++i) {
			UOld[i] = mesh.cells[i].U;
		}

		computeResiduals();
		applyRKStage(dt, 0.0, 1.0);

		computeResiduals();
		applyRKStage(dt, 3.0 / 4.0, 1.0 / 4.0);

		computeResiduals();
		applyRKStage(dt, 1.0 / 3.0, 2.0 / 3.0);

		time += dt;
		return dt;
	}

	void solve(double totalTime) {
		computeSlopeLimiters();

		while (time < totalTime) {
			double dt = updateStep();
			std::cout << std::format("Time: {:.3f} / {:.3f} (dt: {:.3e})\n", time, totalTime, dt);
		}
	}
};