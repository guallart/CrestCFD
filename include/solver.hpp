#pragma once

#include "cell.hpp"
#include "conserved.hpp"
#include "face.hpp"
#include "profiles.hpp"
#include "mesh.hpp"

class Solver {
  public:
    Mesh &mesh;
    double time = 0.0;
    double dt;
    double charDist;

    Solver(Mesh &mesh) : mesh(mesh) {
        charDist = std::min(mesh.dx, mesh.dy);
    }

    void init() {
        mesh.initAtmosphericEquilibrium();
    }

	double computeTimeStep() {
		double maxU = 0;
		for (const Cell &c : mesh.getCells()) {
			maxU = std::max(maxU, c.U.getVelocityMagSq());
		}
		maxU = std::sqrt(maxU);

		double dt = CFL * charDist / maxU;
		return std::min(dt, MAX_DT);
	}

	double getSlopeLimiter() {
		// TODO
		return 1.0;
	}

	void reconstructAtFaces() {
		for (Face &f : mesh.faces) {
			Cell &cL = mesh.cells[f.cellL];
			Cell &cR = mesh.cells[f.cellR];
			double phi = getSlopeLimiter();

			Vector r_L = f.center - cL.center;
			f.UL.rho = cL.U.rho + phi * cL.grads.rho.dot(r_L);
			f.UL.ru = cL.U.ru + phi * cL.grads.ru.dot(r_L);
			f.UL.rv = cL.U.rv + phi * cL.grads.rv.dot(r_L);
			f.UL.rw = cL.U.rw + phi * cL.grads.rw.dot(r_L);
			f.UL.E = cL.U.E + phi * cL.grads.E.dot(r_L);

			Vector r_R = f.center - cR.center;
			f.UR.rho = cR.U.rho + phi * cR.grads.rho.dot(r_R);
			f.UR.ru = cR.U.ru + phi * cR.grads.ru.dot(r_R);
			f.UR.rv = cR.U.rv + phi * cR.grads.rv.dot(r_R);
			f.UR.rw = cR.U.rw + phi * cR.grads.rw.dot(r_R);
			f.UR.E = cR.U.E + phi * cR.grads.E.dot(r_R);
		}
	}

	void computeGradients() {
		for (Cell &c : mesh.getCells()) {
			c.grads.reset();
		}

		for (const auto &face : mesh.faces) {
			Cell &cL = mesh.cells[face.cellL];
			Cell &cR = mesh.cells[face.cellR];

			double avgRho = 0.5 * (cL.U.rho + cR.U.rho);
			double avgRu = 0.5 * (cL.U.ru + cR.U.ru);
			double avgRv = 0.5 * (cL.U.rv + cR.U.rv);
			double avgRw = 0.5 * (cL.U.rw + cR.U.rw);
			double avgE = 0.5 * (cL.U.E + cR.U.E);

			Vector geometricFlux = face.normal * face.area;

			cL.grads.rho = cL.grads.rho + geometricFlux * avgRho;
			cL.grads.ru = cL.grads.ru + geometricFlux * avgRu;
			cL.grads.rv = cL.grads.rv + geometricFlux * avgRv;
			cL.grads.rw = cL.grads.rw + geometricFlux * avgRw;
			cL.grads.E = cL.grads.E + geometricFlux * avgE;

			cR.grads.rho = cR.grads.rho - geometricFlux * avgRho;
			cR.grads.ru = cR.grads.ru - geometricFlux * avgRu;
			cR.grads.rv = cR.grads.rv - geometricFlux * avgRv;
			cR.grads.rw = cR.grads.rw - geometricFlux * avgRw;
			cR.grads.E = cR.grads.E - geometricFlux * avgE;
		}

		for (Cell c : mesh.getCells()) {
			c.grads.rho *= c.volumeInv;
			c.grads.ru *= c.volumeInv;
			c.grads.rv *= c.volumeInv;
			c.grads.rw *= c.volumeInv;
			c.grads.E *= c.volumeInv;
		}
	}

	void solveRusanov() {
		for (auto &f : mesh.faces) {
			Vector vL = Vector(f.UL.ru, f.UL.rv, f.UL.rw) / f.UL.rho;
			Vector vR = Vector(f.UR.ru, f.UR.rv, f.UR.rw) / f.UR.rho;
			double vnL = vL.dot(f.normal);
			double vnR = vR.dot(f.normal);
			double pressureR = f.UR.getPressure(f.center.z);
			double pressureL = f.UL.getPressure(f.center.z);
			double cL = f.UL.getSpeedOfSoundFromPressure(pressureL);
			double cR = f.UR.getSpeedOfSoundFromPressure(pressureR);
			double Smax = std::max(vnL + cL, vnR + cR);

			Conserved FL = Conserved(f.UL.rho * vnL, f.UL.ru * vnL + pressureL * f.normal.x,
									 f.UL.rv * vnL + pressureL * f.normal.y, f.UL.rw * vnL + pressureL * f.normal.z,
									 (f.UL.E + pressureL) * vnL);

			Conserved FR = Conserved(f.UR.rho * vnR, f.UR.ru * vnR + pressureR * f.normal.x,
									 f.UR.rv * vnR + pressureR * f.normal.y, f.UR.rw * vnR + pressureR * f.normal.z,
									 (f.UR.E + pressureL) * vnR);

			f.flux = 0.5 * (FL + FR) - 0.5 * Smax * (f.UR - f.UL);
		}
	}

	void setBoundaryConditions() {
		for (Cell &ghost : mesh.getGhostCells()) {
			for (size_t fIdx : ghost.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				if (f.type == FaceType::Interior) {
					continue;
				} else if (f.type == FaceType::Inlet) {
					Vector velocityIn = getInletVelocityProfile(f.center);
					ghost.setInletCondition(velocityIn);
				} else if (f.type == FaceType::Outlet) {
					const Cell &inner = mesh.cells[ghost.innerCellIdx];
					ghost.setOutletCondition(inner);
				} else { // f.type == FaceType::Terrain
					const Cell &inner = mesh.cells[ghost.innerCellIdx];
					ghost.setTerrainCondition(inner, f.normal);
				}
			}
		}
	}

	double updatePhysics() {
		setBoundaryConditions();
		computeGradients();
		reconstructAtFaces();

		double dt = computeTimeStep();
		solveRusanov();

		for (Cell &c : mesh.getCells()) {
			if (c.type == CellType::Ghost)
				continue;

			Conserved totalFlux;
			for (size_t fIdx : c.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				if (c.id == f.cellL) {
					totalFlux -= f.flux * f.area;
				} else {
					totalFlux += f.flux * f.area;
				}
			}

			c.U += totalFlux * (dt * c.volumeInv);
			c.U.rw -= c.U.rho * GRAVITY * dt;
			c.U.E -= c.U.rw * GRAVITY * dt;
		}

		return dt;
	}

	void solve(double totalTime) {
		mesh.initAtmosphericEquilibrium();

		double currentTime = 0.0;
		while (currentTime < totalTime) {
			double dt = updatePhysics();
			currentTime += dt;
			std::cout << std::format("Time: {:.3f} / {:.3f} (dt: {:.3e})\n", currentTime, totalTime, dt);
		}
	}
};