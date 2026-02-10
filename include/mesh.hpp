#pragma once

#include "cell.hpp"
#include "config.hpp"
#include "face.hpp"
#include "terrain.hpp"
#include "vector.hpp"

#include <algorithm>
#include <format>
#include <iomanip>
#include <iostream>
#include <ranges>
#include <span>
#include <string>
#include <unordered_set>
#include <vector>

/*
		 3             2
		 +-------------+  ---- x
		/|            /|
	   / |           / |
	 7/  |         6/  |
	 +-------------+   |
	/|   |         |   |
   / |   +---------|---+
  /  |  /0         |  /1
 y   | / |         | /
	 |/  |         |/
	 +-------------+
	 4   |         5
		 |
		 z
*/

class Mesh {
  public:
	std::vector<Vector> vertices;
	std::vector<Face> faces;
	std::vector<Cell> cells;
	std::vector<size_t> boundaryCellsIdx;
	double dx, dy;
	double Lx, Ly;
	size_t Nx, Ny;
	size_t cellCount;

	Mesh() {}

	std::span<Cell> getCells() {
		return {cells.data(), cellCount};
	}

	std::span<const Cell> getCells() const {
		return {cells.begin(), cellCount};
	}

	std::span<Cell> getGhostCells() {
		return {cells.data() + cellCount, cellCount + cells.size()};
	}

	std::span<const Cell> getGhostCells() const {
		return {cells.begin() + cellCount, cellCount + cells.size()};
	}

	void initAtmosphericEquilibrium() {
		for (auto &cell : getCells()) {
			cell.U.setToEquilibriumAtmosphere(cell.center.z);
		}
	}

	Vector getOrAddVertex(const Vector &vec, std::unordered_set<Vector> &verticesSet) {
		auto [v, inserted] = verticesSet.insert(vec);

		if (inserted) {
			v->setId(vertices.size());
			vertices.push_back(*v);
		}

		return *v;
	}

	Face getOrAddFace(Face face, std::unordered_set<Face> &facesSet, size_t currentCellId) {
		auto [it, inserted] = facesSet.insert(face);

		if (inserted) {
			face.setId(faces.size());
			face.cellL = currentCellId;
			face.cellR = -1;
			faces.push_back(face);
			return face;
		} else {
			size_t existingIdx = it->id;
			faces[existingIdx].cellR = currentCellId;
			return faces[existingIdx];
		}
	}

	double computeTimeStep() {
		double maxU = 0;
		for (const Cell &c : getCells()) {
			maxU = std::max(maxU, c.U.getVelocityMagSq());
		}
		maxU = std::sqrt(maxU);

		double x = std::min(Nx, Ny);
		double dt = CFL * x / maxU;
		return std::min(dt, MAX_DT);
	}

	double getSlopeLimiter() {
		// TODO
		return 1.0;
	}

	void reconstructAtFaces() {
		for (Face &f : faces) {
			Cell &cL = cells[f.cellL];
			Cell &cR = cells[f.cellR];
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
		for (Cell &c : getCells()) {
			c.grads.reset();
		}

		for (const auto &face : faces) {
			Cell &cL = cells[face.cellL];
			Cell &cR = cells[face.cellR];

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

		for (Cell c : getCells()) {
			c.grads.rho *= c.volumeInv;
			c.grads.ru *= c.volumeInv;
			c.grads.rv *= c.volumeInv;
			c.grads.rw *= c.volumeInv;
			c.grads.E *= c.volumeInv;
		}
	}

	void solveRusanov() {
		for (auto &f : faces) {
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
		for (Cell &ghost : getGhostCells()) {
			for (size_t fIdx : ghost.facesIdx) {
				const Face &f = faces[fIdx];
				if (f.type == FaceType::Interior) {
					continue;
				} else if (f.type == FaceType::Inlet) {
					Vector velocity(0.0, 0.0, 0.0);
					ghost.setInletCondition(velocity);
				} else if (f.type == FaceType::Outlet) {
					const Cell &inner = cells[ghost.innerCellIdx];
					ghost.setOutletCondition(inner);
				} else { // f.type == FaceType::Terrain
					const Cell &inner = cells[ghost.innerCellIdx];
					ghost.setTerrainCondition(inner, f.normal);
				}
			}
		}
	}

	void updatePhysics() {
		setBoundaryConditions();
		computeGradients();
		reconstructAtFaces();

		double dt = computeTimeStep();
		solveRusanov();

		for (Cell &c : getCells()) {
			if (c.type == CellType::Ghost)
				continue;

			Conserved totalFlux;
			for (size_t fIdx : c.facesIdx) {
				const Face &f = faces[fIdx];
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
	}
};