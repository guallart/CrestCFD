#pragma once

#include "boundary_condition.hpp"
#include "cell.hpp"
#include "conserved.hpp"
#include "face.hpp"
#include "mesh.hpp"
#include "mesh_initializer.hpp"
#include "primitive.hpp"
#include "profiles.hpp"
#include "riemann_solver.hpp"
#include "source_term.hpp"
#include "vector.hpp"

#include <memory>

class Solver {
  public:
	bool isBuilt = false;
	Mesh &mesh;
	double time = 0.0;
	double dt;
	std::vector<double> cellLimiters;
	std::vector<Primitive> cellMins;
	std::vector<Primitive> cellMaxs;
	std::vector<Conserved> UOld;

	std::unique_ptr<BoundaryCondition> topBC;
	std::unique_ptr<BoundaryCondition> bottomBC;
	std::unique_ptr<BoundaryCondition> westBC;
	std::unique_ptr<BoundaryCondition> eastBC;
	std::unique_ptr<BoundaryCondition> northBC;
	std::unique_ptr<BoundaryCondition> southBC;

	std::unique_ptr<MeshInitializer> meshInitializer;
	std::unique_ptr<SourceTerm> sourceTerm;
	std::unique_ptr<RiemannSolver> riemannSolver;

	Solver(Mesh &mesh) : mesh(mesh) {
		size_t totalCells = mesh.cells.size();
		cellLimiters.resize(totalCells, 1.0);
		cellMins.resize(totalCells);
		cellMaxs.resize(totalCells);
		UOld.resize(totalCells);
	}

	void build() {
		if (!topBC)
			throw std::runtime_error("Solver build failed: topBC is not set.");
		if (!bottomBC)
			throw std::runtime_error("Solver build failed: bottomBC is not set.");
		if (!westBC)
			throw std::runtime_error("Solver build failed: westBC is not set.");
		if (!eastBC)
			throw std::runtime_error("Solver build failed: eastBC is not set.");
		if (!northBC)
			throw std::runtime_error("Solver build failed: northBC is not set.");
		if (!southBC)
			throw std::runtime_error("Solver build failed: southBC is not set.");

		if (!sourceTerm)
			throw std::runtime_error("Solver build failed: sourceTerm is not set.");
		if (!meshInitializer)
			throw std::runtime_error("Solver build failed: meshInitializer is not set.");
		if (!riemannSolver)
			throw std::runtime_error("Solver build failed: riemannSolver is not set.");

		meshInitializer->initialize(mesh);
		isBuilt = true;
	}

	double computeTimeStep() {
		double maxInverseDt = EPSILON;

		for (const Cell &c : mesh.getCells()) {
			double c_sound = c.U.getSpeedOfSound();

			double u = std::abs(c.U.ru / c.U.rho);
			double v = std::abs(c.U.rv / c.U.rho);
			double w = std::abs(c.U.rw / c.U.rho);

			double invDtX = (u + c_sound) / c.dx;
			double invDtY = (v + c_sound) / c.dy;
			double invDtZ = (w + c_sound) / c.dz;

			maxInverseDt = std::max(maxInverseDt, invDtX + invDtY + invDtZ);
		}

		double dt = CFL / maxInverseDt;
		return std::min(dt, MAX_DT);
	}

	void computeSlopeLimiters() {
		constexpr double K = 5.0;

#pragma omp parallel for
		for (size_t i = 0; i < mesh.cellCount; ++i) {
			Cell &c = mesh.cells[i];

			cellMins[i] = c.prim;
			cellMaxs[i] = c.prim;

			for (size_t fIdx : c.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				int neighborIdx = (f.cellL == c.id) ? f.cellR : f.cellL;
				const Cell &neighbour = mesh.cells[neighborIdx];

				cellMins[i].min(neighbour.prim);
				cellMaxs[i].max(neighbour.prim);
			}
		}

#pragma omp parallel for
		for (size_t i = 0; i < mesh.cellCount; ++i) {
			Cell &c = mesh.cells[i];

			double dx = std::cbrt(c.volume);
			double epsilon_sq = std::pow(K * dx, 3);
			double phi_cell = 1.0;

			for (size_t fIdx : c.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				Vector r_vec = f.center - c.center;

				auto computeVarLimiter = [&](double U_val, double grad_dot_r, double U_min_val, double U_max_val) -> double {
					if (grad_dot_r > EPSILON) {
						return venkatakrishnan(U_max_val - U_val, grad_dot_r, epsilon_sq);
					} else if (grad_dot_r < -EPSILON) {
						return venkatakrishnan(U_min_val - U_val, grad_dot_r, epsilon_sq);
					}
					return 1.0;
				};

				double phi_rho = computeVarLimiter(c.U.rho, c.grads.rho.dot(r_vec), cellMins[i].rho, cellMaxs[i].rho);
				double phi_u = computeVarLimiter(c.U.ru, c.grads.u.dot(r_vec), cellMins[i].u, cellMaxs[i].u);
				double phi_v = computeVarLimiter(c.U.rv, c.grads.v.dot(r_vec), cellMins[i].v, cellMaxs[i].v);
				double phi_w = computeVarLimiter(c.U.rw, c.grads.w.dot(r_vec), cellMins[i].w, cellMaxs[i].w);
				double phi_p = computeVarLimiter(c.U.E, c.grads.p.dot(r_vec), cellMins[i].p, cellMaxs[i].p);
				double phi_rphi = computeVarLimiter(c.U.rphi, c.grads.rphi.dot(r_vec), cellMins[i].rphi, cellMaxs[i].rphi);

				double phi_face = std::min({phi_rho, phi_u, phi_v, phi_w, phi_p, phi_rphi});
				phi_cell = std::min(phi_cell, phi_face);
			}

			cellLimiters[i] = std::max(0.0, phi_cell);
		}
	}

	void reconstructAtFaces() {
#pragma omp parallel for
		for (Face &f : mesh.faces) {
			const Cell &cL = mesh.cells[f.cellL];
			const Cell &cR = mesh.cells[f.cellR];

			double phiL = cellLimiters[f.cellL];
			double phiR = cellLimiters[f.cellR];

			Vector r_L = f.center - cL.center;
			Primitive WL;
			WL.rho = cL.prim.rho + phiL * cL.grads.rho.dot(r_L);
			WL.u = cL.prim.u + phiL * cL.grads.u.dot(r_L);
			WL.v = cL.prim.v + phiL * cL.grads.v.dot(r_L);
			WL.w = cL.prim.w + phiL * cL.grads.w.dot(r_L);
			WL.p = cL.prim.p + phiL * cL.grads.p.dot(r_L);
			WL.rphi = cL.prim.rphi + phiL * cL.grads.rphi.dot(r_L);

			Vector r_R = f.center - cR.center;
			Primitive WR;
			WR.rho = cR.prim.rho + phiR * cR.grads.rho.dot(r_R);
			WR.u = cR.prim.u + phiR * cR.grads.u.dot(r_R);
			WR.v = cR.prim.v + phiR * cR.grads.v.dot(r_R);
			WR.w = cR.prim.w + phiR * cR.grads.w.dot(r_R);
			WR.p = cR.prim.p + phiR * cR.grads.p.dot(r_R);
			WR.rphi = cR.prim.rphi + phiR * cR.grads.rphi.dot(r_R);

			f.UL.fromPrimitive(WL);
			f.UR.fromPrimitive(WR);
		}
	}

	void computeGradients() {
#pragma omp parallel for
		for (Cell &c : mesh.getAllCells()) {
			c.prim = c.U.toPrimitive();
			c.grads.reset();
		}

		// TODO: precompute face coloring and paralellize face loop.
		// now I'm repeating calculations
#pragma omp parallel for
		for (Cell &cell : mesh.getCells()) {
			for (size_t fIdx : cell.facesIdx) {
				const Face &face = mesh.faces[fIdx];

				int neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
				Cell &neighbor = mesh.cells[neighborIdx];

				double distC = (cell.center - face.center).norm();
				double distN = (neighbor.center - face.center).norm();
				double w = distN / (distC + distN);

				double avgRho = w * cell.prim.rho + (1 - w) * neighbor.prim.rho;
				double avgU = w * cell.prim.u + (1 - w) * neighbor.prim.u;
				double avgV = w * cell.prim.v + (1 - w) * neighbor.prim.v;
				double avgW = w * cell.prim.w + (1 - w) * neighbor.prim.w;
				double avgP = w * cell.prim.p + (1 - w) * neighbor.prim.p;
				double avgRphi = w * cell.prim.rphi + (1 - w) * neighbor.prim.rphi;

				Vector outwardNormal = (face.cellL == cell.id) ? face.normal : face.normal * (-1.0);
				Vector geometricFlux = outwardNormal * face.area;

				cell.grads.rho += geometricFlux * avgRho;
				cell.grads.u += geometricFlux * avgU;
				cell.grads.v += geometricFlux * avgV;
				cell.grads.w += geometricFlux * avgW;
				cell.grads.p += geometricFlux * avgP;
				cell.grads.rphi += geometricFlux * avgRphi;
			}

			cell.grads.rho *= cell.volumeInv;
			cell.grads.u *= cell.volumeInv;
			cell.grads.v *= cell.volumeInv;
			cell.grads.w *= cell.volumeInv;
			cell.grads.p *= cell.volumeInv;
			cell.grads.rphi *= cell.volumeInv;
		}

		for (Cell &g : mesh.getGhostCells()) {
			g.grads.reset();
		}
	}

	void computeFluxesRusanov() {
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

	void setBoundaryConditions() {
		for (Cell &ghost : mesh.getGhostCells()) {
			const Face &f = mesh.faces[ghost.facesIdx[0]];
			const Cell &inner = mesh.cells[ghost.innerCellIdx];

			if (f.type == FaceType::North) {
				northBC->apply(ghost, inner, f);
			} else if (f.type == FaceType::South) {
				southBC->apply(ghost, inner, f);
			} else if (f.type == FaceType::East) {
				eastBC->apply(ghost, inner, f);
			} else if (f.type == FaceType::West) {
				westBC->apply(ghost, inner, f);
			} else if (f.type == FaceType::Top) {
				topBC->apply(ghost, inner, f);
			} else { // f.type == FaceType::Bottom
				bottomBC->apply(ghost, inner, f);
			}
		}
	}

	void computeResiduals() {
		setBoundaryConditions();
		computeGradients();
		computeSlopeLimiters();
		reconstructAtFaces();
		riemannSolver->computeFluxes(mesh);
	}

	void applyRKStage(double dt, double alpha, double beta) {
#pragma omp parallel for
		for (size_t i = 0; i < mesh.cellCount; ++i) {
			Cell &c = mesh.cells[i];

			Conserved fluxDivergence;
			for (size_t fIdx : c.facesIdx) {
				const Face &f = mesh.faces[fIdx];
				double sign = c.id == f.cellL ? -1.0 : 1.0;
				fluxDivergence += sign * f.flux * f.area;
			}

			Conserved L_U = fluxDivergence * c.volumeInv + sourceTerm->compute(c);
			c.U = alpha * UOld[i] + beta * (c.U + L_U * dt);
		}
	}

	double updateStep() {
		if (!isBuilt) {
			throw std::runtime_error("Solver must be built before calling updateStep().");
		}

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

		if (mesh.checkNans()) {
			std::cerr << "NaNs detected after update step. Aborting.\n";
			std::exit(1);
		}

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