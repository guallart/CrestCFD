#pragma once

#include "crest_cfd/core/conserved.hpp"
#include "crest_cfd/core/primitive.hpp"
#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/io/vtk.hpp"
#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"
#include "crest_cfd/mesh/mesh_initializer.hpp"
#include "crest_cfd/physics/boundary_condition.hpp"
#include "crest_cfd/physics/riemann_solver.hpp"
#include "crest_cfd/physics/source_term.hpp"
#include "crest_cfd/simulation_config.hpp"

#include <chrono>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>

template <typename SourceTermType, typename RiemannSolverType> class Solver {
  public:
	Mesh &mesh;
	double time = 0.0;
	double dt;

	SourceTermType sourceTerm;
	RiemannSolverType riemannSolver;
	std::vector<BoundaryPatch> patches;

	std::vector<double> cellLimiters;
	std::vector<Primitive> cellMins;
	std::vector<Primitive> cellMaxs;
	std::vector<Conserved> UOld;

	Solver(Mesh &mesh, SourceTermType src, RiemannSolverType rs, std::vector<BoundaryPatch> bcs)
		: mesh(mesh), sourceTerm(src), riemannSolver(rs), patches(bcs) {
		size_t totalCells = mesh.cells.size();
		cellLimiters.resize(totalCells, 1.0);
		cellMins.resize(totalCells);
		cellMaxs.resize(totalCells);
		UOld.resize(totalCells);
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

	void applyBoundaryConditions() {
#pragma omp parallel for
		for (const BoundaryPatch &patch : patches) {
			std::visit(
				[&](auto &&actualBC) {
					for (size_t ghostIdx : patch.ghostCellIds) {
						Cell &ghostCell = mesh.cells[ghostIdx];
						const Cell &innerCell = mesh.cells[ghostCell.innerCellIdx];
						const Face &boundaryFace = mesh.faces[ghostCell.facesIdx[0]];
						actualBC.apply(ghostCell, innerCell, boundaryFace);
					}
				},
				patch.bc);
		}
	}

	void computeResiduals() {
		applyBoundaryConditions();
		computeGradients();
		computeSlopeLimiters();
		reconstructAtFaces();
		riemannSolver.computeFluxes(mesh);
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

			Conserved L_U = fluxDivergence * c.volumeInv + sourceTerm(c);
			c.U = alpha * UOld[i] + beta * (c.U + L_U * dt);
		}
	}

	double updateStep(double timeToNextOutput) {
		double CFL_dt = computeTimeStep();
		dt = std::min(CFL_dt, timeToNextOutput);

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

	Conserved computeTotalMagnitudes() {
		double totalMass = 0.0;
		double totalXMom = 0.0;
		double totalYMom = 0.0;
		double totalZMom = 0.0;
		double totalEnergy = 0.0;
		double totalKinetic = 0.0;

		const auto &cells = mesh.getCells();

#pragma omp parallel for reduction(+ : totalMass, totalXMom, totalYMom, totalZMom, totalEnergy, totalKinetic)
		for (size_t i = 0; i < cells.size(); ++i) {
			const double vol = cells[i].volume;
			const auto &U = cells[i].U;

			totalMass += U.rho * vol;
			totalXMom += U.ru * vol;
			totalYMom += U.rv * vol;
			totalZMom += U.rw * vol;
			totalEnergy += U.E * vol;

			double ke_density = 0.5 * (U.ru * U.ru + U.rv * U.rv + U.rw * U.rw) / U.rho;
			totalKinetic += ke_density * vol;
		}

		return Conserved(totalMass, totalXMom, totalYMom, totalZMom, totalEnergy, totalKinetic);
	}

#include <chrono>
#include <iomanip>

	void run(const SimulationConfig &config) {
		std::filesystem::create_directories(config.outputDirectory);

		std::string fullLogPath = config.outputDirectory + config.logFilename;
		std::ofstream outFile(fullLogPath);

		if (!outFile.is_open()) {
			std::cerr << "CRITICAL ERROR: Could not open log file " << fullLogPath << "\n";
			return;
		}

		outFile << "iteration;time;dt;mass;xMomentum;yMomentum;zMomentum;energy\n";

		double nextOutputTime = 0.0;
		double dt = 0.0;
		size_t iterCount = 0;
		size_t fileCount = 0;

		auto formatTime = [](double totalSeconds) -> std::string {
			if (totalSeconds < 0)
				return "00:00:00";
			int h = static_cast<int>(totalSeconds) / 3600;
			int m = (static_cast<int>(totalSeconds) % 3600) / 60;
			int s = static_cast<int>(totalSeconds) % 60;
			return std::format("{:02d}:{:02d}:{:02d}", h, m, s);
		};

		auto startTime = std::chrono::steady_clock::now();

		std::cout << "Starting simulation: " << config.outputPrefix << "\n";

		while (time < config.endTime) {
			bool isOutputStep = (time >= nextOutputTime);

			if (isOutputStep) {
				auto fileName = std::format("{}{}_{:03}.vtk", config.outputDirectory, config.outputPrefix, fileCount++);
				saveToVtk(mesh, fileName);

				Conserved mags = computeTotalMagnitudes();
				outFile << std::format("{};{};{};{};{};{};{};{}\n", iterCount, time, dt, mags.rho, mags.ru, mags.rv, mags.rw,
									   mags.E);
				outFile.flush();

				nextOutputTime += config.outputInterval;
			}

			if (isOutputStep || iterCount % config.consoleOutputInterval == 0) {
				auto currentTime = std::chrono::steady_clock::now();
				std::chrono::duration<double> elapsed = currentTime - startTime;
				double elapsedSec = elapsed.count();

				double progress = time / config.endTime;
				std::string etcStr = "--:--:--";

				if (progress > 0.001) {
					double totalEstimatedSec = elapsedSec / progress;
					etcStr = formatTime(totalEstimatedSec - elapsedSec);
				}

				std::cout << std::format("Iter: {:>6} | Time: {:.4f} | dt: {:8.4e} | Elapsed: {} | ETC: {}\n", iterCount, time,
										 dt, formatTime(elapsedSec), etcStr);
			}

			if (iterCount % config.nanCheckInterval == 0 && mesh.checkNans()) {
				std::cerr << "\n[CRITICAL] Simulation diverged at iteration " << iterCount << "\n";
				break;
			}

			double timeToNextOutput = nextOutputTime - time;
			dt = updateStep(timeToNextOutput);
			time += dt;
			iterCount++;
		}

		std::cout << "Simulation finished at t = " << time << "\n";
	}
};