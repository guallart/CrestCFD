#pragma once

#include "crest_cfd/core/conserved.hpp"
#include "crest_cfd/core/primitive.hpp"
#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/io/pvd.hpp"
#include "crest_cfd/io/vtu.hpp"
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

	Solver(Mesh &m, SourceTermType src, RiemannSolverType rs, std::vector<BoundaryPatch> bcs)
		: mesh(m), sourceTerm(src), riemannSolver(rs), patches(bcs) {
		size_t totalCells = mesh.cells.size();
		cellLimiters.resize(totalCells, 1.0);
		cellMins.resize(totalCells);
		cellMaxs.resize(totalCells);
		UOld.resize(totalCells);
		precomputeLeastSquares(mesh);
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

	void precomputeLeastSquares(Mesh &mesh) {
		for (Cell &cell : mesh.getCells()) {
			cell.lsCoeffs.resize(cell.facesIdx.size(), Vector(0, 0, 0));

			double M[3][3] = {{0.0}};

			for (size_t fIdx : cell.facesIdx) {
				const Face &face = mesh.faces[fIdx];
				int neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
				const Cell &neighbor = mesh.cells[neighborIdx];
				const Vector dr = cell.center - neighbor.center;

				double dist = (neighbor.center - cell.center).norm();
				double weight = 1.0 / dist;

				M[0][0] += weight * dr.x * dr.x;
				M[0][1] += weight * dr.x * dr.y;
				M[0][2] += weight * dr.x * dr.z;
				M[1][1] += weight * dr.y * dr.y;
				M[1][2] += weight * dr.y * dr.z;
				M[2][2] += weight * dr.z * dr.z;
			}
			M[1][0] = M[0][1];
			M[2][0] = M[0][2];
			M[2][1] = M[1][2];

			double Minv[3][3];
			invert3x3(M, Minv);

			for (size_t k = 0; k < cell.facesIdx.size(); ++k) {
				const Face &face = mesh.faces[cell.facesIdx[k]];
				int neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
				const Cell &neighbor = mesh.cells[neighborIdx];

				Vector dr = neighbor.center - cell.center;
				double dist = dr.norm();
				double weight = 1.0 / dist;

				double w_dr_x = weight * dr.x;
				double w_dr_y = weight * dr.y;
				double w_dr_z = weight * dr.z;

				cell.lsCoeffs[k].x = Minv[0][0] * w_dr_x + Minv[0][1] * w_dr_y + Minv[0][2] * w_dr_z;
				cell.lsCoeffs[k].y = Minv[1][0] * w_dr_x + Minv[1][1] * w_dr_y + Minv[1][2] * w_dr_z;
				cell.lsCoeffs[k].z = Minv[2][0] * w_dr_x + Minv[2][1] * w_dr_y + Minv[2][2] * w_dr_z;
			}
		}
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

#pragma omp parallel for
		for (Cell &cell : mesh.getCells()) {

			for (size_t j = 0; j < cell.facesIdx.size(); ++j) {
				const Face &face = mesh.faces[cell.facesIdx[j]];
				int neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
				const Cell &neighbor = mesh.cells[neighborIdx];
				const Vector &c_ij = cell.lsCoeffs[j];

				double dRho = neighbor.prim.rho - cell.prim.rho;
				double dU = neighbor.prim.u - cell.prim.u;
				double dV = neighbor.prim.v - cell.prim.v;
				double dW = neighbor.prim.w - cell.prim.w;
				double dP = neighbor.prim.p - cell.prim.p;
				double dRphi = neighbor.prim.rphi - cell.prim.rphi;

				cell.grads.rho += c_ij * dRho;
				cell.grads.u += c_ij * dU;
				cell.grads.v += c_ij * dV;
				cell.grads.w += c_ij * dW;
				cell.grads.p += c_ij * dP;
				cell.grads.rphi += c_ij * dRphi;
			}
		}

		for (Cell &g : mesh.getGhostCells()) {
			g.grads.reset();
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

	void run(const SimulationConfig &config) {
		std::filesystem::create_directories(config.outputDirectory);

		std::string fullLogPath = config.outputDirectory + config.logFilename;
		std::ofstream outFile(fullLogPath);

		if (!outFile.is_open()) {
			std::cerr << "CRITICAL ERROR: Could not open log file " << fullLogPath << "\n";
			return;
		}

		outFile << "iteration;time;dt;mass;xMomentum;yMomentum;zMomentum;energy;kinetic_energy\n";

		std::string pvdFilename = config.outputDirectory + config.outputPrefix + ".pvd";
		PvdSeriesWriter pvdWriter(pvdFilename);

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

		while (time <= config.endTime) {
			bool isOutputStep = (time >= nextOutputTime);

			if (isOutputStep) {
				auto localFileName = std::format("{}_{:03}.vtu", config.outputPrefix, fileCount++);
				auto fullPath = std::format("{}{}", config.outputDirectory, localFileName);
				exportMeshData(mesh, fullPath, config.outputFormat);
				pvdWriter.addStep(time, localFileName);

				Conserved mags = computeTotalMagnitudes();
				outFile << std::format("{};{};{};{};{};{};{};{};{}\n", iterCount, time, dt, mags.rho, mags.ru, mags.rv, mags.rw,
									   mags.E, mags.rphi);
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

				std::cout << std::format("Iter: {:>6} ({:>5.1f} %) | Time: {:.4f} | dt: {:8.4e} | Elapsed: {} | ETC: {}\n",
										 iterCount, 100 * progress, time, dt, formatTime(elapsedSec), etcStr);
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

		auto currentTime = std::chrono::steady_clock::now();
		std::chrono::duration<double> elapsed = currentTime - startTime;
		double elapsedSec = elapsed.count();
		std::cout << std::format("Iter: {:>6} ({:>5.1f} %) | Time: {:.4f} | dt: {:8.4e} | Elapsed: {} | ETC: Finished\n",
								 iterCount, 100.0, time, dt, formatTime(elapsedSec));
	}
};