#pragma once

#include "crest_cfd/core/conserved.hpp"
#include "crest_cfd/core/primitive.hpp"
#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/io/csv_magnitudes_writer.hpp"
#include "crest_cfd/io/logger.hpp"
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
				size_t neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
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
				size_t neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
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
				size_t neighborIdx = (f.cellL == c.id) ? f.cellR : f.cellL;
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

				double phi_rho = computeVarLimiter(c.prim.rho, c.grads.rho.dot(r_vec), cellMins[i].rho, cellMaxs[i].rho);
				double phi_u = computeVarLimiter(c.prim.u, c.grads.u.dot(r_vec), cellMins[i].u, cellMaxs[i].u);
				double phi_v = computeVarLimiter(c.prim.v, c.grads.v.dot(r_vec), cellMins[i].v, cellMaxs[i].v);
				double phi_w = computeVarLimiter(c.prim.w, c.grads.w.dot(r_vec), cellMins[i].w, cellMaxs[i].w);
				double phi_p = computeVarLimiter(c.prim.p, c.grads.p.dot(r_vec), cellMins[i].p, cellMaxs[i].p);
				double phi_rphi = computeVarLimiter(c.prim.rphi, c.grads.rphi.dot(r_vec), cellMins[i].rphi, cellMaxs[i].rphi);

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
			WL.rho = std::max(WL.rho, EPSILON);
			WL.p = std::max(WL.p, EPSILON);

			Vector r_R = f.center - cR.center;
			Primitive WR;
			WR.rho = cR.prim.rho + phiR * cR.grads.rho.dot(r_R);
			WR.u = cR.prim.u + phiR * cR.grads.u.dot(r_R);
			WR.v = cR.prim.v + phiR * cR.grads.v.dot(r_R);
			WR.w = cR.prim.w + phiR * cR.grads.w.dot(r_R);
			WR.p = cR.prim.p + phiR * cR.grads.p.dot(r_R);
			WR.rphi = cR.prim.rphi + phiR * cR.grads.rphi.dot(r_R);
			WR.rho = std::max(WR.rho, EPSILON);
			WR.p = std::max(WR.p, EPSILON);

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
				size_t neighborIdx = (face.cellL == cell.id) ? face.cellR : face.cellL;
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

	void computeWALEViscosity(double mu_lam = 1.0e-5, double Cw = 0.325) {
		const double Cw2 = Cw * Cw;

#pragma omp parallel for
		for (size_t i = 0; i < mesh.cellCount; ++i) {
			Cell &c = mesh.cells[i];

			const double g00 = c.grads.u.x, g01 = c.grads.u.y, g02 = c.grads.u.z;
			const double g10 = c.grads.v.x, g11 = c.grads.v.y, g12 = c.grads.v.z;
			const double g20 = c.grads.w.x, g21 = c.grads.w.y, g22 = c.grads.w.z;

			const double g200 = g00 * g00 + g01 * g10 + g02 * g20;
			const double g201 = g00 * g01 + g01 * g11 + g02 * g21;
			const double g202 = g00 * g02 + g01 * g12 + g02 * g22;
			const double g210 = g10 * g00 + g11 * g10 + g12 * g20;
			const double g211 = g10 * g01 + g11 * g11 + g12 * g21;
			const double g212 = g10 * g02 + g11 * g12 + g12 * g22;
			const double g220 = g20 * g00 + g21 * g10 + g22 * g20;
			const double g221 = g20 * g01 + g21 * g11 + g22 * g21;
			const double g222 = g20 * g02 + g21 * g12 + g22 * g22;

			const double g2_kk = g200 + g211 + g222;
			const double third_g2_kk = g2_kk / 3.0;

			const double S00 = g00, S11 = g11, S22 = g22;
			const double S01 = 0.5 * (g01 + g10), S02 = 0.5 * (g02 + g20), S12 = 0.5 * (g12 + g21);
			const double S_sq = S00 * S00 + S11 * S11 + S22 * S22 + 2.0 * (S01 * S01 + S02 * S02 + S12 * S12);

			const double Sd00 = g200 - third_g2_kk;
			const double Sd11 = g211 - third_g2_kk;
			const double Sd22 = g222 - third_g2_kk;
			const double Sd01 = 0.5 * (g201 + g210);
			const double Sd02 = 0.5 * (g202 + g220);
			const double Sd12 = 0.5 * (g212 + g221);
			const double Sd_sq = Sd00 * Sd00 + Sd11 * Sd11 + Sd22 * Sd22 + 2.0 * (Sd01 * Sd01 + Sd02 * Sd02 + Sd12 * Sd12);

			const double sqrt_Sd_sq = std::sqrt(Sd_sq);
			const double sqrt_S_sq = std::sqrt(S_sq);
			const double num = Sd_sq * sqrt_Sd_sq;
			const double denom = S_sq * S_sq * sqrt_S_sq + Sd_sq * std::sqrt(sqrt_Sd_sq) + EPSILON;

			const double nu_t = Cw2 * c.volume_cbrt * c.volume_cbrt * (num / denom);
			c.mu_eff = mu_lam + c.prim.rho * nu_t;
		}

#pragma omp parallel for
		for (size_t i = mesh.cellCount; i < mesh.cells.size(); ++i) {
			mesh.cells[i].mu_eff = mesh.cells[mesh.cells[i].innerCellIdx].mu_eff;
		}
	}

	void computeViscousFluxes() {
#pragma omp parallel for
		for (Face &f : mesh.faces) {
			const Cell &cL = mesh.cells[f.cellL];
			const Cell &cR = mesh.cells[f.cellR];

			// Interpolate variables to face (simple arithmetic mean for basic meshes)
			double mu_f = 0.5 * (cL.mu_eff + cR.mu_eff);
			double u_f = 0.5 * (cL.prim.u + cR.prim.u);
			double v_f = 0.5 * (cL.prim.v + cR.prim.v);
			double w_f = 0.5 * (cL.prim.w + cR.prim.w);

			// Average gradients at the face
			Vector grad_u = 0.5 * (cL.grads.u + cR.grads.u);
			Vector grad_v = 0.5 * (cL.grads.v + cR.grads.v);
			Vector grad_w = 0.5 * (cL.grads.w + cR.grads.w);

			// Divergence of velocity
			double div_V = grad_u.x + grad_v.y + grad_w.z;

			// Viscous Stress Tensor components (tau_ij = mu * (2S_ij - 2/3 delta_ij div(V)))
			Vector tau_x(mu_f * (2.0 * grad_u.x - (2.0 / 3.0) * div_V), mu_f * (grad_u.y + grad_v.x),
						 mu_f * (grad_u.z + grad_w.x));

			Vector tau_y(tau_x.y, // Symmetric
						 mu_f * (2.0 * grad_v.y - (2.0 / 3.0) * div_V), mu_f * (grad_v.z + grad_w.y));

			Vector tau_z(tau_x.z, // Symmetric
						 tau_y.z, // Symmetric
						 mu_f * (2.0 * grad_w.z - (2.0 / 3.0) * div_V));

			// Project stress tensor onto face normal vector
			double tau_nx = tau_x.dot(f.normal);
			double tau_ny = tau_y.dot(f.normal);
			double tau_nz = tau_z.dot(f.normal);

			// Work done by viscous stresses (adds to energy flux)
			double viscous_work = u_f * tau_nx + v_f * tau_ny + w_f * tau_nz;

			f.flux.rho -= 0.0;
			f.flux.ru -= tau_nx;
			f.flux.rv -= tau_ny;
			f.flux.rw -= tau_nz;
			f.flux.E -= viscous_work; // Note: Fourier heat flux (-k dT/dn) should also be added here later
			f.flux.rphi -= 0.0;
		}
	}

	void computeResiduals() {
		applyBoundaryConditions();
		computeGradients();
		computeSlopeLimiters();
		reconstructAtFaces();
		riemannSolver.computeFluxes(mesh);
		computeWALEViscosity();
		computeViscousFluxes();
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
		CsvMagnitudesWriter csvWriter(fullLogPath);

		std::string pvdFilename = config.outputDirectory + config.outputPrefix + ".pvd";
		PvdSeriesWriter pvdWriter(pvdFilename);

		double nextOutputTime = 0.0;
		double dt = 0.0;
		size_t iterCount = 0;
		size_t fileCount = 0;

		logInfo(config, mesh);
		SimulationLogger logger(config.endTime);

		while (time <= config.endTime) {
			bool isOutputStep = (time >= nextOutputTime);

			if (isOutputStep) {
				auto fmt = getFormat(config.outputFormat);
				auto localFileName = std::format("{}_{:04}.{}", config.outputPrefix, fileCount++, fmt);
				auto fullPath = std::format("{}{}", config.outputDirectory, localFileName);
				exportMeshData(mesh, fullPath, config.outputFormat);
				pvdWriter.addStep(time, localFileName);

				Conserved mags = computeTotalMagnitudes();
				csvWriter.addStep(iterCount, time, dt, mags);

				nextOutputTime += config.outputInterval;
			}

			if (isOutputStep || iterCount % config.consoleOutputInterval == 0) {
				logger.logStep(iterCount, time, dt);
			}

			if (iterCount % config.nanCheckInterval == 0 && mesh.checkNans()) {
				logger.logDivergence(iterCount);
				break;
			}

			double timeToNextOutput = nextOutputTime - time;
			dt = updateStep(timeToNextOutput);
			iterCount++;
		}

		logger.logFinished(iterCount, time, dt);
	}
};