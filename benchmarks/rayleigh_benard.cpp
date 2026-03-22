#include "crest_cfd/config.hpp"
#include "crest_cfd/core/math.hpp"
#include "crest_cfd/io/io.hpp"
#include "crest_cfd/mesh/mesh.hpp"
#include "crest_cfd/mesh/mesh_builder.hpp"
#include "crest_cfd/physics/boundary_condition.hpp"
#include "crest_cfd/physics/riemann_solver.hpp"
#include "crest_cfd/physics/source_term.hpp"
#include "crest_cfd/simulation_config.hpp"
#include "crest_cfd/solver.hpp"

#include <cmath>
#include <filesystem>
#include <format>

int main() {
	size_t Nx = 64 * 3;
	size_t Ny = 1;
	size_t Nz = 36 * 3;

	double Lx = 16.0;
	double Ly = 0.05;
	double Lz = 9.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initFn = [Lx, Lz](const Vector &pos) -> Conserved {
		double rho_bot = 1.0;
		double rho_top = 2.0;
		double g = 1.0;
		double p_ref = 100.0;

		double z = pos.z;
		double rho = rho_bot + (rho_top - rho_bot) * (z / Lz);
		double p = p_ref + g * rho_bot * (Lz - z) + g * (rho_top - rho_bot) / (2.0 * Lz) * (Lz * Lz - z * z);

		double amplitude = 0.05;
		double w = amplitude * std::sin(2.0 * PI * pos.x / Lx) * std::sin(PI * z / Lz);

		double E = p / (GAMMA - 1.0) + 0.5 * rho * w * w;
		double phi = 1.0 - (z / Lz);

		return Conserved(rho, 0.0, 0.0, rho * w, E, rho * phi);
	};

	initializeMesh(initFn, mesh);

	std::unordered_map<FaceType, AnyBC> bcMap;
	bcMap[FaceType::Bottom] = SlipWallBC();
	bcMap[FaceType::Top] = SlipWallBC();
	bcMap[FaceType::West] = SlipWallBC();
	bcMap[FaceType::East] = SlipWallBC();
	bcMap[FaceType::North] = PeriodicBC(mesh, Vector(0.0, -Ly, 0.0));
	bcMap[FaceType::South] = PeriodicBC(mesh, Vector(0.0, Ly, 0.0));
	std::vector<BoundaryPatch> boundaryPatches = getBoundaryPatches(bcMap, mesh);

	HLLCSolver riemannSolver;
	GravitySource sourceTerm;
	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	SimulationConfig config;
	config.endTime = 100.0;
	config.outputInterval = 0.1;
	config.outputDirectory = "./runs/rayleigh_benard/";
	config.outputPrefix = "rayleigh_benard";
	config.logFilename = "rayleigh_benard_magnitudes.csv";
	config.consoleOutputInterval = 200;
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);
	return 0;
}