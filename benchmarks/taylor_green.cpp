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

#include <cassert>
#include <filesystem>
#include <format>

int main() {
	size_t Nx = 32;
	size_t Ny = 32;
	size_t Nz = 32;

	double Lx = 2.0 * PI;
	double Ly = 2.0 * PI;
	double Lz = 2.0 * PI;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initFn = [Lx, Lz](const Vector &pos) -> Conserved {
		double rho = 1.0;

		double k = 1.0;
		double u = std::sin(k * pos.x) * std::cos(k * pos.y) * std::cos(k * pos.z);
		double v = -std::cos(k * pos.x) * std::sin(k * pos.y) * std::cos(k * pos.z);
		double w = 0.0;

		double pressure = 100 + rho / 16.0 * ((std::cos(2 * pos.z) + 2.0) * (std::cos(2 * pos.x) + std::cos(2 * pos.y)) - 2.0);
		double energy = pressure / (GAMMA - 1.0) + rho * (u * u + v * v + w * w);

		double phi = 0.0;

		return Conserved(rho, rho * u, rho * v, rho * w, energy, phi);
	};

	initializeMesh(initFn, mesh);

	std::unordered_map<FaceType, AnyBC> bcMap;
	bcMap[FaceType::Top] = PeriodicBC(mesh, Vector(0.0, 0.0, -Lz));
	bcMap[FaceType::Bottom] = PeriodicBC(mesh, Vector(0.0, 0.0, Lz));
	bcMap[FaceType::West] = PeriodicBC(mesh, Vector(-Lx, 0.0, 0.0));
	bcMap[FaceType::East] = PeriodicBC(mesh, Vector(Lx, 0.0, 0.0));
	bcMap[FaceType::North] = PeriodicBC(mesh, Vector(0.0, -Ly, 0.0));
	bcMap[FaceType::South] = PeriodicBC(mesh, Vector(0.0, Ly, 0.0));
	std::vector<BoundaryPatch> boundaryPatches = getBoundaryPatches(bcMap, mesh);

	HLLCSolver riemannSolver;
	NoSource sourceTerm;

	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	SimulationConfig config;
	config.endTime = 15.0;
	config.outputInterval = 0.02;
	config.outputDirectory = "./runs/taylor_green/";
	config.outputPrefix = "taylor_green";
	config.logFilename = "taylor_green_magnitudes.csv";
	config.consoleOutputInterval = 200;
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);

	return 0;
}