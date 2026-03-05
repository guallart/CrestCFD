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
	size_t Nx = 100;
	size_t Ny = 1;
	size_t Nz = 100;

	double Lx = 1.0;
	double Ly = 0.05;
	double Lz = 1.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initFn = [Lx, Lz](const Vector &pos) -> Conserved {
		double u, rho;
		if (std::abs(pos.z - Lz / 2.0) < 0.25 * Lz) {
			u = 0.5;
			rho = 2.0;
		} else {
			u = -0.5;
			rho = 1.0;
		}

		double amplitude = 0.01;
		double mode = 1.0;
		double w = amplitude * std::sin(2.0 * PI * mode * pos.x / Lx);

		double pressure = 2.5;

		double kineticEnergy = 0.5 * rho * (u * u + w * w);
		double E = pressure / (GAMMA - 1.0) + kineticEnergy;

		return Conserved(rho, rho * u, 0.0, rho * w, E, 0.0);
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
	config.endTime = 30;
	config.outputInterval = 0.05;
	config.outputDirectory = "./runs/kelvin_helmholtz/";
	config.outputPrefix = "kelvin_helmholtz";
	config.logFilename = "kelvin_helmholtz_magnitudes.csv";
	config.consoleOutputInterval = 200;
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);

	return 0;
}