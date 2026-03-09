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
	double Ly = 0.01;
	double Lz = 1.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initFn = [Lz](const Vector &pos) -> Conserved {
		Conserved U(1.0, pos.z / Lz, 0.0, 0.0, 0.0, 0.0);
		constexpr double pressure = 100.0;
		U.E = U.getEnergy(pressure);
		return U;
	};

	initializeMesh(initFn, mesh);

	auto velocityFn = [](const Vector &) -> Vector { return Vector(1.0, 0.0, 0.0); };
	std::unordered_map<FaceType, AnyBC> bcMap;
	bcMap[FaceType::Top] = MovingWallBC(velocityFn);
	bcMap[FaceType::Bottom] = NoSlipWallBC();
	bcMap[FaceType::West] = PeriodicBC(mesh, Vector(-Lx, 0.0, 0.0));
	bcMap[FaceType::East] = PeriodicBC(mesh, Vector(Lx, 0.0, 0.0));
	bcMap[FaceType::North] = PeriodicBC(mesh, Vector(0.0, -Ly, 0.0));
	bcMap[FaceType::South] = PeriodicBC(mesh, Vector(0.0, Ly, 0.0));
	std::vector<BoundaryPatch> boundaryPatches = getBoundaryPatches(bcMap, mesh);

	HLLCSolver riemannSolver;
	NoSource sourceTerm;

	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	SimulationConfig config;
	config.endTime = 5;
	config.outputInterval = 0.05;
	config.outputDirectory = "./runs/couette/";
	config.outputPrefix = "couette";
	config.logFilename = "couette_magnitudes.csv";
	config.consoleOutputInterval = 200;
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);

	return 0;
}