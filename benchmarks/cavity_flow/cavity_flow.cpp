#include "boundary_condition.hpp"
#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "riemann_solver.hpp"
#include "solver.hpp"
#include "source_term.hpp"
#include "simulation_config.hpp"

#include <cassert>
#include <format>
#include <unordered_map>

int main() {
	size_t Nx = 50;
	size_t Ny = 1;
	size_t Nz = 50;

	double Lx = 1.0;
	double Ly = 0.02;
	double Lz = 1.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initFn = [](const Vector &) -> Conserved { return Conserved(1.0, 0.0, 0.0, 0.0, 100.0 / (GAMMA - 1.0), 0.0); };
	initializeMesh(initFn, mesh);

	auto velocityFn = [](const Vector &) -> Vector { return Vector(1.0, 0.0, 0.0); };

	std::unordered_map<FaceType, AnyBC> bcMap;

	bcMap[FaceType::Top] = MovingWallBC(velocityFn);
	bcMap[FaceType::Bottom] = NoSlipWallBC();
	bcMap[FaceType::West] = NoSlipWallBC();
	bcMap[FaceType::East] = NoSlipWallBC();
	bcMap[FaceType::North] = PeriodicBC(mesh, Vector(0.0, -Ly, 0.0));
	bcMap[FaceType::South] = PeriodicBC(mesh, Vector(0.0, Ly, 0.0));

	std::vector<BoundaryPatch> boundaryPatches = getBoundaryPatches(bcMap, mesh);

	RusanovSolver riemannSolver;
	NoSource sourceTerm;

	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	SimulationConfig config;
	config.endTime = 3.0;
	config.outputInterval = 0.1;
	config.outputDirectory = "./benchmarks/cavity_flow/outputs/";
	config.outputPrefix = "cavity_flow";
	config.logFilename = "magnitudes.csv";
	config.consoleOutputInterval = 50;
	config.nanCheckInterval = 100;

	solver.run(config);

	return 0;
}