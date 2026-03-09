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

	auto initFn = [](const Vector &) -> Conserved { return Conserved(1.0, 0.0, 0.0, 0.0, 10000.0 / (GAMMA - 1.0), 0.0); };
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

	HLLCSolver riemannSolver;
	NoSource sourceTerm;

	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	SimulationConfig config;
	config.endTime = 20.0;
	config.outputInterval = 1.0;
	config.outputDirectory = "./runs/cavity_flow/";
	config.outputPrefix = "cavity_flow";
	config.logFilename = "cavity_flow_magnitudes.csv";
	config.consoleOutputInterval = 200;
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);

	return 0;
}