#include "boundary_condition.hpp"
#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "riemann_solver.hpp"
#include "solver.hpp"
#include "source_term.hpp"
#include "vtk.hpp"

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

	double outputInterval = 0.02;
	double nextOutputTime = 0.0;

	size_t fileCount = 0;
	size_t iterCount = 0;

	while (!mesh.checkNans()) {
		bool fileSaved = false;
		if (solver.time >= nextOutputTime) {
			auto fileName = std::format("./benchmarks/cavity_flow/outputs/cavity_flow_{:03}.vtk", fileCount++);
			saveToVtk(mesh, fileName);
			nextOutputTime += outputInterval;
			fileSaved = true;
		}

		double dt = solver.updateStep();

		std::cout << std::format("Iter: {}    Time: {:.4f}    dt: {:8.4e}    {}\n", iterCount++, solver.time, dt,
								 fileSaved ? "Output saved" : "");
	}

	return 0;
}