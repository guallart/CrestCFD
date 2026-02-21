#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	size_t Nx = 50;
	size_t Ny = 10;
	size_t Nz = 50;

	double Lx = 100.0;
	double Ly = 20.0;
	double Lz = 100.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initializer = [](const Vector &) -> Conserved {
		return Conserved(1.0, 0.0, 0.0, 0.0, 100000.0 / (GAMMA - 1.0), 0.0);
	};

	Vector velInit(0.0, 0.0, 0.0);
	Vector velUpper(1.0, 0.0, 0.0);

	Solver solver(mesh);
	solver.meshInitializer = std::make_unique<GeneralInitializer>(initializer);
	solver.sourceTerm = std::make_unique<NoSource>();

	solver.topBC = std::make_unique<VelocityInletBC>(velUpper);
	solver.bottomBC = std::make_unique<SlipWallBC>();
	solver.westBC = std::make_unique<SlipWallBC>();
	solver.eastBC = std::make_unique<SlipWallBC>();
	solver.northBC = std::make_unique<SlipWallBC>();
	solver.southBC = std::make_unique<SlipWallBC>();
	
	solver.build();

	double outputInterval = 0.02;
	double nextOutputTime = 0.0;

	size_t fileCount = 0;
	size_t iterCount = 0;

	while (!mesh.checkNans()) {
		if (solver.time >= nextOutputTime) {
			auto fileName = std::format("./benchmarks/cavity_flow/outputs/cavity_flow_{:03}.vtk", fileCount++);
			saveToVtk(mesh, fileName);
			nextOutputTime += outputInterval;
		}

		double dt = solver.updateStep();
		std::cout << std::format("Iter: {}    Time: {:.4f}    dt: {:8.4e}\n", iterCount++, solver.time, dt);
	}

	return 0;
}