#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	size_t Nx = 200;
	size_t Ny = 1;
	size_t Nz = 200;

	double Lx = 100.0;
	double Ly = 10.0;
	double Lz = 100.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	Vector velInit(0.0, 0.0, 0.0);
	Vector velUpper(1.0, 0.0, 0.0);
	Vector velLower(-1.0, 0.0, 0.0);

	auto initFn = [velUpper, velLower, Lz](const Vector &pos) -> Conserved {
		if (pos.z < Lz / 2.0) {
			return Conserved(1.0, velLower.x, velLower.y, velLower.z, 100000.0 / (GAMMA - 1.0), 0.0);
		} else {
			return Conserved(1.0, velUpper.x, velUpper.y, velUpper.z, 100000.0 / (GAMMA - 1.0), 0.0);
		}
	};

	auto velocityFn = [velUpper, velLower, Lz](const Vector &pos) -> Vector {
		if (pos.z < Lz / 2.0) {
			return velLower;
		} else {
			return velUpper;
		}
	};

	Solver solver(mesh);
	solver.meshInitializer = std::make_unique<GeneralInitializer>(initFn);
	solver.sourceTerm = std::make_unique<NoSource>();

	solver.topBC = std::make_unique<SlipWallBC>();
	solver.bottomBC = std::make_unique<SlipWallBC>();
	solver.westBC = std::make_unique<VelocityInletBC>(velocityFn);
	solver.eastBC = std::make_unique<VelocityInletBC>(velocityFn);
	solver.northBC = std::make_unique<SlipWallBC>();
	solver.southBC = std::make_unique<SlipWallBC>();

	solver.build();

	double outputInterval = 0.02;
	double nextOutputTime = 0.0;

	size_t fileCount = 0;
	size_t iterCount = 0;

	while (!mesh.checkNans()) {
		if (solver.time >= nextOutputTime) {
			auto fileName = std::format("./benchmarks/kelvin_helmholtz/outputs/kelvin_helmholtz_{:03}.vtk", fileCount++);
			saveToVtk(mesh, fileName);
			nextOutputTime += outputInterval;
		}

		double dt = solver.updateStep();
		std::cout << std::format("Iter: {}    Time: {:.4f}    dt: {:8.4e}\n", iterCount++, solver.time, dt);
	}

	return 0;
}