#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	size_t Nx = 41;
	size_t Ny = 41;
	size_t Nz = 41;

	double Lx = 41.0;
	double Ly = 41.0;
	double Lz = 41.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initializer = [](const Vector &) -> Conserved {
		return Conserved(1.0, 0.0, 0.0, 0.0, 100000.0 / (GAMMA - 1.0), 0.0);
	};

	Vector velInit(0.0, 0.0, 0.0);
	Vector velWest(10.0, 0.0, 0.0);
	Vector velEast(-10.0, 0.0, 0.0);

	auto sourceConditionWest = [Ly, Lz](const Vector &pos) -> bool {
		return pos.x <= 0.0 && std::abs(pos.y - Ly / 2.0) < 3.0 && std::abs(pos.z - Lz / 2.0) < 3.0;
	};
	auto sourceConditionEast = [Lx, Ly, Lz](const Vector &pos) -> bool {
		return pos.x >= Lx - 1.0 && std::abs(pos.y - Ly / 2.0) < 3.0 && std::abs(pos.z - Lz / 2.0) < 3.0;
	};

	Solver solver(mesh);
	solver.meshInitializer = std::make_unique<GeneralInitializer>(initializer);
	solver.sourceTerm = std::make_unique<NoSource>();

	solver.topBC = std::make_unique<OutletBC>();
	solver.bottomBC = std::make_unique<OutletBC>();
	solver.westBC = std::make_unique<VelocityInletPhiSourceBC>(velWest, sourceConditionWest);
	solver.eastBC = std::make_unique<VelocityInletPhiSourceBC>(velEast, sourceConditionEast);
	solver.northBC = std::make_unique<OutletBC>();
	solver.southBC = std::make_unique<OutletBC>();
	
	solver.build();

	double outputInterval = 0.1;
	double nextOutputTime = 0.0;

	size_t fileCount = 0;
	size_t iterCount = 0;

	while (!mesh.checkNans()) {
		if (solver.time >= nextOutputTime) {
			auto fileName = std::format("./benchmarks/colliding_jets/outputs/colliding_jets_{:03}.vtk", fileCount++);
			saveToVtk(mesh, fileName);
			nextOutputTime += outputInterval;
		}

		double dt = solver.updateStep();
		double totalPhi = mesh.totalPhi();
		std::cout << std::format("Iter: {}    Time: {:.4f}    dt: {:8.4e}   Total Phi: {:.4f}\n", iterCount++, solver.time, dt, totalPhi);
	}

	return 0;
}