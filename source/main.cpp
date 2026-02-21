#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	size_t Nx = 51;
	size_t Ny = 51;
	size_t Nz = 151;

	double Lx = 3.0;
	double Ly = 1.0;

	double minHeight = 1.0;
	double maxHeight = 2.0;

	std::vector<double> heights = linspace(minHeight, maxHeight, Nz + 1);
	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);

	Vector inletVelocity(10.0, 0.0, 0.0);

	Solver solver(mesh);
	solver.topBC = std::make_unique<SlipWallBC>();
	solver.bottomBC = std::make_unique<SlipWallBC>();
	solver.westBC = std::make_unique<VelocityInletPhiSourceBC>(inletVelocity);
	solver.eastBC = std::make_unique<OutletBC>();
	solver.northBC = std::make_unique<SlipWallBC>();
	solver.southBC = std::make_unique<SlipWallBC>();
	solver.init(inletVelocity);

	size_t count = 0;
	while (!mesh.checkNans()) {
		double dt = solver.updateStep();

		double maxVcells = 0.0;
		double maxVghost = 0.0;
		double maxPhi = 0.0;
		for (const Cell &g : mesh.getGhostCells()) {
			maxVghost = std::max(maxVghost, g.getVelocityMag());
			maxPhi = std::max(maxPhi, g.U.rphi);
		}
		for (const Cell &c : mesh.getCells()) {
			maxVcells = std::max(maxVcells, c.getVelocityMag());
		}

		std::cout << std::format("{}  Time: {:8.4f} dt: {:8.4e}  maxU: {:8.4e} maxU ghost: {:8.4e} maxPhi: {:8.4e}\n", count,
								 solver.time, dt, maxVcells, maxVghost, maxPhi);

		auto fileName = std::format("./outputs/mesh_output_{:03}.vtk", count++);
		saveToVtk(mesh, fileName);
	}

	return 0;
}