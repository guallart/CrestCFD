#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	// Terrain terrain = Terrain::LoadFromXYZ("./data/elevation.xyz");
	// Terrain terrain = Terrain::LoadFromXYZ("./data/elevation_cropped.xyz");
	// // terrain.exportToCSV("./outputs/terrain_output.csv");
	// auto [minZ, maxZ] = terrain.getElevationRange();
	// double heightAmp = maxZ - minZ;
	// double maxHeight = maxZ + heightAmp * 0.5;
	// double minHeight = minZ - heightAmp * 0.1;

	size_t Nx = 30;
	size_t Ny = 30;
	size_t Nz = 30;

	double Lx = 30.0;
	double Ly = 30.0;

	double minHeight = 0.0;
	double maxHeight = 30.0;

	std::vector<double> heights = linspace(minHeight, maxHeight, Nz + 1);
	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);
	Solver solver(mesh);
	solver.setInletBC = [](const Vector &pos, Conserved &U) {
		U.setToAdiabaticEq(pos.z);
		U.setVelocity(10.0, 0.0, 0.0);
	};
	solver.init();

	size_t count = 0;
	while (!mesh.checkNans()) {
		double dt = solver.updateStep();

		double maxVcells = 0.0;
		double maxVghost = 0.0;
		for (const Cell &g : mesh.getGhostCells()) {
			maxVghost = std::max(maxVghost, g.getVelocityMag());
		}
		for (const Cell &c : mesh.getCells()) {
			maxVcells = std::max(maxVcells, c.getVelocityMag());
		}

		std::cout << std::format("{}  Time: {:8.4f} dt: {:8.4e}  maxU: {:8.4e} maxU ghost: {:8.4e}\n", count++,
								 solver.time, dt, maxVcells, maxVghost);

		auto fileName = std::format("./outputs/mesh_output_{:03}.vtk", count++);
		saveToVtk(mesh, fileName);
	}

	return 0;
}