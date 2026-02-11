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

	std::vector<double> heights = quadspace(minHeight, maxHeight, Nz + 1);
	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);
	Solver solver(mesh);
	solver.init();

	for (Cell &c : mesh.getGhostCells()) {
		const Cell &inner = mesh.cells[c.innerCellIdx];
		double distance = std::abs(c.center.z - inner.center.z);
		std::cout << std::format("Ghost Cell ID: {}, Distance to inner cell: {:.4f}\n", c.id, distance);
	}

	// hay algun problema con las ghost cells, algunas tienen el mismo centro que
	// la inner cell, y peta en la segunda iteracion (hay nans)

	// while (!mesh.checkNans()) {
	// 	std::cout << std::format("Time: {:.4f} s\n", solver.time);
	// 	double dt = solver.updatePhysics();
	// 	solver.time += dt;
	// }

	// saveToVtk(mesh, "./outputs/mesh_output.vtk");

	return 0;
}