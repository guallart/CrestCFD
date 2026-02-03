#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "vtk.hpp"

int main() {
	// Terrain terrain = Terrain::LoadFromXYZ("./data/elevation.xyz");
	Terrain terrain = Terrain::LoadFromXYZ("./data/elevation_cropped.xyz");
	// terrain.exportToCSV("./test/terrain_output.csv");
	auto [minZ, maxZ] = terrain.getElevationRange();
	double heightAmp = maxZ - minZ;
	double maxHeight = maxZ + heightAmp * 0.5;
	double minHeight = minZ - heightAmp * 0.1;
	size_t Nz = 20;

	std::vector<double> heights = linspace(minHeight, maxHeight, Nz + 1);
	Mesh mesh = Mesh::TerrainMesh(terrain, heights);
	// mesh.initAtmosphericEquilibrium();

	// saveToVtk(mesh, "./outputs/mesh_output.vtk");

	return 0;
}