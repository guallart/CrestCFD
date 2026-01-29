#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
// #include "vtk.hpp"

int main() {
	Terrain terrain = Terrain::FlatTerrain(0, Lx, 0, Ly, Nx, Ny);
	auto [minZ, maxZ] = terrain.getElevationRange();
	double heightAmp = maxZ - minZ;
    double maxHeight = maxZ + heightAmp * 0.5;
    double minHeight = minZ - heightAmp * 0.1;

	std::vector<double> heights =
		linspace(minHeight, maxHeight + 1000, Nz + 1);
	Mesh mesh = Mesh::FlatTerrainMesh(terrain, heights);
	// mesh.initAtmosphericEquilibrium();
	// saveToVtk(mesh, "./outputs/mesh_output.vtk");
	return 0;
}