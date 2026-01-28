#include "mesh.hpp"
#include "vtk.hpp"

int main() {
	Mesh mesh = Mesh::RegularMesh();
	mesh.initAtmosphericEquilibrium();
	saveToVtk(mesh, "./outputs/mesh_output.vtk");
	return 0;
}