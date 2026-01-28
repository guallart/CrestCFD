#include "mesh.hpp"
#include "vtk.hpp"


int main() {
	Mesh mesh = Mesh::RegularMesh();
	std::cout << "\n\nFinished" << std::endl;
	saveToVtk(mesh, "./outputs/mesh_output.vtk");
	return 0;
}