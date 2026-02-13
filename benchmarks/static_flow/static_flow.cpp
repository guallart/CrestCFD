#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "profiles.hpp"
#include "solver.hpp"
#include "vtk.hpp"

int main() {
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
	solver.setInletBC = staticInlet;
    solver.init();

	size_t count = 0;
	while (!mesh.checkNans()) {
		double dt = solver.updateStep();
		std::cout << std::format("{:>4}   t={:.5f}   dt={:.3e}\n", count, solver.time, dt);
		auto fileName = std::format("./benchmarks/static_flow/outputs/mesh_output_{:03}.vtk", count++);
		saveToVtk(mesh, fileName);
	}

	return 0;
}