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

        double maxVcells = 0.0;
        double maxVghost = 0.0;
        for (const Cell &g : mesh.getGhostCells()) {
            maxVghost = std::max(maxVghost, g.getVelocityMag());
        }
        for (const Cell &c : mesh.getCells()) {
            maxVcells = std::max(maxVcells, c.getVelocityMag());
        }

		std::cout << std::format("{:>4}   t={:.5f}   dt={:.3e}   maxU={:.5f}   maxUg={:.5f}\n", count, solver.time, dt, maxVcells, maxVghost);
		auto fileName = std::format("./benchmarks/static_flow/outputs/static_{:03}.vtk", count++);
		// saveToVtk(mesh, fileName);
	}

	return 0;
}