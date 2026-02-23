#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "solver.hpp"
#include "riemann_solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	size_t Nx = 70;
	size_t Ny = 1;
	size_t Nz = 70;

	double Lx = 100.0;
	double Ly = 10.0;
	double Lz = 100.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	Vector velInit(0.0, 0.0, 0.0);
	Vector velUpper(1.0, 0.0, 0.0);
	Vector velLower(-1.0, 0.0, 0.0);

	auto initFn = [Lx, Lz](const Vector &pos) -> Conserved {
		double z_c = Lz / 2.0;
		double u = std::tanh((pos.z - z_c) / 1.0);

		double amplitude = 0.5;
		double mode = 1.0;
		double w = amplitude * std::sin(2.0 * M_PI * mode * pos.x / Lx) * std::exp(-((pos.z - z_c) * (pos.z - z_c)) / 4.0);

		double rho = 1.0;
		double pressure = 100000.0;

		double kineticEnergy = 0.5 * rho * (u * u + w * w);
		double E = pressure / (GAMMA - 1.0) + kineticEnergy;

		return Conserved(rho, rho * u, 0.0, rho * w, E, 0.0);
	};

	auto velocityFn = [velUpper, velLower, Lz](const Vector &pos) -> Vector {
		if (pos.z < Lz / 2.0) {
			return velLower;
		} else {
			return velUpper;
		}
	};

	Solver solver(mesh);
	solver.meshInitializer = std::make_unique<GeneralInitializer>(initFn);
	solver.sourceTerm = std::make_unique<NoSource>();
	solver.riemannSolver = std::make_unique<HLLCSolver>();

	solver.topBC = std::make_unique<PeriodicBC>(mesh, Vector(0.0, -Lz, 0.0));
	solver.bottomBC = std::make_unique<PeriodicBC>(mesh, Vector(0.0, Ly, 0.0));
	solver.westBC = std::make_unique<VelocityInletBC>(velocityFn);
	solver.eastBC = std::make_unique<VelocityInletBC>(velocityFn);
	solver.northBC = std::make_unique<PeriodicBC>(mesh, Vector(0.0, 0.0, -Ly));
	solver.southBC = std::make_unique<PeriodicBC>(mesh, Vector(0.0, 0.0, Ly));

	solver.build();

	double outputInterval = 0.05;
	double nextOutputTime = 0.0;

	size_t fileCount = 0;
	size_t iterCount = 0;

	while (!mesh.checkNans()) {
		if (solver.time >= nextOutputTime) {
			auto fileName = std::format("./benchmarks/kelvin_helmholtz/outputs/kelvin_helmholtz_{:03}.vtk", fileCount++);
			saveToVtk(mesh, fileName);
			nextOutputTime += outputInterval;
		}

		double dt = solver.updateStep();
		std::cout << std::format("Iter: {}    Time: {:.4f}    dt: {:8.4e}\n", iterCount++, solver.time, dt);
	}

	return 0;
}