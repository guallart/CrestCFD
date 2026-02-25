#include "config.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "riemann_solver.hpp"
#include "boundary_condition.hpp"
#include "source_term.hpp"
#include "solver.hpp"
#include "vtk.hpp"

#include <cassert>
#include <format>

int main() {
	size_t Nx = 100;
	size_t Ny = 1;
	size_t Nz = 100;

	double Lx = 1.0;
	double Ly = 0.05;
	double Lz = 1.0;

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Nz, Lx, Ly, Lz);

	auto initFn = [Lx, Lz](const Vector &pos) -> Conserved {
		double u, rho;
		if (std::abs(pos.z - Lz / 2.0) < 0.25 * Lz) {
			u = 0.5;
			rho = 2.0;
		} else {
			u = -0.5;
			rho = 1.0;
		}

		double amplitude = 0.01;
		double mode = 1.0;
		double w = amplitude * std::sin(2.0 * PI * mode * pos.x / Lx);

		double pressure = 2.5;

		double kineticEnergy = 0.5 * rho * (u * u + w * w);
		double E = pressure / (GAMMA - 1.0) + kineticEnergy;

		return Conserved(rho, rho * u, 0.0, rho * w, E, 0.0);
	};

	initializeMesh(initFn, mesh);

	std::unordered_map<FaceType, AnyBC> bcMap;
	bcMap[FaceType::Top] = PeriodicBC(mesh, Vector(0.0, 0.0, -Lz));
	bcMap[FaceType::Bottom] = PeriodicBC(mesh, Vector(0.0, 0.0, Lz));
	bcMap[FaceType::West] = PeriodicBC(mesh, Vector(-Lx, 0.0, 0.0));
	bcMap[FaceType::East] = PeriodicBC(mesh, Vector(Lx, 0.0, 0.0));
	bcMap[FaceType::North] = PeriodicBC(mesh, Vector(0.0, -Ly, 0.0));
	bcMap[FaceType::South] = PeriodicBC(mesh, Vector(0.0, Ly, 0.0));
	std::vector<BoundaryPatch> boundaryPatches = getBoundaryPatches(bcMap, mesh);

	HLLCSolver riemannSolver;
	NoSource sourceTerm;

	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	double outputInterval = 0.05;
	double nextOutputTime = 0.0;

	size_t fileCount = 0;
	size_t iterCount = 0;

	while (!mesh.checkNans()) {
		bool fileSaved = false;
		if (solver.time >= nextOutputTime) {
			auto fileName = std::format("./benchmarks/kelvin_helmholtz/outputs/kelvin_helmholtz_{:03}.vtk", fileCount++);
			saveToVtk(mesh, fileName);
			nextOutputTime += outputInterval;
			fileSaved = true;
		}

		double dt = solver.updateStep();
		std::cout << std::format("Iter: {}    Time: {:.4f}    dt: {:8.4e}    {}\n", iterCount++, solver.time, dt, fileSaved ? "Output saved" : "");
	}

	return 0;
}