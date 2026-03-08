#include "crest_cfd/config.hpp"
#include "crest_cfd/core/math.hpp"
#include "crest_cfd/io/io.hpp"
#include "crest_cfd/mesh/mesh.hpp"
#include "crest_cfd/mesh/mesh_builder.hpp"
#include "crest_cfd/mesh/mesh_initializer.hpp"
#include "crest_cfd/physics/boundary_condition.hpp"
#include "crest_cfd/physics/riemann_solver.hpp"
#include "crest_cfd/physics/source_term.hpp"
#include "crest_cfd/simulation_config.hpp"
#include "crest_cfd/solver.hpp"

#include <format>

int main() {
	Terrain terrain = Terrain::LoadFromAsc("./data/elevation_cropped.asc");

	double Lz = terrain.zMax - terrain.zMin;
	size_t Nz = 50;
	double amplitude = 10.0 * Lz;
	double zMin = terrain.zMin - 10.0;
	double zMax = zMin + amplitude;
	double minSpacing = 10.0;
	auto heights = quadspace(zMin, zMax, Nz, minSpacing);

	Mesh mesh = MeshBuilder::TerrainMesh(terrain, heights);

	Vector velocity(10.0, 0.0, 0.0);
	auto meshInitFn = [velocity](const Vector &pos) {
		return adiabaticEqWithVelocityInit(pos, velocity);
	};
	initializeMesh(meshInitFn, mesh);

	auto velocityFn = [zMax](const Vector &position) -> Vector {
		constexpr double alpha = 0.3;
		constexpr double zref = 100.0;
		constexpr double uref = 10.0;

		double z = position.z;
		double u = uref * std::pow(z / (zref + zMax), alpha);

		return Vector(u, 0.0, 0.0);
	};

	std::unordered_map<FaceType, AnyBC> bcMap;
	bcMap[FaceType::Top] = SlipWallBC();
	bcMap[FaceType::Bottom] = NoSlipWallBC();
	bcMap[FaceType::West] = VelocityInletBC(velocityFn);
	bcMap[FaceType::East] = OutletBC();
	bcMap[FaceType::North] = OutletBC();
	bcMap[FaceType::South] = OutletBC();
	std::vector<BoundaryPatch> boundaryPatches = getBoundaryPatches(bcMap, mesh);

	HLLCSolver riemannSolver;
	GravitySource sourceTerm;
	Solver solver(mesh, sourceTerm, riemannSolver, boundaryPatches);

	SimulationConfig config;
	config.endTime = 15.0;
	config.outputInterval = 0.02;
	config.outputDirectory = "./runs/atmospheric_flow/";
	config.outputPrefix = "atmospheric_flow";
	config.logFilename = "atmospheric_flow_magnitudes.csv";
	config.consoleOutputInterval = 200;
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);

	return 0;
}