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
	Terrain terrain = Terrain::LoadFromAsc("./data/anayet_lowlowres.asc");
	double zMin = terrain.zMin;

	Mesh mesh = MeshBuilder::TerrainMesh(terrain,
										 2.0 * (terrain.zMax - terrain.zMin), // domain height
										 terrain.dx * 0.5,					  // first layer ~25m
										 1.15,								  // gentle growth
										 terrain.zMax - terrain.zMin		  // cap = terrain relief ~1054m
	);

	auto velocityFn = [zMin](const Vector &position) -> Vector {
		constexpr double alpha = 0.3;
		constexpr double zref = 100.0;
		constexpr double uref = 10.0;
		double z_agl = position.z - zMin;
		double u = uref * std::pow(std::max(z_agl, 1.0) / zref, alpha);
		return Vector(u, 0.0, 0.0);
	};

	auto meshInitFn = [velocityFn](const Vector &pos) { return adiabaticEqWithVelocityInit(pos, velocityFn(pos)); };
	initializeMesh(meshInitFn, mesh);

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
	config.endTime = 5.0;
	config.outputInterval = 0.0001;
	config.consoleOutputInterval = 200;
	config.outputDirectory = "./runs/atmospheric_flow/";
	config.outputPrefix = "atmospheric_flow";
	config.logFilename = "atmospheric_flow_magnitudes.csv";
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	solver.run(config);

	return 0;
}