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
#include <map>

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
		constexpr double uref = 50.0;
		double z_agl = position.z - zMin;
		double u = uref * std::pow(std::max(z_agl, 1.0) / zref, alpha);
		return Vector(u, 0.0, 0.0);
	};

	auto meshInitFn = [velocityFn, zMin](const Vector &pos) {
		constexpr double z_decay = 10.0;													
		double z_agl = pos.z - zMin;

		double decay = 1.0 - std::exp(-z_agl / z_decay);
		Vector vel = velocityFn(pos) * decay;

		return adiabaticEqWithVelocityInit(pos, vel);
	};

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
	config.endTime = 50.0;
	config.outputInterval = 0.1;
	config.consoleOutputInterval = 200;
	config.outputDirectory = "./runs/atmospheric_flow/";
	config.outputPrefix = "atmospheric_flow";
	config.logFilename = "atmospheric_flow_magnitudes.csv";
	config.nanCheckInterval = 200;
	config.outputFormat = OutputFormat::VTU;

	{
		constexpr int W = 65;
		auto row = [&](const std::string &label, const auto &value) {
			std::cout << std::format("  {:<28}  {}\n", label + ":", value);
		};
		auto divider = [&](const std::string &title = "") {
			if (title.empty())
				std::cout << "  " << std::string(W, '-') << "\n";
			else {
				std::string padded = "-- " + title + " ";
				std::cout << "  " << padded << std::string(W - padded.size(), '-') << "\n";
			}
		};

		divider("Terrain");
		row("Grid", std::format("{}×{}  (dx={:.2f} m, dy={:.2f} m)", terrain.Nx, terrain.Ny, terrain.dx, terrain.dy));
		row("Extent X", std::format("{:.1f} – {:.1f} m  (Lx={:.1f} m)", terrain.xMin, terrain.xMin + terrain.Lx, terrain.Lx));
		row("Extent Y", std::format("{:.1f} – {:.1f} m  (Ly={:.1f} m)", terrain.yMin, terrain.yMin + terrain.Ly, terrain.Ly));
		row("Elevation",
			std::format("{:.1f} – {:.1f} m  (relief={:.1f} m)", terrain.zMin, terrain.zMax, terrain.zMax - terrain.zMin));
	}

	solver.run(config);

	return 0;
}