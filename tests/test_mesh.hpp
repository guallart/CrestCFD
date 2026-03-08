#pragma once

#include "crest_cfd/core/math.hpp"
#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/mesh/mesh.hpp"
#include "crest_cfd/mesh/mesh_builder.hpp"
#include "helpers.hpp"

#include <cassert>

void assertCoplanar(const Vector &A, const Vector &B, const Vector &C, const Vector &D) {
	Vector AB = A - B;
	Vector AC = A - C;
	Vector AD = A - D;
	double volume = AB.cross(AC).dot(AD);
	assertEquals(0.0, volume, EPSILON, "Vectors are not coplanar");
}

void testMeshConnectivity() {
	size_t Nx = 5;
	size_t Ny = 5;
	size_t Nz = 5;

	double Lx = 5.0;
	double Ly = 5.0;

	double minHeight = 0.0;
	double maxHeight = 5.0;

	std::vector<double> heights = linspace(minHeight, maxHeight, Nz + 1);
	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);

	assert(mesh.cellCount == Nx * Ny * Nz && "Cell count should be Nx * Ny * Nz");

	size_t cellCount = mesh.cellCount;
	size_t totalCellCount = mesh.cells.size();
	size_t faceCount = mesh.faces.size();

	for (const Cell &cell : mesh.getCells()) {
		assert(cell.id < cellCount && "Cell ID should be less than cellCount");
		assert(cell.facesIdx.size() == 6 && "Each cell should have 6 faces in a regular mesh.");
		assertEquals(1.0, cell.volumeInv, EPSILON, "Each cell should have a volumeInv of 1.0 in a regular mesh");
		assertEquals(1.0, cell.volume, EPSILON, "Each cell should have a volume of 1.0 in a regular mesh");

		for (size_t fIdx : cell.facesIdx) {
			const Face &face = mesh.faces[fIdx];
			assert(fIdx < faceCount && "Face index should be valid");
			assert(face.cellL < totalCellCount && "Face cellL should be valid");
			assert(face.cellR < totalCellCount && "Face cellR should be valid");
			assert((face.cellL != Vector::ID_NONE && face.cellR != Vector::ID_NONE) && "Face should reference two valid cells");
			assert((face.cellL == cell.id || face.cellR == cell.id) && "Face should reference the current cell");

			double dist = (face.center - cell.center).norm();
			// assuming regular mesh with unit spacing
			assertEquals(0.5, dist, EPSILON, "The distance between face and cell center should be 0.5");
			assertEquals(1.0, face.area, EPSILON, "Each face should have an area of 1.0 in a regular mesh");
			assertEquals(1.0, face.areaInv, EPSILON, "Each face should have an inverse of the area of 1.0 in a regular mesh");
		}

		for (size_t vIdx : cell.verticesIdx) {
			const Vector &vertex = mesh.vertices[vIdx];
			double dist = (vertex - cell.center).norm();
			assertEquals(std::sqrt(3.0) / 2.0, dist, EPSILON, "The distance between vertex and cell center should be sqrt(3)/2");
		}
	}

	for (const Cell &ghost : mesh.getGhostCells()) {
		assert(ghost.id >= cellCount && ghost.id < totalCellCount &&
			   "Ghost cell ID should be greater than or equal to cellCount and less than totalCellCount");
		assert(ghost.facesIdx.size() == 1 && "Each ghost cell should have exactly 1 face");
		assertEquals(1.0, ghost.volume, EPSILON, "Each ghost cell should have a volume of 1.0 in a regular mesh");
		assertEquals(1.0, ghost.volumeInv, EPSILON, "Each ghost cell should have a volumeInv of 1.0 in a regular mesh");

		for (size_t fIdx : ghost.facesIdx) {
			assert(fIdx < faceCount && "Face index should be valid");

			const Face &face = mesh.faces[fIdx];
			assert(face.cellL < totalCellCount && "Face cellL should be valid");
			assert(face.cellR < totalCellCount && "Face cellR should be valid");
			assert((face.cellL == ghost.id || face.cellR == ghost.id) && "Face should reference the current ghost cell");

			double dist = (face.center - ghost.center).norm();
			// assuming regular mesh with unit spacing
			assertEquals(0.5, dist, EPSILON, "The distance between face and ghost cell center should be 0.5");
		}
	}

	for (const Face &face : mesh.faces) {
		const Cell &cellL = mesh.cells[face.cellL];
		const Cell &cellR = mesh.cells[face.cellR];
		double dist = (cellR.center - cellL.center).norm();

		assert(face.normal.x >= -EPSILON);
		assert(face.normal.y >= -EPSILON);
		assert(face.normal.z >= -EPSILON);

		const Vector &v0 = mesh.vertices[face.vertexIdx[0]];
		const Vector &v1 = mesh.vertices[face.vertexIdx[1]];
		const Vector &v2 = mesh.vertices[face.vertexIdx[2]];
		const Vector &v3 = mesh.vertices[face.vertexIdx[3]];
		assertCoplanar(v0, v1, v2, v3);

		// assuming regular mesh with unit spacing
		assertEquals(1.0, dist, EPSILON, "The distance between adjacent cell centers should be 1.0");
	}
}

void testMeshVolume() {
	size_t Nx = 10, Ny = 10;
	double Lx = 10.0, Ly = 10.0;
	std::vector<double> heights = {10.0, 5.0, 0.0};

	double expectedTotalVolume = Lx * Ly * (heights.front() - heights.back());

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);

	double calculatedVolume = 0.0;
	for (const Cell &cell : mesh.getCells()) {
		calculatedVolume += cell.volume;
	}

	assertEquals(expectedTotalVolume, calculatedVolume, EPSILON, "Total volume of the mesh should match expected value");
}

void testMeshIrregularLayers() {
	size_t Nx = 1, Ny = 1;
	double Lx = 1.0, Ly = 1.0;
	std::vector<double> heights = {10.0, 9.0, 0.0};

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);

	if (mesh.getCells().size() != 2)
		throw std::runtime_error("Expected 2 interior cells");

	bool foundThin = false;
	bool foundThick = false;

	for (const auto &c : mesh.getCells()) {
		if (std::abs(c.volume - 1.0) < EPSILON)
			foundThin = true;
		if (std::abs(c.volume - 9.0) < EPSILON)
			foundThick = true;
	}

	if (!foundThin || !foundThick) {
		throw std::runtime_error("Mesh did not respect variable layer heights. Expected volumes 1.0 and 9.0.");
	}
}

void testTerrainMeshConnectivity() {
	Terrain terrain = Terrain::LoadFromAsc("./data/elevation_cropped.asc");

	double Lz = terrain.zMax - terrain.zMin;
	size_t Nz = 50;
	double amplitude = 10.0 * Lz;
	double zMin = terrain.zMin - 10.0;
	double zMax = zMin + amplitude;
	double minSpacing = 10.0;
	auto heights = quadspace(zMin, zMax, Nz, minSpacing);

	Mesh mesh = MeshBuilder::TerrainMesh(terrain, heights);

	for (const Cell &cell : mesh.getCells()) {
		assert(cell.id < mesh.cellCount && "Cell ID should be less than cellCount");

		assert((cell.facesIdx.size() == 6 || cell.facesIdx.size() == 7) &&
			   "Cells should have 6 (regular) or 7 (bottom terrain) faces.");

		assert(cell.volume > 0.0 && "Cell volume must be strictly positive");

		double minZ_cell = std::numeric_limits<double>::max();
		for (size_t vIdx : cell.verticesIdx) {
			minZ_cell = std::min(minZ_cell, mesh.vertices[vIdx].z);
		}

		assert(minZ_cell >= 0.0 && "No vertex should be below absolute terrain minimum");
	}

	for (const Face &face : mesh.faces) {
		assert(face.cellL < mesh.cells.size() && "Face cellL out of bounds");
		assert(face.cellR < mesh.cells.size() && "Face cellR out of bounds");
		assert(face.cellL != face.cellR && "Face should separate two distinct cells");
		assert(face.area > 0.0 && "Face area must be positive");
	}
}

void testTerrainMeshCulling() {
	Terrain terrain;
	terrain.Nx = 2; // Solo 1 celda en XY (2x2 vértices)
	terrain.Ny = 2;
	terrain.dx = 1.0;
	terrain.dy = 1.0;
	terrain.xMin = 0.0;
	terrain.yMin = 0.0;

	// Elevación constante: 6.0
	terrain.z = {6.0, 6.0, 6.0, 6.0};

	// Niveles Z
	std::vector<double> heights = {0.0, 2.0, 4.0, 8.0, 10.0};

	// Como el terreno está en z=6.0, las capas 0-2 y 2-4 deberían omitirse.
	// Solo deberían generarse celdas entre el terreno (z=6) y la capa z=8, y entre z=8 y z=10.
	// Es decir, solo 2 celdas en total.

	Mesh mesh = MeshBuilder::TerrainMesh(terrain, heights);

	assert(mesh.cellCount == 2 && "Mesh should cull underground cells. Expected 2 cells above z=6.0");

	// Comprobar que los vértices inferiores de la celda más baja están en z=6.0
	bool foundTerrainBase = false;
	for (const Vector &v : mesh.vertices) {
		if (std::abs(v.z - 6.0) < EPSILON) {
			foundTerrainBase = true;
			break;
		}
	}
	assert(foundTerrainBase && "Mesh must contain vertices matching the terrain elevation");
}

void testTerrainMeshWatertight() {
	Terrain terrain;
	terrain.Nx = 3;
	terrain.Ny = 3;
	terrain.dx = 1.0;
	terrain.dy = 1.0;
	terrain.xMin = 0.0;
	terrain.yMin = 0.0;
	terrain.z = {0, 0, 0, 0, 1, 0, 0, 0, 0}; // Terreno con un pico central

	std::vector<double> heights = {0.0, 2.0, 4.0};
	Mesh mesh = MeshBuilder::TerrainMesh(terrain, heights);

	size_t boundaryFaces = 0;
	size_t interiorFaces = 0;

	for (const Face &face : mesh.faces) {
		bool isLeftGhost = face.cellL >= mesh.cellCount;
		bool isRightGhost = face.cellR >= mesh.cellCount;

		// Una cara no puede tener DOS celdas fantasma
		assert(!(isLeftGhost && isRightGhost) && "Face cannot connect two ghost cells");

		if (isLeftGhost || isRightGhost) {
			boundaryFaces++;
			assert(face.type != FaceType::Interior && "Ghost cell face cannot be marked as Interior");
		} else {
			interiorFaces++;
			assert(face.type == FaceType::Interior && "Face between two real cells must be Interior");
		}
	}

	// Comprobar que se crearon tantas celdas fantasma como caras de contorno
	size_t ghostCount = mesh.cells.size() - mesh.cellCount;
	assert(ghostCount == boundaryFaces && "Every boundary face must have exactly one ghost cell attached");
}

void testTerrainMeshTotalVolume() {
	Terrain terrain;
	terrain.Nx = 3;
	terrain.Ny = 3;
	terrain.dx = 1.0;
	terrain.dy = 1.0;
	terrain.xMin = 0.0;
	terrain.yMin = 0.0;

	double Lx = (terrain.Nx - 1) * terrain.dx; // 2.0
	double Ly = (terrain.Ny - 1) * terrain.dy; // 2.0

	// Terreno plano a elevación z = 1.0
	terrain.z = std::vector<double>(terrain.Nx * terrain.Ny, 1.0);

	std::vector<double> heights = {0.0, 5.0}; // El dominio llega hasta z=5.0

	Mesh mesh = MeshBuilder::TerrainMesh(terrain, heights);

	// El volumen esperado es el área XY multiplicada por (Top - Altura Terreno)
	// Area = 2.0 * 2.0 = 4.0
	// Altura efectiva = 5.0 - 1.0 = 4.0
	// Volumen total = 16.0
	double expectedVolume = Lx * Ly * (heights.back() - 1.0);

	double computedVolume = 0.0;
	for (const Cell &c : mesh.getCells()) {
		computedVolume += c.volume;
	}

	assertEquals(expectedVolume, computedVolume, 1e-4, "Total mesh volume should equal bounding box minus terrain volume");
}