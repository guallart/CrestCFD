#pragma once

#include "helpers.hpp"
#include "math.hpp"
#include "mesh.hpp"
#include "mesh_builder.hpp"
#include "vector.hpp"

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
			assert((face.cellL != Vector::ID_NONE && face.cellR != Vector::ID_NONE ) && "Face should reference two valid cells");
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
			assert((face.cellL == ghost.id || face.cellR == ghost.id) &&
				   "Face should reference the current ghost cell");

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

	assertEquals(expectedTotalVolume, calculatedVolume, EPSILON,
				 "Total volume of the mesh should match expected value");
}

void testMeshBoundaries() {
	size_t Nx = 5, Ny = 5;
	double Lx = 5.0, Ly = 5.0;
	std::vector<double> heights = {5.0, 0.0};

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);

	for (const Face &face : mesh.faces) {
		if (std::abs(face.center.z - 5.0) < EPSILON) {
			if (face.type != FaceType::Sky)
				throw std::runtime_error("Face at Z=Max should be Sky");
			if (face.cellL == mesh.cells[face.cellR].id)
				throw std::runtime_error("Boundary face must separate distinct cells");
		} else if (std::abs(face.center.z - 0.0) < EPSILON) {
			if (face.type != FaceType::Terrain)
				throw std::runtime_error("Face at Z=Min should be Terrain");
		}

		if (std::abs(face.center.x - 0.0) < EPSILON || std::abs(face.center.x - Lx) < EPSILON) {
			if (face.type != FaceType::Inlet)
				throw std::runtime_error("Face at X boundary should be Inlet");
		}
	}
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