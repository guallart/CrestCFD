#pragma once

#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/config.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"
#include "crest_cfd/mesh/mesh_builder.hpp"
#include "crest_cfd/core/vector.hpp"
#include "helpers.hpp"

#include <cassert>
#include <cmath>
#include <vector>

/*
		 z
		 |
		 |
		 4             7
		 +-------------+
		/|            /|
	   / |           / |
	 5/  |         6/  |
	 +-------------+   |
	 |   |         |   |
	 |   +---------|---+ ---- y
	 |  /0         |  /3
	 | /           | /
	 |/            |/
	 +-------------+
	/1             2
   /
  /
 x

0: (i  , j  , k  ) — Bottom-Left-Front
1: (i+1, j  , k  ) — Bottom-Right-Front
2: (i+1, j+1, k  ) — Bottom-Right-Back
3: (i  , j+1, k  ) — Bottom-Left-Back
4: (i  , j  , k+1) — Top-Left-Front
5: (i+1, j  , k+1) — Top-Right-Front
6: (i+1, j+1, k+1) — Top-Right-Back
7: (i  , j+1, k+1) — Top-Left-Back
*/

void testCellProperties() {
	std::vector<Vector> vertices;
	vertices.emplace_back(0, 0, 0); // 0
	vertices.emplace_back(2, 0, 0); // 1
	vertices.emplace_back(2, 5, 0); // 2
	vertices.emplace_back(0, 5, 0); // 3
	vertices.emplace_back(0, 0, 3); // 4
	vertices.emplace_back(2, 0, 3); // 5
	vertices.emplace_back(2, 5, 3); // 6
	vertices.emplace_back(0, 5, 3); // 7

	const Vector &v0 = vertices[0];
	const Vector &v1 = vertices[1];
	const Vector &v2 = vertices[2];
	const Vector &v3 = vertices[3];
	const Vector &v4 = vertices[4];
	const Vector &v5 = vertices[5];
	const Vector &v6 = vertices[6];
	const Vector &v7 = vertices[7];

	std::vector<Face> faces;
	faces.emplace_back(v0, v3, v7, v4);
	faces.emplace_back(v1, v2, v6, v5);
	faces.emplace_back(v1, v0, v4, v5);
	faces.emplace_back(v2, v3, v7, v6);
	faces.emplace_back(v0, v1, v2, v3);
	faces.emplace_back(v4, v5, v6, v7);

	faces[0].cellL = 1;
	faces[0].cellR = 0;

	faces[1].cellL = 0;
	faces[1].cellR = 1;

	faces[2].cellL = 1;
	faces[2].cellR = 0;

	faces[3].cellL = 0;
	faces[3].cellR = 1;

	faces[4].cellL = 1;
	faces[4].cellR = 0;

	faces[5].cellL = 0;
	faces[5].cellR = 1;

	Cell cell;
	cell.id = 0;
	cell.verticesIdx = {0, 1, 2, 3, 4, 5, 6, 7};
	cell.facesIdx = {0, 1, 2, 3, 4, 5};
	cell.build(vertices, faces);

	assertEquals(1.0, cell.center.x);
	assertEquals(2.5, cell.center.y);
	assertEquals(3.0 / 2.0, cell.center.z);
	assertEquals(30.0, cell.volume);
	assertEquals(1.0 / 30.0, cell.volumeInv);
}

void testCellGhostGeneration() {
	Cell inner;
	inner.id = 1;
	inner.center = Vector(0.5, 0.5, 0.5);
	inner.volume = 1.0;
	inner.U.rho = 10.0;

	Vector v0(1, 0, 0), v1(1, 1, 0), v2(1, 1, 1), v3(1, 0, 1);
	Face boundaryFace(v0, v1, v2, v3);
	boundaryFace.id = 10;
	boundaryFace.center = Vector(1.0, 0.5, 0.5);
	boundaryFace.cellL = inner.id;
	boundaryFace.cellR = Vector::ID_NONE;

	size_t ghostId = 99;
	Cell ghost = Cell::Ghost(ghostId, inner, boundaryFace);

	assert(ghost.id == ghostId);
	assert(ghost.type == CellType::Ghost);
	assert(ghost.innerCellIdx == inner.id);

	assertEquals(1.5, ghost.center.x);
	assertEquals(0.5, ghost.center.y);
	assertEquals(0.5, ghost.center.z);
	assertEquals(inner.volume, ghost.volume);

	assert(boundaryFace.cellR == ghostId);
	assert(ghost.facesIdx.size() == 1);
	assert(ghost.facesIdx[0] == boundaryFace.id);
}

void testCellVolumeComputation() {
	size_t Nx = 1, Ny = 1;
	double Lx = 1.0, Ly = 1.0;
	std::vector<double> heights = {1.0, 0.0};

	Mesh mesh = MeshBuilder::RegularMesh(Nx, Ny, Lx, Ly, heights);

	if (mesh.cellCount != 1) {
		throw std::runtime_error("Expected exactly one interior cell for 1x1x1 mesh");
	}

	const Cell &c = mesh.getCells()[0];
	assertEquals(1.0, c.volume, EPSILON, "Single cell volume should be 1.0");
}