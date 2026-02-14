#pragma once

#include "cell.hpp"
#include "config.hpp"
#include "face.hpp"
#include "helpers.hpp"
#include "vector.hpp"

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
	vertices.emplace_back(2, 2, 0); // 2
	vertices.emplace_back(0, 2, 0); // 3
	vertices.emplace_back(0, 0, 2); // 4
	vertices.emplace_back(2, 0, 2); // 5
	vertices.emplace_back(2, 2, 2); // 6
	vertices.emplace_back(0, 2, 2); // 7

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
	assertEquals(1.0, cell.center.y);
	assertEquals(1.0, cell.center.z);
	assertEquals(8.0, cell.volume);
	assertEquals(0.125, cell.volumeInv);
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

void testCellTerrainBC() {
	Cell inner;
	inner.U.rho = 1.0;
	inner.U.ru = 10.0;
	inner.U.rv = -5.0;
	inner.U.rw = 0.0;

	Vector wallNormal(0, 1, 0);

	Cell ghost;
	ghost.setSlipWallBC(inner, wallNormal);

	assertEquals(10.0, ghost.U.ru, EPSILON, "Tangential velocity preserved");
	assertEquals(5.0, ghost.U.rv, EPSILON, "Normal velocity reflected");
	assertEquals(0.0, ghost.U.rw, EPSILON);
	assertEquals(inner.U.rho, ghost.U.rho);
}

void testCellInletBC() {
	Conserved expectedU = Conserved::AdiabaticEq(1.0);

	Cell ghost;
	ghost.center = Vector(0.0, 0.0, 1.0);
	Vector velocityIn(100.0, 0.0, 50.0);

	ghost.setInletBC(velocityIn);

	double expectedRho = expectedU.rho;
	assertEquals(expectedRho * 100.0, ghost.U.ru);
	assertEquals(0.0, ghost.U.rv);
	assertEquals(expectedRho * 50.0, ghost.U.rw);

	double kinE = 0.5 * expectedRho * (100 * 100 + 50 * 50);
	assert(ghost.U.E > kinE);
}

void testCellOutletBC() {
	Cell inner;
	inner.center = Vector(0.0, 0.0, 1.0);
	inner.U.rho = 1.2;
	inner.U.ru = 100.0 * 1.2;
	inner.U.rv = -5.0;
	inner.U.rw = 10.0;
	inner.U.E = 250000.0;

	Cell ghost;
	ghost.setOutletBC(inner);

	// assertEquals(inner.U.rho, ghost.U.rho, EPSILON, "Outlet Density mismatch");
	// assertEquals(inner.U.ru, ghost.U.ru, EPSILON, "Outlet Momentum X mismatch");
	// assertEquals(inner.U.rv, ghost.U.rv, EPSILON, "Outlet Momentum Y mismatch");
	// assertEquals(inner.U.rw, ghost.U.rw, EPSILON, "Outlet Momentum Z mismatch");
}

void testCellSkyBC() {
	double z = 10000.0;
	Conserved expectedU = Conserved::AdiabaticEq(z);

	Cell ghost;
	ghost.center = Vector(500.0, 500.0, z);

	ghost.setSkyBC();

	assertEquals(expectedU.rho, ghost.U.rho, EPSILON, "Sky Density incorrect for altitude");
	assertEquals(expectedU.E, ghost.U.E, EPSILON, "Sky Energy incorrect for altitude");
	assertEquals(0.0, ghost.U.ru, EPSILON, "Sky Momentum X should be 0");
	assertEquals(0.0, ghost.U.rv, EPSILON, "Sky Momentum Y should be 0");
	assertEquals(0.0, ghost.U.rw, EPSILON, "Sky Momentum Z should be 0");
}