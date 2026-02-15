#pragma once

#include "face.hpp"
#include "helpers.hpp"
#include "vector.hpp"

#include <cassert>

#include <cassert>
#include <iostream>

void testTriangleFace() {
	Vector v0(0, 0, 0);
	Vector v1(1, 0, 0);
	Vector v2(0, 1, 0);

	Face face(v0, v1, v2);

	assertEquals(0.5, face.area);
	assertEquals(0.0, face.normal.x);
	assertEquals(0.0, face.normal.y);
	assertEquals(1.0, face.normal.z);
	assertEquals(1.0 / 3.0, face.center.x);
	assertEquals(1.0 / 3.0, face.center.y);
	assertEquals(0.0, face.center.z);
	assert(face.vertexIdx.size() == 3);
}

void testQuadFace() {
	Vector v0(0, 0, 1);
	Vector v1(2, 0, 1);
	Vector v2(2, 2, 1);
	Vector v3(0, 2, 1);

	Face face(v0, v1, v2, v3);

	assertEquals(4.0, face.area);
	assertEquals(1.0 / 4.0, face.areaInv);
	assertEquals(0.0, face.normal.x);
	assertEquals(0.0, face.normal.y);
	assertEquals(1.0, face.normal.z);
	assertEquals(1.0, face.center.x);
	assertEquals(1.0, face.center.y);
	assertEquals(1.0, face.center.z);
}

void testFaceEqualityAndHash() {
	Vector v0(0, 0, 0, 0);
	Vector v1(1, 0, 0, 1);
	Vector v2(1, 1, 0, 2);
	Vector v3(0, 1, 0, 3);

	Face f1(v0, v1, v2, v3);
	Face f2(v1, v2, v3, v0);
	Face f3(v0, v1, v2);

	assert(f1 == f2);
	assert(!(f1 == f3));

	std::hash<Face> hasher;
	assert(hasher(f1) == hasher(f2));
}

void testFaceSetters() {
	Vector v0(0, 0, 0);
	Vector v1(1, 0, 0);
	Vector v2(1, 1, 0);
	Face face(v0, v1, v2);

	face.setId(42);
	assert(face.id == 42);

	face.setCellL(100);
	face.setCellR(200);
	assert(face.cellL == 100);
	assert(face.cellR == 200);
}

void testFaceDegeneracy() {
	Vector v0(0, 0, 0);
	Vector v1(0, 0, 0);
	Vector v2(0, 0, 0);
	Face face(v0, v1, v2);

	assertEquals(0.0, face.area);
	assertEquals(0.0, face.areaInv);
}

void testFaceNormals() {
	Vector v0(0, 0, 0);
	Vector v1(2, 0, 0);
	Vector v2(2, 2, 0);
	Vector v3(0, 2, 0);
	Vector v4(0, 0, 2);
	Vector v5(2, 0, 2);
	Vector v6(2, 2, 2);
	Vector v7(0, 2, 2);

	Face faceX({v0, v3, v7, v4});
	assertEquals(faceX.normal.x, 1.0);
	assertEquals(faceX.normal.y, 0.0);
	assertEquals(faceX.normal.z, 0.0);

	Face faceY({v0, v4, v5, v1});
	assertEquals(faceY.normal.x, 0.0);
	assertEquals(faceY.normal.y, 1.0);
	assertEquals(faceY.normal.z, 0.0);

	Face faceZ({v0, v1, v2, v3});
	assertEquals(faceZ.normal.x, 0.0);
	assertEquals(faceZ.normal.y, 0.0);
	assertEquals(faceZ.normal.z, 1.0);
}