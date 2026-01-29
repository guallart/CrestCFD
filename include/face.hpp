#pragma once

#include "vector.hpp"
#include <vector>

enum class FaceType { Interior, Terrain, Inlet, Sky };

class Face {
  private:
	Face() {}

  public:
	size_t id;
	Vector normal;
	Vector center;
	std::vector<size_t> vertexIdx;
	double area;
	double areaInv;
	FaceType type = FaceType::Interior;
	size_t cellL;
	size_t cellR;

	Face(const Vector &v0, const Vector &v1, const Vector &v2) {
		Vector u = v1 - v0;
		Vector v = v2 - v0;

		center = (v0 + v1 + v2) / 3.0;
		vertexIdx = {v0.id, v1.id, v2.id};
		normal = u.cross(v);
		area = 0.5 * normal.norm();
		areaInv = 1.0 / area;
		normal.normalize();
	}

	Face(const Vector &v0, const Vector &v1, const Vector &v2,
		 const Vector &v3) {

		Vector u = v1 - v0;
		Vector v = v2 - v0;
		Vector w = v3 - v0;
		Vector normal1 = u.cross(v);
		Vector normal2 = u.cross(w);

		area = 0.5 * (normal1.norm() + normal2.norm());
		areaInv = 1.0 / area;
		center = (v0 + v1 + v2 + v3) * 0.25;
		vertexIdx = {v0.id, v1.id, v2.id, v3.id};
		normal = normal1;
		normal.normalize();
	}
};