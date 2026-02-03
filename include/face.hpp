#pragma once

#include "vector.hpp"
#include <algorithm>
#include <functional>
#include <vector>

enum class FaceType { Interior, Terrain, Inlet, Sky };

class Face {
  private:
	Face() {}

  public:
	mutable size_t id;
	Vector normal;
	Vector center;
	std::vector<size_t> vertexIdx;
	double area;
	double areaInv;
	FaceType type = FaceType::Interior;
	int cellL;
	int cellR;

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

	Face(const Vector &v0, const Vector &v1, const Vector &v2, const Vector &v3) {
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

	void setId(size_t newId) const {
		id = newId;
	}

	bool operator==(const Face &other) const {
		if (vertexIdx.size() != other.vertexIdx.size())
			return false;

		std::vector<size_t> thisSorted = vertexIdx;
		std::vector<size_t> otherSorted = other.vertexIdx;

		std::sort(thisSorted.begin(), thisSorted.end());
		std::sort(otherSorted.begin(), otherSorted.end());

		return thisSorted == otherSorted;
	}
};

namespace std {
template <> struct hash<Face> {
	size_t operator()(const Face &f) const {
		std::vector<size_t> sortedIdx = f.vertexIdx;
		std::sort(sortedIdx.begin(), sortedIdx.end());

		size_t seed = 0;
		for (size_t id : sortedIdx) {
			seed ^= std::hash<size_t>{}(id) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
		}
		return seed;
	}
};
} // namespace std