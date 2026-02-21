#pragma once

#include "vector.hpp"

#include <algorithm>
#include <format>
#include <functional>
#include <vector>

enum class FaceType { Interior, Bottom, Top, West, East, North, South };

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
	mutable size_t cellL;
	mutable size_t cellR;
	Conserved UL;
	Conserved UR;
	Conserved flux;

	Face(const Vector &v0, const Vector &v1, const Vector &v2) : cellL(0), cellR(0) {
		Vector u = v1 - v0;
		Vector v = v2 - v0;

		center = (v0 + v1 + v2) / 3.0;
		vertexIdx = {v0.id, v1.id, v2.id};
		normal = u.cross(v);
		area = 0.5 * normal.norm();
		areaInv = (area > EPSILON) ? 1.0 / area : 0.0;
		normal.normalize();

		cellL = Vector::ID_NONE;
		cellR = Vector::ID_NONE;
	}

	Face(const Vector &v0, const Vector &v1, const Vector &v2, const Vector &v3) : cellL(-1), cellR(-1) {
		Vector diag1 = v2 - v0;
		Vector diag2 = v3 - v1;
		Vector crossProd = diag1.cross(diag2);

		area = 0.5 * crossProd.norm();
		areaInv = 1.0 / area;
		normal = crossProd;
		normal.normalize();
		center = (v0 + v1 + v2 + v3) * 0.25;
		vertexIdx = {v0.id, v1.id, v2.id, v3.id};

		cellL = Vector::ID_NONE;
		cellR = Vector::ID_NONE;
	}

	void setId(size_t newId) const {
		id = newId;
	}

	void setCellL(int cellId) {
		cellL = cellId;
	}

	void setCellR(int cellId) {
		cellR = cellId;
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