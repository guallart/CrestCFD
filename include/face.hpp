#pragma once

#include "vertex.hpp"
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

enum class FaceType { Interior, Wall, Inlet, Sky };

class Face {
  private:
	Face() {}

  public:
	mutable size_t id;
	Vertex normal;
	Vertex center;
	std::vector<size_t> vertexIdx;
	size_t cellL;
	size_t cellR;
	double area;
	double areaInv;
	FaceType type = FaceType::Interior;

	Face(const Vertex &v0, const Vertex &v1, const Vertex &v2) {
		vertexIdx = {v0.id, v1.id, v2.id};

		Vertex edge1 = v1 - v0;
		Vertex edge2 = v2 - v1;
		normal = edge1.cross(edge2);
		area = 0.5 * normal.norm();
		areaInv = 1.0 / area;
		normal.normalize();

		center = v0 + v1 + v2;
		center.div(3.0);
	}

	Face(const Vertex &v0, const Vertex &v1, const Vertex &v2,
		 const Vertex &v3) {
		vertexIdx = {v0.id, v1.id, v2.id, v3.id};

		Vertex n1 = (v1 - v0).cross(v2 - v0);
		Vertex n2 = (v2 - v0).cross(v3 - v0);
		area = 0.5 * (n1.norm() + n2.norm());
		areaInv = 1.0 / area;
		n1.normalize();
		normal = n1;

		center = v0 + v1 + v2 + v3;
		center.div(4.0);
	}

	void setId(size_t id) const {
		this->id = id;
	}

	// bool operator==(const Face &other) const {
	// 	if (vertexIdx.size() != other.vertexIdx.size())
	// 		return false;
	// 	for (size_t i = 0; i < vertexIdx.size(); ++i) {
	// 		if (vertexIdx[i] != other.vertexIdx[i])
	// 			return false;
	// 	}
	// 	return true;
	// }
};

// namespace std {
// template <> struct hash<Face> {
// 	size_t operator()(const Face &f) const {
// 		size_t seed = 0;
// 		hash<size_t> sizeHasher;
// 		for (size_t i = 0; i < f.vertexIdx.size(); ++i) {
// 			combine(seed, sizeHasher(f.vertexIdx[i]));
// 		}

// 		return seed;
// 	}

//   private:
// 	void combine(size_t &seed, size_t hashValue) const {
// 		seed ^= hashValue + 0x9e3779b9 + (seed << 6) + (seed >> 2);
// 	}
// };
// } // namespace std