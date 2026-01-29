#pragma once

#include "conserved.hpp"
#include "face.hpp"
#include "vector.hpp"
#include <vector>

/*
		 3             2
		 +-------------+  ---- x
		/|            /|
	   / |           / |
	 7/  |         6/  |
	 +-------------+   |
	/|   |         |   |
   / |   +---------|---+
  /  |  /0         |  /1
 y   | / |         | /
	 |/  |         |/
	 +-------------+
	 4   |         5
		 |
		 z
*/

enum class CellType { Normal, Ghost };

class Cell {
  public:
	size_t i, j, k;
	size_t id;
	std::vector<size_t> facesIdx;
	std::vector<size_t> verticesIdx;
	std::vector<size_t> neighboursIdx;
	double volume;
	double volumeInv;
	double groundHeight;
	Vector center;
	CellType type = CellType::Ghost;
	Conserved U;

	Cell() {}

	void addFaceId(size_t id) {
		facesIdx.push_back(id);
	}

	double pressure() const {
		return U.pressure(center.z);
	}

	void build(const std::vector<Face> &faces) {
		volume = 0.0;
		center = Vector(0.0, 0.0, 0.0);
		verticesIdx.clear();
		verticesIdx.reserve(8);

		// Calculate i, j, k from cell id
		size_t k = id / (Nx * Ny);
		size_t j = (id % (Nx * Ny)) / Nx;
		size_t i = (id % (Nx * Ny)) % Nx;

		// Add vertices in specific order: v0, v1, v2, v3, v4, v5, v6, v7
		auto idxV = [](size_t ii, size_t jj, size_t kk) -> size_t {
			return ii + jj * (Nx + 1) + kk * (Nx + 1) * (Ny + 1);
		};

		verticesIdx.push_back(idxV(i, j, k));			  // v0
		verticesIdx.push_back(idxV(i + 1, j, k));		  // v1
		verticesIdx.push_back(idxV(i + 1, j + 1, k));	  // v2
		verticesIdx.push_back(idxV(i, j + 1, k));		  // v3
		verticesIdx.push_back(idxV(i, j, k + 1));		  // v4
		verticesIdx.push_back(idxV(i + 1, j, k + 1));	  // v5
		verticesIdx.push_back(idxV(i + 1, j + 1, k + 1)); // v6
		verticesIdx.push_back(idxV(i, j + 1, k + 1));	  // v7

		for (size_t fId : facesIdx) {
			Face face = faces[fId];
			volume += face.center.dot(face.normal) * face.area;
			center.add(face.center);
		}

		volume /= 3.0;
		volumeInv = (volume != 0.0) ? 1.0 / volume : 0.0;
		center.div(faces.size());
	}

	static Cell createGhost(size_t id) {
		Cell ghost;
		ghost.id = id;
		ghost.type = CellType::Ghost;
		ghost.center = Vector(0.0, 0.0, 0.0);
		ghost.volume = 0.0;
		ghost.volumeInv = 0.0;
		ghost.verticesIdx.clear();
		return ghost;
	};

	bool operator==(const Cell &other) const {
		return id == other.id;
	}
};

namespace std {
template <> struct hash<Cell> {
	size_t operator()(const Cell &f) const {
		return f.id;
	}
};
} // namespace std