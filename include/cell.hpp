#pragma once

#include "conserved.hpp"
#include "face.hpp"
#include "vector.hpp"
#include <cmath>
#include <stdexcept>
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

	double pressure() const {
		return U.pressure(center.z);
	}

	void build(const std::vector<Vector> &vertices, const std::vector<Face> &faces) {
		type = CellType::Normal;

		Vector sumCenters(0, 0, 0);
		for (size_t vIdx : verticesIdx) {
			sumCenters = sumCenters + vertices[vIdx];
		}
		center = sumCenters / static_cast<double>(verticesIdx.size());

		volume = 0.0;
		for (size_t fIdx : facesIdx) {
			const Face &f = faces[fIdx];
			Vector r = f.center - center;
			double direction = (static_cast<size_t>(f.cellL) == id) ? 1.0 : -1.0;
			volume += (r.dot(f.normal) * direction * f.area);
		}

		volume /= 3.0;
		volumeInv = (volume > 1e-12) ? 1.0 / volume : 0.0;
	}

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
}