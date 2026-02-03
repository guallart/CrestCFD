#pragma once

#include "conserved.hpp"
#include "face.hpp"
#include "vector.hpp"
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

	void addFaceId(size_t id) {
		facesIdx.push_back(id);
	}

	double pressure() const {
		return U.pressure(center.z);
	}

	void build(const std::vector<Face> &faces) {
		type = CellType::Normal;
		
		Vector basePoint(0, 0, 0);
		for (size_t fIdx : facesIdx) {
			basePoint = basePoint + faces[fIdx].center;
		}
		basePoint = basePoint / static_cast<double>(facesIdx.size());

		Vector weightedCenterSum(0, 0, 0);
		double totalVolume = 0.0;

		for (size_t fIdx : facesIdx) {
			const Face &f = faces[fIdx];

			Vector r = f.center - basePoint;
			double direction = (static_cast<size_t>(f.cellL) == id) ? 1.0 : -1.0;
			double vPyramid = (r.dot(f.normal * direction) * f.area) / 3.0;

			Vector cPyramid = (f.center * 0.75) + (basePoint * 0.25);

			weightedCenterSum = weightedCenterSum + (cPyramid * vPyramid);
			totalVolume += vPyramid;
		}

		volume = std::abs(totalVolume);
		volumeInv = 1.0 / volume;
		center = weightedCenterSum / totalVolume;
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
} // namespace std