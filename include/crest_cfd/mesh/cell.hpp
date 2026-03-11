#pragma once

#include "crest_cfd/core/conserved.hpp"
#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/physics/gradients.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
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

enum class CellType { Normal, Ghost };

class Cell {
  public:
	size_t id = 0;
	std::vector<size_t> facesIdx;
	std::vector<size_t> verticesIdx;
	double volume = 0.0;
	double volumeInv = 0.0;
	double groundHeight = 0.0;
	double dx = 0.0, dy = 0.0, dz = 0.0;
	Vector center;
	CellType type = CellType::Normal;
	Conserved U;
	Primitive prim;
	Gradients grads;
	size_t innerCellIdx = std::numeric_limits<size_t>::max();
	std::vector<Vector> lsCoeffs;
	double mu_eff = 0.0;
	double volume_cbrt = 0.0;

	Cell() {}

	void build(const std::vector<Vector> &vertices, const std::vector<Face> &faces) {
		type = CellType::Normal;

		Vector sumCenters(0, 0, 0);
		for (size_t vIdx : verticesIdx) {
			sumCenters = sumCenters + vertices[vIdx];
		}
		center = sumCenters / static_cast<double>(verticesIdx.size());

		double minX = std::numeric_limits<double>::max();
		double maxX = std::numeric_limits<double>::lowest();
		double minY = std::numeric_limits<double>::max();
		double maxY = std::numeric_limits<double>::lowest();
		double minZ = std::numeric_limits<double>::max();
		double maxZ = std::numeric_limits<double>::lowest();

		for (size_t vIdx : verticesIdx) {
			const Vector &v = vertices[vIdx];
			minX = std::min(minX, v.x);
			maxX = std::max(maxX, v.x);
			minY = std::min(minY, v.y);
			maxY = std::max(maxY, v.y);
			minZ = std::min(minZ, v.z);
			maxZ = std::max(maxZ, v.z);
		}
		dx = maxX - minX;
		dy = maxY - minY;
		dz = maxZ - minZ;

		volume = 0.0;
		for (size_t fIdx : facesIdx) {
			const Face &f = faces[fIdx];
			Vector r = f.center - center;
			double direction = (f.cellL == id) ? 1.0 : -1.0;
			volume += r.dot(f.normal * direction * f.area);
		}

		volume /= 3.0;
		volumeInv = 1.0 / volume;
		volume_cbrt = std::cbrt(volume);
	}

	static Cell Ghost(size_t newId, const Cell &inner, Face &face) {
		Cell ghost;
		ghost.id = newId;
		ghost.type = CellType::Ghost;

		ghost.facesIdx = {face.id};
		ghost.innerCellIdx = inner.id;
		ghost.center = face.center + (face.center - inner.center);
		ghost.volume = inner.volume;
		ghost.volumeInv = 1.0 / ghost.volume;

		if (face.cellL == ID_NONE) {
			face.cellL = ghost.id;
		} else {
			face.cellR = ghost.id;
		}

		return ghost;
	}

	double getVelocityMag() const {
		return std::sqrt((U.ru * U.ru + U.rv * U.rv + U.rw * U.rw) / (U.rho * U.rho));
	}

	void setSkyBC() {
		U.setToAdiabaticEq(center.z);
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