#pragma once

#include "conserved.hpp"
#include "face.hpp"
#include "gradients.hpp"
#include "vector.hpp"

#include <cmath>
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
	size_t id;
	std::vector<size_t> facesIdx;
	std::vector<size_t> verticesIdx;
	std::vector<size_t> neighboursIdx;
	double volume;
	double volumeInv;
	double groundHeight;
	Vector center;
	CellType type;
	Conserved U;
	Gradients grads;
	size_t innerCellIdx; // only for ghost cells

	Cell() {}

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
			double direction = (f.cellL == id) ? 1.0 : -1.0;
			volume += (r.dot(f.normal) * direction * f.area);
		}

		volume /= 3.0;
		volumeInv = 1.0 / volume;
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

		if (face.cellL == Vector::ID_NONE) {
			face.cellL = ghost.id;
		} else {
			face.cellR = ghost.id;
		}

		return ghost;
	}

	double getVelocityMag() const {
		return std::sqrt((U.ru * U.ru + U.rv * U.rv + U.rw * U.rw) / (U.rho * U.rho));
	}

	void setSlipWallBC(const Cell &inner, const Vector normal) {
		Vector vInner = Vector(inner.U.ru, inner.U.rv, inner.U.rw) / inner.U.rho;
		Vector vGhost = vInner - 2.0 * vInner.dot(normal) * normal;

		U.rho = inner.U.rho;
		U.ru = inner.U.rho * vGhost.x;
		U.rv = inner.U.rho * vGhost.y;
		U.rw = inner.U.rho * vGhost.z;

		double pInner = inner.U.getPressure();
		double dz = center.z - inner.center.z;
		double pGhost = pInner - inner.U.rho * GRAVITY * dz;

		U.E = U.getEnergy(pGhost);
	}

	void setInletBC(const Conserved inlet) {
		U = inlet;
	}

	void setInletBC(const Vector &velocityIn) {
		U.setToAdiabaticEq(center.z);

		U.ru = U.rho * velocityIn.x;
		U.rv = U.rho * velocityIn.y;
		U.rw = U.rho * velocityIn.z;

		double kineticEnergy = 0.5 * U.rho * velocityIn.normSq();
		U.E += kineticEnergy;
	}

	void setOutletBC(const Cell &inner) {
		Vector vInner = Vector(inner.U.ru, inner.U.rv, inner.U.rw) / inner.U.rho;

		U.rho = Conserved::EqRho(center.z);
		U.ru = U.rho * vInner.x;
		U.rv = U.rho * vInner.y;
		U.rw = U.rho * vInner.z;

		double pGhost = Conserved::EqPressure(center.z);
		U.E = U.getEnergy(pGhost);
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