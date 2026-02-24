#pragma once

#include "cell.hpp"
#include "face.hpp"

#include <functional>
#include <limits>
#include <unordered_map>

class BoundaryCondition {
  public:
	virtual ~BoundaryCondition() = default;
	virtual void apply(Cell &ghostCell, const Cell &innerCell, const Face &boundaryFace) const = 0;
};

class SlipWallBC : public BoundaryCondition {
  public:
	void apply(Cell &ghostCell, const Cell &innerCell, const Face &boundaryFace) const override {
		Vector vInner = Vector(innerCell.U.ru, innerCell.U.rv, innerCell.U.rw) / innerCell.U.rho;
		Vector vGhost = vInner - 2.0 * vInner.dot(boundaryFace.normal) * boundaryFace.normal;

		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = innerCell.U.rho * vGhost.x;
		ghostCell.U.rv = innerCell.U.rho * vGhost.y;
		ghostCell.U.rw = innerCell.U.rho * vGhost.z;
		ghostCell.U.rphi = innerCell.U.rphi;

		double pInner = innerCell.U.getPressure();
		double dz = ghostCell.center.z - innerCell.center.z;
		double pGhost = pInner - innerCell.U.rho * GRAVITY * dz;

		ghostCell.U.E = ghostCell.U.getEnergy(pGhost);
	}
};

class UniformVelocityInletBC : public BoundaryCondition {
  private:
	Vector velocityIn;

  public:
	UniformVelocityInletBC(const Vector &vel) : velocityIn(vel) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const override {
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * velocityIn.x;
		ghostCell.U.rv = ghostCell.U.rho * velocityIn.y;
		ghostCell.U.rw = ghostCell.U.rho * velocityIn.z;
		ghostCell.U.E = ghostCell.U.getEnergy(innerCell.U.getPressure());
		ghostCell.U.rphi = 0.0;
	}
};

class VelocityInletBC : public BoundaryCondition {
  private:
	std::function<Vector(const Vector &)> velocityFn;

  public:
	VelocityInletBC(std::function<Vector(const Vector &)> fn) : velocityFn(fn) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const override {
		Vector vel = velocityFn(ghostCell.center);
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * vel.x;
		ghostCell.U.rv = ghostCell.U.rho * vel.y;
		ghostCell.U.rw = ghostCell.U.rho * vel.z;
		ghostCell.U.E = ghostCell.U.getEnergy(innerCell.U.getPressure());
		ghostCell.U.rphi = 0.0;
	}
};

class VelocityInletPhiSourceBC : public BoundaryCondition {
  private:
	Vector velocityIn;
	double phiValue;
	std::function<bool(const Vector &)> isActiveAt;

  public:
	VelocityInletPhiSourceBC(const Vector &vel, double phi, std::function<bool(const Vector &)> conditionFn)
		: velocityIn(vel), phiValue(phi), isActiveAt(std::move(conditionFn)) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const override {
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * velocityIn.x;
		ghostCell.U.rv = ghostCell.U.rho * velocityIn.y;
		ghostCell.U.rw = ghostCell.U.rho * velocityIn.z;

		double kineticEnergy = 0.5 * ghostCell.U.rho * velocityIn.normSq();
		ghostCell.U.E += kineticEnergy;

		if (isActiveAt(ghostCell.center)) {
			ghostCell.U.rphi = phiValue * ghostCell.U.rho;
		} else {
			ghostCell.U.rphi = 0.0;
		}
	}
};

class OutletBC : public BoundaryCondition {
  public:
	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const override {
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * (innerCell.U.ru / innerCell.U.rho);
		ghostCell.U.rv = ghostCell.U.rho * (innerCell.U.rv / innerCell.U.rho);
		ghostCell.U.rw = ghostCell.U.rho * (innerCell.U.rw / innerCell.U.rho);
		ghostCell.U.E = ghostCell.U.getEnergy(innerCell.U.getPressure());
		ghostCell.U.rphi = innerCell.U.rphi;
	}
};

class PeriodicBC : public BoundaryCondition {
  private:
	const Mesh &meshRef;
	std::unordered_map<size_t, size_t> ghostToTargetMap;

  public:
	PeriodicBC(const Mesh &mesh, const Vector &translation) : meshRef(mesh) {
		for (const Cell &ghost : mesh.getGhostCells()) {
			Vector targetCenter = ghost.center + translation;

			size_t targetId = 0;
			double minDistSq = std::numeric_limits<double>::max();

			// TODO: This is really innefficient. Maybe I should pass the target cell id directly?
			for (const Cell &inner : mesh.getCells()) {
				double distSq = (inner.center - targetCenter).normSq();
				if (distSq < minDistSq) {
					minDistSq = distSq;
					targetId = inner.id;
				}
			}

			ghostToTargetMap[ghost.id] = targetId;
		}
	}

	void apply(Cell &ghostCell, const Cell &, const Face &) const override {
		auto it = ghostToTargetMap.find(ghostCell.id);

		if (it != ghostToTargetMap.end()) {
			size_t targetIdx = it->second;
			const Cell &targetCell = meshRef.cells[targetIdx];

			ghostCell.U = targetCell.U;
			ghostCell.prim = targetCell.prim;
		}
	}
};