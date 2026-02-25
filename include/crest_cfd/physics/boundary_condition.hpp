#pragma once

#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"

#include <functional>
#include <limits>
#include <unordered_map>

class SlipWallBC {
  public:
	void apply(Cell &ghostCell, const Cell &innerCell, const Face &boundaryFace) const {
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

class UniformVelocityInletBC {
  private:
	Vector velocityIn;

  public:
	UniformVelocityInletBC(const Vector &vel) : velocityIn(vel) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const {
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * velocityIn.x;
		ghostCell.U.rv = ghostCell.U.rho * velocityIn.y;
		ghostCell.U.rw = ghostCell.U.rho * velocityIn.z;
		ghostCell.U.E = ghostCell.U.getEnergy(innerCell.U.getPressure());
		ghostCell.U.rphi = 0.0;
	}
};

class VelocityInletBC {
  private:
	std::function<Vector(const Vector &)> velocityFn;

  public:
	VelocityInletBC(std::function<Vector(const Vector &)> fn) : velocityFn(fn) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const {
		Vector vel = velocityFn(ghostCell.center);
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * vel.x;
		ghostCell.U.rv = ghostCell.U.rho * vel.y;
		ghostCell.U.rw = ghostCell.U.rho * vel.z;
		ghostCell.U.E = ghostCell.U.getEnergy(innerCell.U.getPressure());
		ghostCell.U.rphi = 0.0;
	}
};

class VelocityInletPhiSourceBC {
  private:
	Vector velocityIn;
	double phiValue;
	std::function<bool(const Vector &)> isActiveAt;

  public:
	VelocityInletPhiSourceBC(const Vector &vel, double phi, std::function<bool(const Vector &)> conditionFn)
		: velocityIn(vel), phiValue(phi), isActiveAt(std::move(conditionFn)) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const {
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

class OutletBC {
  public:
	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const {
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = ghostCell.U.rho * (innerCell.U.ru / innerCell.U.rho);
		ghostCell.U.rv = ghostCell.U.rho * (innerCell.U.rv / innerCell.U.rho);
		ghostCell.U.rw = ghostCell.U.rho * (innerCell.U.rw / innerCell.U.rho);
		ghostCell.U.E = ghostCell.U.getEnergy(innerCell.U.getPressure());
		ghostCell.U.rphi = innerCell.U.rphi;
	}
};

class PeriodicBC {
  private:
	std::reference_wrapper<const Mesh> meshRef;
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

	void apply(Cell &ghostCell, const Cell &, const Face &) const {
		auto it = ghostToTargetMap.find(ghostCell.id);

		if (it != ghostToTargetMap.end()) {
			size_t targetIdx = it->second;
			const Cell &targetCell = meshRef.get().cells[targetIdx];

			ghostCell.U = targetCell.U;
			ghostCell.prim = targetCell.prim;
		}
	}
};

class MovingWallBC {
  private:
	std::function<Vector(const Vector &)> velocityFn;

  public:
	MovingWallBC(std::function<Vector(const Vector &)> fn) : velocityFn(fn) {}

	void apply(Cell &ghostCell, const Cell &innerCell, const Face &boundaryFace) const {
		Vector vInner = Vector(innerCell.U.ru, innerCell.U.rv, innerCell.U.rw) / innerCell.U.rho;
		Vector vWall = velocityFn(boundaryFace.center);

		Vector vGhost = 2.0 * vWall - vInner;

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

class NoSlipWallBC {
  public:
	void apply(Cell &ghostCell, const Cell &innerCell, const Face &) const {
		ghostCell.U.rho = innerCell.U.rho;
		ghostCell.U.ru = -innerCell.U.ru;
		ghostCell.U.rv = -innerCell.U.rv;
		ghostCell.U.rw = -innerCell.U.rw;
		ghostCell.U.rphi = innerCell.U.rphi;

		double pInner = innerCell.U.getPressure();
		double dz = ghostCell.center.z - innerCell.center.z;
		double pGhost = pInner - innerCell.U.rho * GRAVITY * dz;

		ghostCell.U.E = ghostCell.U.getEnergy(pGhost);
	}
};

using AnyBC = std::variant<SlipWallBC, UniformVelocityInletBC, OutletBC, PeriodicBC, VelocityInletBC, VelocityInletPhiSourceBC,
						   NoSlipWallBC, MovingWallBC>;

struct BoundaryPatch {
	std::string name;
	std::vector<size_t> ghostCellIds;
	AnyBC bc;
};

std::vector<BoundaryPatch> getBoundaryPatches(std::unordered_map<FaceType, AnyBC> &bcMap, const Mesh &mesh) {
	std::vector<size_t> topFaces;
	std::vector<size_t> bottomFaces;
	std::vector<size_t> westFaces;
	std::vector<size_t> eastFaces;
	std::vector<size_t> northFaces;
	std::vector<size_t> southFaces;

	for (const Cell &c : mesh.getGhostCells()) {
		size_t faceId = c.facesIdx[0];
		const FaceType fType = mesh.faces[faceId].type;
		switch (fType) {
		case FaceType::Interior:
			continue;
			break;
		case FaceType::Bottom:
			bottomFaces.push_back(c.id);
			break;
		case FaceType::Top:
			topFaces.push_back(c.id);
			break;
		case FaceType::West:
			westFaces.push_back(c.id);
			break;
		case FaceType::East:
			eastFaces.push_back(c.id);
			break;
		case FaceType::North:
			northFaces.push_back(c.id);
			break;
		case FaceType::South:
			southFaces.push_back(c.id);
			break;
		}
	}

	std::vector<BoundaryPatch> patches;
	patches.emplace_back(BoundaryPatch{.name = "Top", .ghostCellIds = std::move(topFaces), .bc = bcMap[FaceType::Top]});
	patches.emplace_back(BoundaryPatch{.name = "Bottom", .ghostCellIds = std::move(bottomFaces), .bc = bcMap[FaceType::Bottom]});
	patches.emplace_back(BoundaryPatch{.name = "West", .ghostCellIds = std::move(westFaces), .bc = bcMap[FaceType::West]});
	patches.emplace_back(BoundaryPatch{.name = "East", .ghostCellIds = std::move(eastFaces), .bc = bcMap[FaceType::East]});
	patches.emplace_back(BoundaryPatch{.name = "North", .ghostCellIds = std::move(northFaces), .bc = bcMap[FaceType::North]});
	patches.emplace_back(BoundaryPatch{.name = "South", .ghostCellIds = std::move(southFaces), .bc = bcMap[FaceType::South]});

	return patches;
}

void initializeMesh(const std::function<Conserved(const Vector &)> &initFn, Mesh &mesh) {
#pragma omp parallel for
	for (Cell &cell : mesh.getCells()) {
		cell.U = initFn(cell.center);
		cell.prim = cell.U.toPrimitive();
	}
}