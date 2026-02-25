#pragma once

#include "crest_cfd/config.hpp"
#include "crest_cfd/core/conserved.hpp"
#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/mesh.hpp"

#include <functional>

class MeshInitializer {
  public:
	virtual ~MeshInitializer() = default;
	virtual void initialize(Mesh &mesh) const = 0;
};

class AdiabaticInit : public MeshInitializer {
  public:
	AdiabaticInit() {}

	void initialize(Mesh &mesh) const override {
		for (Cell &cell : mesh.getCells()) {
			cell.U.setToAdiabaticEq(cell.center.z);
		}
	}
};

class AdiabaticVelocityInit : public MeshInitializer {
  private:
	std::function<Vector(const Vector &)> velocityFn;

  public:
	AdiabaticVelocityInit(const std::function<Vector(const Vector &)> &fn) : velocityFn(fn) {}

	void initialize(Mesh &mesh) const override {
		for (Cell &cell : mesh.getCells()) {
			cell.U.setToAdiabaticEq(cell.center.z);
			cell.U.setVelocity(velocityFn(cell.center));
		}
	}
};

class GeneralInitializer : public MeshInitializer {
  private:
	std::function<Conserved(const Vector &)> conservedFn;

  public:
	GeneralInitializer(const std::function<Conserved(const Vector &)> &fn) : conservedFn(fn) {}

	void initialize(Mesh &mesh) const override {
		for (Cell &cell : mesh.getCells()) {
			cell.U = conservedFn(cell.center);
		}
	}
};
