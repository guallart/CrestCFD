#pragma once

#include "crest_cfd/core/conserved.hpp"
#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/mesh.hpp"

#include <functional>

void initializeMesh(const std::function<Conserved(const Vector &)> &initFn, Mesh &mesh) {
#pragma omp parallel for
	for (Cell &cell : mesh.getCells()) {
		cell.U = initFn(cell.center);
		cell.prim = cell.U.toPrimitive();
	}
}

Conserved adiabaticEqInit(const Vector &position) {
	return Conserved::AdiabaticEq(position.z);
}

Conserved adiabaticEqWithVelocityInit(const Vector &position, const Vector &velocity) {
	Conserved U = Conserved::AdiabaticEq(position.z);
	U.setVelocity(velocity);
	return U;
}