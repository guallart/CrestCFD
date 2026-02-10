#pragma once

#include "cell.hpp"
#include "config.hpp"
#include "face.hpp"
#include "terrain.hpp"
#include "vector.hpp"

#include <algorithm>
#include <format>
#include <iomanip>
#include <iostream>
#include <ranges>
#include <span>
#include <string>
#include <unordered_set>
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

class Mesh {
  public:
	std::vector<Vector> vertices;
	std::vector<Face> faces;
	std::vector<Cell> cells;
	std::vector<size_t> boundaryCellsIdx;
	double dx, dy;
	double Lx, Ly;
	size_t Nx, Ny;
	size_t cellCount;

	Mesh() {}

	std::span<Cell> getCells() {
		return {cells.data(), cellCount};
	}

	std::span<const Cell> getCells() const {
		return {cells.begin(), cellCount};
	}

	std::span<Cell> getGhostCells() {
		return {cells.data() + cellCount, cellCount + cells.size()};
	}

	std::span<const Cell> getGhostCells() const {
		return {cells.begin() + cellCount, cellCount + cells.size()};
	}

	void initAtmosphericEquilibrium() {
		for (auto &cell : getCells()) {
			cell.U.setToEquilibriumAtmosphere(cell.center.z);
		}
	}

	Vector getOrAddVertex(const Vector &vec, std::unordered_set<Vector> &verticesSet) {
		auto [v, inserted] = verticesSet.insert(vec);

		if (inserted) {
			v->setId(vertices.size());
			vertices.push_back(*v);
		}

		return *v;
	}

	Face getOrAddFace(Face face, std::unordered_set<Face> &facesSet, size_t currentCellId) {
		auto [it, inserted] = facesSet.insert(face);

		if (inserted) {
			face.setId(faces.size());
			face.cellL = currentCellId;
			face.cellR = -1;
			faces.push_back(face);
			return face;
		} else {
			size_t existingIdx = it->id;
			faces[existingIdx].cellR = currentCellId;
			return faces[existingIdx];
		}
	}

	
};