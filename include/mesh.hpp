#pragma once

#include "cell.hpp"
#include "config.hpp"
#include "face.hpp"
#include "terrain.hpp"
#include "vector.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <iomanip>
#include <iostream>
#include <ranges>
#include <span>
#include <string>
#include <unordered_set>
#include <vector>

class Mesh {
  public:
	std::vector<Vector> vertices;
	std::vector<Face> faces;
	std::vector<Cell> cells;
	size_t cellCount;

	Mesh() {}

	std::span<Cell> getCells() {
		return {cells.begin(), cellCount};
	}

	std::span<const Cell> getCells() const {
		return {cells.begin(), cellCount};
	}

	std::span<Cell> getGhostCells() {
		return {cells.begin() + cellCount, cells.size() - cellCount};
	}

	std::span<const Cell> getGhostCells() const {
		return {cells.begin() + cellCount, cells.size() - cellCount};
	}

	std::span<Cell> getAllCells() {
		return {cells.begin() + cellCount, cells.size() - cellCount};
	}

	std::span<const Cell> getAllCells() const {
		return {cells.begin(), cells.end()};
	}

	void initAtmosphericEquilibrium() {
		for (auto &cell : getCells()) {
			cell.U.setToAdiabaticEq(cell.center.z);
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

	bool checkNans() const {
		for (const auto &cell : cells) {
			if (!std::isfinite(cell.U.rho) || !std::isfinite(cell.U.ru) || !std::isfinite(cell.U.rv) ||
				!std::isfinite(cell.U.rw) || !std::isfinite(cell.U.E) || !std::isfinite(cell.U.rphi)) {

				std::cerr << "\n========================================\n";
				std::cerr << "FATAL: Explosion (NaN or Inf) detected!\n";
				std::cerr << "Cell ID: " << cell.id << " at " << cell.center << "\n";
				std::cerr << "State: rho=" << cell.U.rho << ", ru=" << cell.U.ru << ", rv=" << cell.U.rv
						  << ", rw=" << cell.U.rw << ", E=" << cell.U.E << ", rphi=" << cell.U.rphi << "\n";
				std::cerr << "========================================\n";

				return true;
			}
		}

		return false;
	}

	double totalPhi() const {
		double total = 0.0;
		for (const auto &cell : getCells()) {
			total += cell.U.rphi * cell.volume / cell.U.rho;
		}
		return total;
	}
};