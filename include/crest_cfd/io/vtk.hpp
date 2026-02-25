#pragma once

#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

void saveToVtk(const Mesh &mesh, const std::string &filename) {
	std::ofstream file(filename);
	if (!file.is_open()) {
		std::cerr << "Error: Could not open file " << filename << " for writing." << std::endl;
		return;
	}

	file << "# vtk DataFile Version 3.0\n";
	file << "Exported from guallart/ClimateFlowSolver++\n";
	file << "ASCII\n";
	file << "DATASET UNSTRUCTURED_GRID\n";

	file << "POINTS " << mesh.vertices.size() << " double\n";
	file << std::fixed << std::setprecision(6);

	for (const auto &v : mesh.vertices) {
		file << v.x << " " << v.y << " " << v.z << "\n";
	}

	size_t totalListSize = 0;
	for (const auto &cell : mesh.getCells()) {
		totalListSize += (1 + cell.verticesIdx.size());
	}

	file << "\nCELLS " << mesh.cellCount << " " << totalListSize << "\n";

	for (const auto &cell : mesh.getCells()) {
		file << cell.verticesIdx.size();
		for (size_t idx : cell.verticesIdx) {
			file << " " << idx;
		}
		file << "\n";
	}

	file << "\nCELL_TYPES " << mesh.cellCount << "\n";

	for (const auto &cell : mesh.getCells()) {
		size_t n = cell.verticesIdx.size();
		if (n == 4) {
			file << "10\n"; // VTK_TETRA
		} else if (n == 8) {
			file << "12\n"; // VTK_HEXAHEDRON
		} else {
			file << "41\n"; // VTK_CONVEX_POINT_SET
		}
	}

	file << "\nCELL_DATA " << mesh.cellCount << "\n";

	file << "SCALARS CellID int 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << cell.id << "\n";
	}

	file << "SCALARS CellType int 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << (cell.type == CellType::Ghost ? 1 : 0) << "\n";
	}

	file << "SCALARS Volume double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << cell.volume << "\n";
	}

	file << "VECTORS Velocity double\n";
	for (const auto &cell : mesh.getCells()) {
		double u = cell.U.ru / cell.U.rho;
		double v = cell.U.rv / cell.U.rho;
		double w = cell.U.rw / cell.U.rho;
		file << u << " " << v << " " << w << "\n";
	}

	file << "VECTORS Vorticity double\n";
	for (const auto &cell : mesh.getCells()) {
		double vort_x = cell.grads.w.y - cell.grads.v.z;
		double vort_y = cell.grads.u.z - cell.grads.w.x;
		double vort_z = cell.grads.v.x - cell.grads.u.y;
		file << vort_x << " " << vort_y << " " << vort_z << "\n";
	}

	file << "SCALARS Energy double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << cell.U.E << "\n";
	}

	file << "SCALARS Pressure double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << cell.U.getPressure() << "\n";
	}

	file << "SCALARS Phi double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << cell.U.rphi << "\n";
	}

	file << "SCALARS Density double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.getCells()) {
		file << cell.U.rho << "\n";
	}

	file.close();
}