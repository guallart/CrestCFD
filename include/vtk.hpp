#pragma once

#include "cell.hpp"
#include "face.hpp"
#include "mesh.hpp"
#include "vertex.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <string>
#include <vector>

// Assuming your classes (Mesh, Cell, Face, Vertex) are defined or included here

void saveToVtk(const Mesh &mesh, const std::string &filename) {
	std::ofstream file(filename);
	if (!file.is_open()) {
		std::cerr << "Error: Could not open file " << filename
				  << " for writing." << std::endl;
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

	std::vector<std::vector<size_t>> cellNodeConnectivity;
	cellNodeConnectivity.reserve(mesh.cells.size());

	size_t totalListSize = 0;

	for (const auto &cell : mesh.cells) {
		std::vector<size_t> nodes = cell.verticesIdx;
		totalListSize += (1 + nodes.size());
		cellNodeConnectivity.push_back(std::move(nodes));
	}

	file << "\nCELLS " << mesh.cells.size() << " " << totalListSize << "\n";

	for (const auto &nodes : cellNodeConnectivity) {
		file << nodes.size();
		for (size_t nodeIdx : nodes) {
			file << " " << nodeIdx;
		}
		file << "\n";
	}

	file << "\nCELL_TYPES " << mesh.cells.size() << "\n";

	for (const auto &nodes : cellNodeConnectivity) {
		size_t n = nodes.size();
		if (n == 4) {
			file << "10\n"; // VTK_TETRA
		} else if (n == 8) {
			file << "12\n"; // VTK_HEXAHEDRON (vertices are now properly ordered)
		} else {
			file << "41\n"; // VTK_CONVEX_POINT_SET (Safe for arbitrary convex shapes)
		}
	}

	file << "\nCELL_DATA " << mesh.cells.size() << "\n";

	file << "SCALARS CellID int 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.cells) {
		file << cell.id << "\n";
	}

	file << "SCALARS CellType int 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.cells) {
		file << (cell.type == CellType::Ghost ? 1 : 0) << "\n";
	}

	file << "SCALARS Volume double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.cells) {
		file << cell.volume << "\n";
	}

	file << "VECTORS Velocity double\n";
	for (const auto &cell : mesh.cells) {
		if (cell.U.rho > 0.0) {
			double u = cell.U.ru / cell.U.rho;
			double v = cell.U.rv / cell.U.rho;
			double w = cell.U.rw / cell.U.rho;
			file << u << " " << v << " " << w << "\n";
		} else {
			file << "0.0 0.0 0.0\n";
		}
	}

	file << "SCALARS Energy double 1\n";
	file << "LOOKUP_TABLE default\n";
	for (const auto &cell : mesh.cells) {
		file << cell.U.E << "\n";
	}

	file.close();
	std::cout << "Mesh exported successfully to " << filename << std::endl;
}