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
  private:
	Mesh() {}

  public:
	std::vector<Vector> vertices;
	std::vector<Face> faces;
	std::vector<Cell> cells;
	double dx, dy, dz;

	static inline size_t idx(size_t i, size_t j, size_t k) {
		return i + j * Nx + k * Nx * Ny;
	}

	static Mesh FlatTerrainMesh(const Terrain &terrain,
								std::vector<double> heights) {
		Mesh mesh;

		std::sort(heights.begin(), heights.end(), std::greater<double>());
		std::vector<size_t> zCount(Nx * Ny, 0);

		mesh.dx = Lx / Nx;
		mesh.dy = Ly / Ny;
		mesh.dz = Lz / Nz;
		mesh.cells.assign(Nx * Ny * Nz, Cell());
		mesh.vertices.reserve((Nx + 1) * (Ny + 1) * (Nz + 1));

		std::unordered_set<Vector> verticesSet;

		// create cells
		for (size_t j = 0; j < Ny - 1; ++j) {
			for (size_t i = 0; i < Nx - 1; ++i) {

				double h00 = terrain.getElevation(i, j);
				double h10 = terrain.getElevation(i + 1, j);
				double h01 = terrain.getElevation(i, j + 1);
				double h11 = terrain.getElevation(i + 1, j + 1);

				double minHeight = std::min({h00, h10, h01, h11});
				double avgHeight = (h00 + h10 + h01 + h11) / 4.0;

				auto validHeights = heights | std::views::take_while(
												  [minHeight](const auto &z) {
													  return z >= minHeight;
												  });

				size_t currentZCount = std::ranges::distance(validHeights);
				zCount[i + Nx * j] = currentZCount;

				for (size_t k = 0; k < currentZCount - 1; ++k) {
					Vector p00 = terrain.getPoint(i, j);
					Vector p10 = terrain.getPoint(i + 1, j);
					Vector p01 = terrain.getPoint(i, j + 1);
					Vector p11 = terrain.getPoint(i + 1, j + 1);

					double z_top = heights[k];
					double z_bot = heights[k + 1];

					Vector p0 =
						mesh.insertVertex({p00.x, p00.y, z_bot}, verticesSet);
					Vector p1 =
						mesh.insertVertex({p10.x, p10.y, z_bot}, verticesSet);
					Vector p2 =
						mesh.insertVertex({p10.x, p10.y, z_top}, verticesSet);
					Vector p3 =
						mesh.insertVertex({p00.x, p00.y, z_top}, verticesSet);
					Vector p4 =
						mesh.insertVertex({p01.x, p01.y, z_bot}, verticesSet);
					Vector p5 =
						mesh.insertVertex({p11.x, p11.y, z_bot}, verticesSet);
					Vector p6 =
						mesh.insertVertex({p11.x, p11.y, z_top}, verticesSet);
					Vector p7 =
						mesh.insertVertex({p01.x, p01.y, z_top}, verticesSet);

					Cell cell;
					cell.id = idx(i, j, k);
					cell.i = i;
					cell.j = j;
					cell.k = k;
					cell.groundHeight = avgHeight;
					cell.volume =
						(p10.x - p00.x) * (p01.y - p00.y) * (z_top - z_bot);
					cell.volumeInv = 1.0 / cell.volume;
					cell.verticesIdx = {p0.id, p1.id, p2.id, p3.id,
										p4.id, p5.id, p6.id, p7.id};
					cell.type = CellType::Normal;

					mesh.cells[cell.id] = std::move(cell);
				}
			}
		}

		// create faces
		for (size_t j = 0; j < Ny - 1; ++j) {
			for (size_t i = 0; i < Nx - 1; ++i) {
				for (size_t k = 0; k < zCount[i + Nx * j]; ++k) {
					Cell &cell = mesh.cells[idx(i, j, k)];
					if (cell.type != CellType::Normal)
						continue;

					const auto &v = cell.verticesIdx;
					auto createFace = [&](const std::vector<size_t> &v_indices,
										  FaceType default_type,
										  bool is_boundary, size_t neigh_id) {
						Face face(mesh.vertices[v[v_indices[0]]],
								  mesh.vertices[v[v_indices[1]]],
								  mesh.vertices[v[v_indices[2]]],
								  mesh.vertices[v[v_indices[3]]]);
						face.cellL = cell.id;

						if (is_boundary) {
							face.type = default_type;
							face.cellR = 0; // No neighbor
						} else {
							face.type = FaceType::Interior;
							face.cellR = neigh_id;
						}
						return face;
					};

					// --- Top Wall ---
					bool isBoundary = (k == 0);
					size_t upNeigh = idx(i, j, k - 1);
					mesh.faces.push_back(createFace({3, 7, 6, 2}, FaceType::Sky,
													isBoundary, upNeigh));

					// --- South Wall ---
					isBoundary = (j == 0);
					size_t southNeigh = idx(i, j - 1, k);
					mesh.faces.push_back(createFace(
						{3, 2, 1, 0}, FaceType::Inlet, isBoundary, southNeigh));

					// --- West Wall ---
					isBoundary = (i == 0);
					size_t westNeigh = idx(i - 1, j, k);
					mesh.faces.push_back(createFace(
						{0, 4, 7, 3}, FaceType::Inlet, isBoundary, westNeigh));

					// --- Bottom Wall ---
					isBoundary = (k == zCount[i + Nx * j] - 1);
					size_t lowNeigh = idx(i, j, k + 1);
					mesh.faces.push_back(createFace(
						{0, 1, 5, 4}, FaceType::Terrain, isBoundary, lowNeigh));

					// --- North Wall ---
					isBoundary = (j == Ny - 2);
					size_t northNeigh = idx(i, j + 1, k);
					mesh.faces.push_back(createFace(
						{4, 5, 6, 7}, FaceType::Inlet, isBoundary, northNeigh));

					// --- East Wall ---
					isBoundary = (i == Nx - 2);
					size_t eastNeigh = idx(i + 1, j, k);
					mesh.faces.push_back(createFace(
						{1, 2, 6, 5}, FaceType::Inlet, isBoundary, eastNeigh));
				}
			}
		}

		return mesh;
	}

	void initAtmosphericEquilibrium() {
		for (auto &cell : cells) {
			cell.U.setToEquilibrium(cell.center.z);
		}
	}

  private:
	Vector insertVertex(const Vector &vec,
						std::unordered_set<Vector> &verticesSet) {
		auto [it, inserted] = verticesSet.insert(vec);

		if (inserted) {
			it->setId(vertices.size());
			vertices.push_back(*it);
		}

		return *it;
	}
};