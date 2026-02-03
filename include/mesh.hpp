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
	double dx, dy;
	double Lx, Ly;
	size_t Nx, Ny;

	inline size_t idx(size_t i, size_t j, size_t k) {
		return i + j * Nx + k * Nx * Ny;
	}

	static Mesh TerrainMesh(const Terrain &terrain, std::vector<double> heights) {
		Mesh mesh;

		mesh.Lx = terrain.Lx;
		mesh.Ly = terrain.Ly;
		mesh.Nx = terrain.Nx;
		mesh.Ny = terrain.Ny;

		size_t Nx = terrain.Nx;
		size_t Ny = terrain.Ny;
		size_t Nz = heights.size();

		double dx = terrain.dx;
		double dy = terrain.dy;

		std::sort(heights.begin(), heights.end(), std::less<double>());
		std::vector<size_t> zCount(Nx * Ny, 0);

		mesh.dx = terrain.dx;
		mesh.dy = terrain.dy;
		mesh.cells.reserve(Nx * Ny * Nz);
		mesh.vertices.reserve((Nx + 1) * (Ny + 1) * (Nz + 1));

		size_t cellCount = 0;
		std::unordered_set<Face> facesSet;
		std::unordered_set<Vector> verticesSet;

		for (size_t j = 0; j < Ny - 1; ++j) {
			for (size_t i = 0; i < Nx - 1; ++i) {

				double h0 = terrain.getElevation(i, j);
				double h1 = terrain.getElevation(i + 1, j);
				double h4 = terrain.getElevation(i, j + 1);
				double h5 = terrain.getElevation(i + 1, j + 1);

				double minHeight = std::min({h0, h1, h4, h5});
				auto validHeights = heights | std::views::filter([minHeight](auto z) { return z > minHeight; });
				std::vector<double> zLevels(validHeights.begin(), validHeights.end());
				if (zLevels.empty())
					continue;

				for (size_t k = 0; k < zLevels.size(); ++k) {
					double z_top = zLevels[k];
					double z_bot = (k == 0) ? minHeight : zLevels[k - 1];

					bool touchesTerrain = h0 >= z_bot || h1 >= z_bot || h4 >= z_bot || h5 >= z_bot;

					double z0 = touchesTerrain ? h0 : z_bot;
					double z1 = touchesTerrain ? h1 : z_bot;
					double z4 = touchesTerrain ? h4 : z_bot;
					double z5 = touchesTerrain ? h5 : z_bot;

					Vector v0 = Vector(i * dx, j * dy, z0);
					Vector v1 = Vector((i + 1) * dx, j * dy, z1);
					Vector v2 = Vector((i + 1) * dx, j * dy, z_top);
					Vector v3 = Vector(i * dx, j * dy, z_top);
					Vector v4 = Vector(i * dx, (j + 1) * dy, z4);
					Vector v5 = Vector((i + 1) * dx, (j + 1) * dy, z5);
					Vector v6 = Vector((i + 1) * dx, (j + 1) * dy, z_top);
					Vector v7 = Vector(i * dx, (j + 1) * dy, z_top);

					Vector p0 = mesh.getOrAddVertex(v0, verticesSet);
					Vector p1 = mesh.getOrAddVertex(v1, verticesSet);
					Vector p2 = mesh.getOrAddVertex(v2, verticesSet);
					Vector p3 = mesh.getOrAddVertex(v3, verticesSet);
					Vector p4 = mesh.getOrAddVertex(v4, verticesSet);
					Vector p5 = mesh.getOrAddVertex(v5, verticesSet);
					Vector p6 = mesh.getOrAddVertex(v6, verticesSet);
					Vector p7 = mesh.getOrAddVertex(v7, verticesSet);

					auto registerFace = [&](Face tempFace) -> size_t {
						Face &globalFace = mesh.getOrAddFace(tempFace, facesSet);

						if (globalFace.cellL == -1) {
							globalFace.cellL = cellCount;
						} else {
							globalFace.cellR = cellCount;
						}

						return globalFace.id;
					};

					Cell cell;
					cell.id = cellCount;
					cell.type = CellType::Normal;

					size_t f_top = registerFace({p3, p2, p6, p7});
					size_t f_north = registerFace({p4, p5, p6, p7});
					size_t f_south = registerFace({p0, p1, p2, p3});
					size_t f_east = registerFace({p1, p2, p6, p5});
					size_t f_west = registerFace({p0, p3, p7, p4});

					cell.groundHeight = (h0 + h1 + h4 + h5) / 4.0;
					cell.verticesIdx = {p0.id, p1.id, p2.id, p3.id, p4.id, p5.id, p6.id, p7.id};

					if (k == 0 && touchesTerrain) {
						size_t f_b1 = registerFace({p0, p1, p5});
						size_t f_b2 = registerFace({p0, p5, p4});
						cell.facesIdx = {f_top, f_north, f_south, f_east, f_west, f_b1, f_b2};
					} else {
						size_t f_bot = registerFace({p0, p1, p5, p4});
						cell.facesIdx = {f_top, f_north, f_south, f_east, f_west, f_bot};
					}

					cell.build(mesh.faces);

					mesh.cells.push_back(cell);
					cellCount++;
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
	Vector getOrAddVertex(const Vector &vec, std::unordered_set<Vector> &verticesSet) {
		auto [v, inserted] = verticesSet.insert(vec);

		if (inserted) {
			v->setId(vertices.size());
			vertices.push_back(*v);
		}

		return *v;
	}

	Face &getOrAddFace(const Face &face, std::unordered_set<Face> &facesSet) {
		auto [iter, inserted] = facesSet.insert(face);

		if (inserted) {
			Face newFace = *iter;
			newFace.setId(faces.size());

			newFace.cellL = -1;
			newFace.cellR = -1;

			faces.push_back(newFace);
			return faces.back();
		} else {
			size_t existingId = iter->id;
			return faces[existingId];
		}
	}
};