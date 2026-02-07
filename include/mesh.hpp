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
  private:
	Mesh() {}

  public:
	std::vector<Vector> vertices;
	std::vector<Face> faces;
	std::vector<Cell> cells;
	double dx, dy;
	double Lx, Ly;
	size_t Nx, Ny;
	size_t cellCount;

	inline size_t idx(size_t i, size_t j, size_t k) {
		return i + j * Nx + k * Nx * Ny;
	}

	std::span<Cell> getCells() {
		return {cells.data(), cellCount};
	}

	std::span<const Cell> getCells() const {
		return {cells.begin(), cellCount};
	}

	static Mesh RegularMesh(size_t Nx, size_t Ny, double Lx, double Ly, std::vector<double> heights) {
		Mesh mesh;

		mesh.Lx = Lx;
		mesh.Ly = Ly;
		mesh.Nx = Nx;
		mesh.Ny = Ny;
		mesh.dx = Lx / Nx;
		mesh.dy = Ly / Ny;

		std::sort(heights.begin(), heights.end(), std::greater<double>());
		size_t Nz = heights.size() - 1;

		mesh.cellCount = Nx * Ny * Nz;
		mesh.cells.reserve(mesh.cellCount);
		mesh.vertices.reserve((Nx + 1) * (Ny + 1) * (Nz + 1));

		// vertices
		for (size_t k = 0; k < Nz + 1; ++k) {
			for (size_t j = 0; j < Ny + 1; ++j) {
				for (size_t i = 0; i < Nx + 1; ++i) {
					Vector v = Vector(i * mesh.dx, j * mesh.dy, heights[k]);
					v.setId(mesh.vertices.size());
					mesh.vertices.push_back(v);
				}
			}
		}

		auto v_idx = [&](size_t i, size_t j, size_t k) { return i + j * (Nx + 1) + k * (Nx + 1) * (Ny + 1); };

		// x faces
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx + 1; ++i) {
					Vector v0 = mesh.vertices[v_idx(i, j, k + 1)];
					Vector v3 = mesh.vertices[v_idx(i, j, k)];
					Vector v7 = mesh.vertices[v_idx(i, j + 1, k)];
					Vector v4 = mesh.vertices[v_idx(i, j + 1, k + 1)];

					Face face({v0, v4, v7, v3});
					face.setId(mesh.faces.size());
					face.vertexIdx = {v0.id, v3.id, v7.id, v4.id};
					face.type = i == 0 || i == Nx ? FaceType::Inlet : FaceType::Interior;
					mesh.faces.push_back(face);
				}
			}
		}

		// y faces
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny + 1; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					Vector v0 = mesh.vertices[v_idx(i, j, k + 1)];
					Vector v1 = mesh.vertices[v_idx(i + 1, j, k + 1)];
					Vector v2 = mesh.vertices[v_idx(i + 1, j, k)];
					Vector v3 = mesh.vertices[v_idx(i, j, k)];

					Face face({v0, v3, v2, v1});
					face.setId(mesh.faces.size());
					face.vertexIdx = {v0.id, v1.id, v2.id, v3.id};
					face.type = j == 0 || j == Ny ? FaceType::Inlet : FaceType::Interior;
					mesh.faces.push_back(face);
				}
			}
		}

		// z faces
		for (size_t k = 0; k < Nz + 1; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					Vector v3 = mesh.vertices[v_idx(i, j, k)];
					Vector v2 = mesh.vertices[v_idx(i + 1, j, k)];
					Vector v6 = mesh.vertices[v_idx(i + 1, j + 1, k)];
					Vector v7 = mesh.vertices[v_idx(i, j + 1, k)];

					Face face({v3, v7, v6, v2});
					face.setId(mesh.faces.size());
					face.vertexIdx = {v3.id, v2.id, v6.id, v7.id};
					face.type = k == 0 ? FaceType::Sky : k == Nz ? FaceType::Terrain : FaceType::Interior;
					mesh.faces.push_back(face);
				}
			}
		}

		size_t xFacesCount = (Nx + 1) * Ny * Nz;
		size_t yFacesCount = Nx * (Ny + 1) * Nz;

		size_t offset_x = 0;
		size_t offset_y = xFacesCount;
		size_t offset_z = xFacesCount + yFacesCount;

		size_t xFaceStrideJ = (Nx + 1);
		size_t xFaceStrideK = (Nx + 1) * Ny;

		size_t yFaceStrideJ = Nx;
		size_t yFaceStrideK = Nx * (Ny + 1);

		size_t zFaceStrideJ = Nx;
		size_t zFaceStrideK = Nx * Ny;

		// cells
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					Cell cell;
					cell.id = mesh.cells.size();

					size_t v0 = mesh.vertices[v_idx(i, j, k + 1)].id;
					size_t v1 = mesh.vertices[v_idx(i + 1, j, k + 1)].id;
					size_t v2 = mesh.vertices[v_idx(i + 1, j, k)].id;
					size_t v3 = mesh.vertices[v_idx(i, j, k)].id;
					size_t v4 = mesh.vertices[v_idx(i, j + 1, k + 1)].id;
					size_t v5 = mesh.vertices[v_idx(i + 1, j + 1, k + 1)].id;
					size_t v6 = mesh.vertices[v_idx(i + 1, j + 1, k)].id;
					size_t v7 = mesh.vertices[v_idx(i, j + 1, k)].id;
					cell.verticesIdx = {v0, v1, v2, v3, v4, v5, v6, v7};

					size_t idx_west = offset_x + i + j * xFaceStrideJ + k * xFaceStrideK;
					size_t idx_east = offset_x + (i + 1) + j * xFaceStrideJ + k * xFaceStrideK;
					size_t idx_back = offset_y + i + j * yFaceStrideJ + k * yFaceStrideK;
					size_t idx_front = offset_y + i + (j + 1) * yFaceStrideJ + k * yFaceStrideK;
					size_t idx_bottom = offset_z + i + j * zFaceStrideJ + k * zFaceStrideK;
					size_t idx_top = offset_z + i + j * zFaceStrideJ + (k + 1) * zFaceStrideK;
					cell.facesIdx = {idx_west, idx_east, idx_top, idx_bottom, idx_front, idx_back};

					mesh.cells.push_back(cell);

					for (size_t fIdx : cell.facesIdx) {
						Face &f = mesh.faces[fIdx];
						if (f.cellL == -1) {
							f.cellL = cell.id;
						} else {
							f.cellR = cell.id;
						}
					}
				}
			}
		}

		for (Cell &cell : mesh.cells) {
			cell.build(mesh.vertices, mesh.faces);
		}

		// // create ghost cells
		for (size_t fIdx = 0; fIdx < mesh.faces.size(); ++fIdx) {
			Face &f = mesh.faces[fIdx];

			if (f.cellR == -1) {
				Cell ghost;
				ghost.id = mesh.cells.size();
				ghost.type = CellType::Ghost;

				f.cellR = ghost.id;
				ghost.facesIdx = {fIdx};

				const Cell &interior = mesh.cells[f.cellL];
				ghost.center = f.center + (f.center - interior.center);
				ghost.volume = interior.volume;

				mesh.cells.push_back(ghost);
			}
		}

		return mesh;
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

		std::sort(heights.begin(), heights.end(), std::greater<double>());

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

				std::vector<double> zLevels;
				for (double z : heights) {
					if (z > minHeight) {
						zLevels.push_back(z);
					}
				}

				if (zLevels.empty()) {
					continue;
				}

				for (size_t k = 0; k < zLevels.size() - 1; ++k) {
					double z_top = zLevels[k];
					double z_bot = zLevels[k + 1];

					bool isBottomCell = (h0 > z_bot || h1 > z_bot || h4 > z_bot || h5 > z_bot);

					double z0 = isBottomCell ? h0 : z_bot;
					double z1 = isBottomCell ? h1 : z_bot;
					double z4 = isBottomCell ? h4 : z_bot;
					double z5 = isBottomCell ? h5 : z_bot;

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

					Face faceTop({p3, p2, p6, p7});
					Face faceNorth({p4, p5, p6, p7});
					Face faceSouth({p0, p1, p2, p3});
					Face faceEast({p1, p2, p6, p5});
					Face faceWest({p0, p3, p7, p4});

					Face fTop = mesh.getOrAddFace(faceTop, facesSet, cellCount);
					Face fNorth = mesh.getOrAddFace(faceNorth, facesSet, cellCount);
					Face fSouth = mesh.getOrAddFace(faceSouth, facesSet, cellCount);
					Face fEast = mesh.getOrAddFace(faceEast, facesSet, cellCount);
					Face fWest = mesh.getOrAddFace(faceWest, facesSet, cellCount);
					Cell cell;
					cell.id = cellCount;
					cell.groundHeight = (h0 + h1 + h4 + h5) / 4.0;
					cell.verticesIdx = {p0.id, p1.id, p2.id, p3.id, p4.id, p5.id, p6.id, p7.id};

					if (isBottomCell) {
						Face faceB1({v0, v1, v5});
						Face faceB2({v0, v5, v4});
						Face fB1 = mesh.getOrAddFace(faceB1, facesSet, cellCount);
						Face fB2 = mesh.getOrAddFace(faceB2, facesSet, cellCount);
						cell.facesIdx = {fTop.id, fNorth.id, fSouth.id, fEast.id, fWest.id, fB1.id, fB2.id};
					} else {
						Face fBot = mesh.getOrAddFace(Face({v0, v1, v5, v4}), facesSet, cellCount);
						cell.facesIdx = {fTop.id, fNorth.id, fSouth.id, fEast.id, fWest.id, fBot.id};
					}

					cell.build(mesh.vertices, mesh.faces);

					std::cout << std::format("id {}: center=({:.1f},{:.1f},{:.1f}), volume {:.3f}", cell.id,
											 cell.center.x, cell.center.y, cell.center.z, cell.volume)
							  << std::endl;

					mesh.cells.push_back(cell);
					cellCount++;
				}
			}
		}

		return mesh;
	}

	void initAtmosphericEquilibrium() {
		for (auto &cell : getCells()) {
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

	Face getOrAddFace(Face face, std::unordered_set<Face> &facesSet, size_t currentCellId) {
		auto [it, inserted] = facesSet.insert(face);

		if (inserted) {
			// First time seeing this face
			face.setId(faces.size());
			face.cellL = currentCellId; // Assign the first cell
			face.cellR = -1;			// Explicitly mark Right as empty
			faces.push_back(face);
			return face;
		} else {
			// Face already exists in the mesh
			size_t existingIdx = it->id;
			faces[existingIdx].cellR = currentCellId; // Assign the second cell
			return faces[existingIdx];
		}
	}
};