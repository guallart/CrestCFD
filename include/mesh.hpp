#pragma once

#include "cell.hpp"
#include "config.hpp"
#include "face.hpp"
#include "vertex.hpp"

#include <algorithm>
#include <format>
#include <iomanip>
#include <iostream>
#include <ranges>
#include <string>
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
	std::vector<Cell> cells;
	Mesh() {}

  public:
	std::vector<Vertex> vertices;
	std::vector<Face> faces;
	size_t cellCount;
	double dx, dy, dz;

	auto getCells() const {
		return cells | std::views::filter([](const Cell &c) {
				   return c.type == CellType::Normal;
			   });
	}

	static Mesh RegularMesh() {
		Mesh mesh;

		mesh.dx = Lx / Nx;
		mesh.dy = Ly / Ny;
		mesh.dz = Lz / Nz;

		auto idxV = [](size_t i, size_t j, size_t k) -> size_t {
			return i + j * (Nx + 1) + k * (Nx + 1) * (Ny + 1);
		};

		auto idxC = [](size_t i, size_t j, size_t k) -> size_t {
			return i + j * Nx + k * Nx * Ny;
		};

		// Generate Vertices
		mesh.vertices.reserve((Nx + 1) * (Ny + 1) * (Nz + 1));
		size_t vId = 0;
		for (size_t k = 0; k < Nz + 1; ++k) {
			for (size_t j = 0; j < Ny + 1; ++j) {
				for (size_t i = 0; i < Nx + 1; ++i) {
					mesh.vertices.emplace_back(i * mesh.dx, j * mesh.dy,
											   k * mesh.dz, vId++);
				}
			}
		}

		// Generate Faces
		std::vector<Face> facesX, facesY, facesZ;

		size_t nFacesX = (Nx + 1) * Ny * Nz;
		size_t nFacesY = Nx * (Ny + 1) * Nz;
		size_t nFacesZ = Nx * Ny * (Nz + 1);

		facesX.reserve(nFacesX);
		facesY.reserve(nFacesY);
		facesZ.reserve(nFacesZ);

		size_t globalFaceId = 0;
		// --- X Faces (Normal points +X) ---
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					Face face(mesh.vertices[idxV(i, j, k)],
							  mesh.vertices[idxV(i, j + 1, k)],
							  mesh.vertices[idxV(i, j + 1, k + 1)],
							  mesh.vertices[idxV(i, j, k + 1)]);
					face.type =
						i == 0 || i == Nx ? FaceType::Wall : FaceType::Interior;
					face.id = globalFaceId++;
					facesX.push_back(face);
				}
			}
		}

		// --- Y Faces (Normal points +Y) ---
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny + 1; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					Face face(mesh.vertices[idxV(i, j, k)],
							  mesh.vertices[idxV(i, j, k + 1)],
							  mesh.vertices[idxV(i + 1, j, k + 1)],
							  mesh.vertices[idxV(i + 1, j, k)]);
					face.type =
						j == 0 || j == Ny ? FaceType::Wall : FaceType::Interior;
					face.id = globalFaceId++;
					facesY.push_back(face);
				}
			}
		}

		// --- Z Faces (Normal points +Z) ---
		for (size_t k = 0; k < Nz + 1; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					Face face(mesh.vertices[idxV(i, j, k)],
							  mesh.vertices[idxV(i + 1, j, k)],
							  mesh.vertices[idxV(i + 1, j + 1, k)],
							  mesh.vertices[idxV(i, j + 1, k)]);
					face.type = (k == 0)	? FaceType::Wall
								: (k == Nz) ? FaceType::Sky
											: FaceType::Interior;
					face.setId(globalFaceId++);
					facesZ.push_back(face);
				}
			}
		}

		mesh.faces.reserve(nFacesX + nFacesY + nFacesZ);
		mesh.faces.insert(mesh.faces.end(), facesX.begin(), facesX.end());
		mesh.faces.insert(mesh.faces.end(), facesY.begin(), facesY.end());
		mesh.faces.insert(mesh.faces.end(), facesZ.begin(), facesZ.end());

		size_t offY = facesX.size();
		size_t offZ = offY + facesY.size();

		// Create Internal Cells
		mesh.cells.resize(Nx * Ny * Nz);
		mesh.cellCount = Nx * Ny * Nz;

		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					size_t cId = idxC(i, j, k);
					Cell &cell = mesh.cells[cId];
					cell.id = cId;

					size_t fx_idx = i + j * (Nx + 1) + k * (Nx + 1) * Ny;
					cell.addFaceId(fx_idx);
					cell.addFaceId(fx_idx + 1);

					size_t fy_idx = offY + i + j * Nx + k * Nx * (Ny + 1);
					cell.addFaceId(fy_idx);
					cell.addFaceId(fy_idx + Nx);

					size_t fz_idx = offZ + i + j * Nx + k * Nx * Ny;
					cell.addFaceId(fz_idx);
					cell.addFaceId(fz_idx + Nx * Ny);
				}
			}
		}

		// --- Process X Faces ---
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					size_t fid = i + j * (Nx + 1) + k * (Nx + 1) * Ny;
					Face &f = mesh.faces[fid];

					if (i == 0) {
						f.cellR = idxC(i, j, k);
						Cell ghost = Cell::createGhost(mesh.cells.size());
						mesh.cells.push_back(ghost);
						f.cellL = ghost.id;
					} else if (i == Nx) {
						f.cellL = idxC(i - 1, j, k);
						Cell ghost = Cell::createGhost(mesh.cells.size());
						mesh.cells.push_back(ghost);
						f.cellR = ghost.id;
					} else {
						f.cellL = idxC(i - 1, j, k);
						f.cellR = idxC(i, j, k);
					}
				}
			}
		}

		// --- Process Y Faces ---
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					size_t fid = offY + i + j * Nx + k * Nx * (Ny + 1);
					Face &f = mesh.faces[fid];

					if (j == 0) {
						f.cellR = idxC(i, j, k);
						Cell ghost = Cell::createGhost(mesh.cells.size());
						mesh.cells.push_back(ghost);
						f.cellL = ghost.id;
					} else if (j == Ny) {
						f.cellL = idxC(i, j - 1, k);
						Cell ghost = Cell::createGhost(mesh.cells.size());
						mesh.cells.push_back(ghost);
						f.cellR = ghost.id;
					} else {
						f.cellL = idxC(i, j - 1, k);
						f.cellR = idxC(i, j, k);
					}
				}
			}
		}

		// --- Process Z Faces ---
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					size_t fid = offZ + i + j * Nx + k * Nx * Ny;
					Face &f = mesh.faces[fid];

					if (k == 0) {
						f.cellR = idxC(i, j, k);
						Cell ghost = Cell::createGhost(mesh.cells.size());
						mesh.cells.push_back(ghost);
						f.cellL = ghost.id;
					} else if (k == Nz) {
						f.cellL = idxC(i, j, k - 1);
						Cell ghost = Cell::createGhost(mesh.cells.size());
						mesh.cells.push_back(ghost);
						f.cellR = ghost.id;
					} else {
						f.cellL = idxC(i, j, k - 1);
						f.cellR = idxC(i, j, k);
					}
				}
			}
		}

		size_t nInternal = Nx * Ny * Nz;
		for (size_t i = 0; i < nInternal; ++i) {
			mesh.cells[i].build(mesh.faces);
		}

		return mesh;
	}

	void initAtmosphericEquilibrium() {
		for (auto &cell : cells) {
			cell.U.setToEquilibrium(cell.center.z);
		}
	}
};