#pragma once

#include "crest_cfd/config.hpp"
#include "crest_cfd/core/math.hpp"
#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"

#include <cassert>
#include <limits>

/*
		 z
		 |
		 |
		 4             7
		 +-------------+
		/|            /|
	   / |           / |
	 5/  |         6/  |
	 +-------------+   |
	 |   |         |   |
	 |   +---------|---+ ---- y
	 |  /0         |  /3
	 | /           | /
	 |/            |/
	 +-------------+
	/1             2
   /
  /
 x

0: (i  , j  , k  ) — Bottom-Left-Front
1: (i+1, j  , k  ) — Bottom-Right-Front
2: (i+1, j+1, k  ) — Bottom-Right-Back
3: (i  , j+1, k  ) — Bottom-Left-Back
4: (i  , j  , k+1) — Top-Left-Front
5: (i+1, j  , k+1) — Top-Right-Front
6: (i+1, j+1, k+1) — Top-Right-Back
7: (i  , j+1, k+1) — Top-Left-Back
*/

class MeshBuilder {
  public:
	static Mesh RegularMesh(size_t Nx, size_t Ny, size_t Nz, double Lx, double Ly, double Lz) {
		auto heights = linspace(0.0, Lz, Nz + 1);
		return RegularMesh(Nx, Ny, Lx, Ly, heights);
	}

	static Mesh RegularMesh(size_t Nx, size_t Ny, double Lx, double Ly, std::vector<double> heights) {
		Mesh mesh;

		constexpr size_t ID_NONE = std::numeric_limits<size_t>::max();

		double dx = Lx / Nx;
		double dy = Ly / Ny;

		std::sort(heights.begin(), heights.end());
		size_t Nz = heights.size() - 1;

		mesh.cellCount = Nx * Ny * Nz;
		size_t estimatedGhosts = 2 * (Nx * Ny + Nx * Nz + Ny * Nz);
		mesh.cells.reserve(mesh.cellCount + estimatedGhosts);
		mesh.vertices.reserve((Nx + 1) * (Ny + 1) * (Nz + 1));

		// vertices
		for (size_t k = 0; k < Nz + 1; ++k) {
			for (size_t j = 0; j < Ny + 1; ++j) {
				for (size_t i = 0; i < Nx + 1; ++i) {
					Vector v = Vector(i * dx, j * dy, heights[k]);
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
					const Vector &v0 = mesh.vertices[v_idx(i, j, k)];
					const Vector &v3 = mesh.vertices[v_idx(i, j + 1, k)];
					const Vector &v7 = mesh.vertices[v_idx(i, j + 1, k + 1)];
					const Vector &v4 = mesh.vertices[v_idx(i, j, k + 1)];

					Face face({v0, v3, v7, v4});
					face.normal *= face.normal.x < 0.0 ? -1.0 : 1.0;
					face.setId(mesh.faces.size());
					face.vertexIdx = {v0.id, v3.id, v7.id, v4.id};
					face.type = i == 0 ? FaceType::West : i == Nx ? FaceType::East : FaceType::Interior;
					mesh.faces.push_back(face);
				}
			}
		}

		// y faces
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny + 1; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					const Vector &v0 = mesh.vertices[v_idx(i, j, k)];
					const Vector &v4 = mesh.vertices[v_idx(i, j, k + 1)];
					const Vector &v5 = mesh.vertices[v_idx(i + 1, j, k + 1)];
					const Vector &v1 = mesh.vertices[v_idx(i + 1, j, k)];

					Face face({v0, v4, v5, v1});
					face.normal *= face.normal.y < 0.0 ? -1.0 : 1.0;
					face.setId(mesh.faces.size());
					face.vertexIdx = {v0.id, v4.id, v5.id, v1.id};
					face.type = j == 0 ? FaceType::South : j == Ny ? FaceType::North : FaceType::Interior;
					mesh.faces.push_back(face);
				}
			}
		}

		// z faces
		for (size_t k = 0; k < Nz + 1; ++k) {
			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					const Vector &v0 = mesh.vertices[v_idx(i, j, k)];
					const Vector &v1 = mesh.vertices[v_idx(i + 1, j, k)];
					const Vector &v2 = mesh.vertices[v_idx(i + 1, j + 1, k)];
					const Vector &v3 = mesh.vertices[v_idx(i, j + 1, k)];

					Face face({v0, v1, v2, v3});
					face.normal *= face.normal.z < 0.0 ? -1.0 : 1.0;
					face.setId(mesh.faces.size());
					face.vertexIdx = {v0.id, v1.id, v2.id, v3.id};
					face.type = k == 0 ? FaceType::Bottom : k == Nz ? FaceType::Top : FaceType::Interior;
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

					size_t v0 = mesh.vertices[v_idx(i, j, k)].id;
					size_t v1 = mesh.vertices[v_idx(i + 1, j, k)].id;
					size_t v2 = mesh.vertices[v_idx(i + 1, j + 1, k)].id;
					size_t v3 = mesh.vertices[v_idx(i, j + 1, k)].id;
					size_t v4 = mesh.vertices[v_idx(i, j, k + 1)].id;
					size_t v5 = mesh.vertices[v_idx(i + 1, j, k + 1)].id;
					size_t v6 = mesh.vertices[v_idx(i + 1, j + 1, k + 1)].id;
					size_t v7 = mesh.vertices[v_idx(i, j + 1, k + 1)].id;
					cell.verticesIdx = {v0, v1, v2, v3, v4, v5, v6, v7};

					size_t idx_west = offset_x + i + j * xFaceStrideJ + k * xFaceStrideK;
					size_t idx_east = offset_x + (i + 1) + j * xFaceStrideJ + k * xFaceStrideK;
					size_t idx_south = offset_y + i + j * yFaceStrideJ + k * yFaceStrideK;
					size_t idx_north = offset_y + i + (j + 1) * yFaceStrideJ + k * yFaceStrideK;
					size_t idx_bottom = offset_z + i + j * zFaceStrideJ + k * zFaceStrideK;
					size_t idx_top = offset_z + i + j * zFaceStrideJ + (k + 1) * zFaceStrideK;
					cell.facesIdx = {idx_west, idx_east, idx_south, idx_north, idx_bottom, idx_top};

					mesh.faces[idx_west].cellR = cell.id;
					mesh.faces[idx_east].cellL = cell.id;
					mesh.faces[idx_south].cellR = cell.id;
					mesh.faces[idx_north].cellL = cell.id;
					mesh.faces[idx_bottom].cellR = cell.id;
					mesh.faces[idx_top].cellL = cell.id;

					mesh.cells.push_back(cell);
				}
			}
		}

#pragma omp parallel for
		for (Cell &cell : mesh.getCells()) {
			cell.build(mesh.vertices, mesh.faces);
		}

		// create ghost cells
		for (size_t fIdx = 0; fIdx < mesh.faces.size(); ++fIdx) {
			Face &f = mesh.faces[fIdx];

			if (f.cellL != ID_NONE && f.cellR != ID_NONE)
				continue;

			bool isLeftMissing = (f.cellL == ID_NONE);
			size_t innerIdx = isLeftMissing ? f.cellR : f.cellL;
			const Cell &inner = mesh.cells[innerIdx];

			Cell ghost = Cell::Ghost(mesh.cells.size(), inner, f);
			mesh.cells.push_back(ghost);

			if (isLeftMissing) {
				f.cellL = ghost.id;
			} else {
				f.cellR = ghost.id;
			}
		}

		mesh.vertices.shrink_to_fit();
		mesh.faces.shrink_to_fit();
		mesh.cells.shrink_to_fit();

		return mesh;
	}

	static Mesh TerrainMesh(const Terrain &terrain, double domainHeight, double firstLayerHeight = 1.0, double growthRate = 1.2,
							double maxCellHeight = std::numeric_limits<double>::max()) {

		assert(terrain.Nx >= 2 && "Terrain must have at least 2 points in X");
		assert(terrain.Ny >= 2 && "Terrain must have at least 2 points in Y");
		assert(terrain.dx > 0.0 && "Terrain dx must be positive");
		assert(terrain.dy > 0.0 && "Terrain dy must be positive");
		assert(domainHeight > 0.0 && "domainHeight must be positive");
		assert(firstLayerHeight > 0.0 && "firstLayerHeight must be positive");
		assert(firstLayerHeight < domainHeight && "firstLayerHeight must be smaller than domainHeight");
		assert(firstLayerHeight <= maxCellHeight && "firstLayerHeight must be <= maxCellHeight");
		assert(growthRate > 1.0 && "growthRate must be greater than 1.0");
		assert(maxCellHeight > 0.0 && "maxCellHeight must be positive");

		// ── Build vertical offsets ───────────────────────────────────────────
		// Geometric growth until h >= maxCellHeight, then uniform at maxCellHeight
		std::vector<double> offsets;
		offsets.push_back(0.0);

		double h = firstLayerHeight;
		double z = 0.0;
		while (z + h < domainHeight) {
			// Clamp layer height to maxCellHeight — once clamped, stays clamped
			h = std::min(h, maxCellHeight);
			z += h;
			offsets.push_back(z);
			h *= growthRate; // growth only applies below the cap
		}
		offsets.push_back(domainHeight);

		assert(offsets.size() >= 2 && "Not enough layers — increase domainHeight or decrease firstLayerHeight");

		// Find the offset where layers became flat (for blending)
		double blendOffset = domainHeight;
		{
			double hh = firstLayerHeight;
			double zz = 0.0;
			while (zz < domainHeight) {
				if (hh >= maxCellHeight) {
					blendOffset = zz;
					break;
				}
				zz += hh;
				hh *= growthRate;
			}
		}

		size_t Nx = terrain.Nx;
		size_t Ny = terrain.Ny;
		size_t Nz = offsets.size() - 1;

		assert(Nx * Ny * (Nz + 1) < 100'000'000 && "Vertex count suspiciously large, check inputs");
		assert((Nx - 1) * (Ny - 1) * Nz < 100'000'000 && "Cell count suspiciously large, check inputs");

		// ── Mesh allocation ──────────────────────────────────────────────────
		Mesh mesh;
		mesh.cells.reserve((Nx - 1) * (Ny - 1) * Nz);
		mesh.vertices.reserve(Nx * Ny * (Nz + 1));

		auto v_idx = [&](size_t i, size_t j, size_t k) { return i + j * Nx + k * Nx * Ny; };

		// ── Blending function ────────────────────────────────────────────────
		// At offsets below blendOffset: terrain following (sigma = 1)
		// At offsets above blendOffset: flat layers      (sigma = 0)
		// Smooth cubic transition in between
		auto sigma = [&](double offset) -> double {
			if (blendOffset <= 0.0 || offset >= blendOffset)
				return 0.0;
			double s = 1.0 - offset / blendOffset;
			return s * s * (3.0 - 2.0 * s); // smoothstep
		};

		// ── Compute mean elevation for flat reference surface ────────────────
		double meanElevation = 0.0;
		for (size_t j = 0; j < Ny; ++j)
			for (size_t i = 0; i < Nx; ++i)
				meanElevation += terrain.getElevation(i, j);
		meanElevation /= static_cast<double>(Nx * Ny);

		// ── Generate vertices ────────────────────────────────────────────────
		for (size_t k = 0; k < Nz + 1; ++k) {
			double offset = offsets[k];
			double flatZ = meanElevation + offset;
			double blend = sigma(offset);

			for (size_t j = 0; j < Ny; ++j) {
				for (size_t i = 0; i < Nx; ++i) {
					double elevation = terrain.getElevation(i, j);
					double z = flatZ + blend * (elevation - meanElevation);

					Vector v(terrain.xMin + i * terrain.dx, terrain.yMin + j * terrain.dy, z);
					v.setId(mesh.vertices.size());
					mesh.vertices.push_back(v);
				}
			}
		}

		// ── Face insertion helper ────────────────────────────────────────────
		std::unordered_map<Face, size_t> faceMap;
		faceMap.reserve(6 * (Nx - 1) * (Ny - 1) * Nz);

		auto addFaceToMesh = [&](size_t cellId, const std::vector<size_t> &vIds, FaceType borderType) {
			Face newFace = (vIds.size() == 3) ? Face(mesh.vertices[vIds[0]], mesh.vertices[vIds[1]], mesh.vertices[vIds[2]])
											  : Face(mesh.vertices[vIds[0]], mesh.vertices[vIds[1]], mesh.vertices[vIds[2]],
													 mesh.vertices[vIds[3]]);

			auto it = faceMap.find(newFace);
			if (it != faceMap.end()) {
				size_t faceId = it->second;
				mesh.faces[faceId].cellR = cellId;
				mesh.faces[faceId].type = FaceType::Interior;
				mesh.cells[cellId].facesIdx.push_back(faceId);
			} else {
				size_t faceId = mesh.faces.size();
				newFace.setId(faceId);
				newFace.cellL = cellId;
				newFace.type = borderType;
				mesh.faces.push_back(newFace);
				faceMap[newFace] = faceId;
				mesh.cells[cellId].facesIdx.push_back(faceId);
			}
		};

		auto isCollapsedLateral = [&](size_t bot0, size_t bot1, size_t top0, size_t top1) {
			return mesh.vertices[top0].z <= mesh.vertices[bot0].z && mesh.vertices[top1].z <= mesh.vertices[bot1].z;
		};

		// ── Build cells ──────────────────────────────────────────────────────
		for (size_t k = 0; k < Nz; ++k) {
			for (size_t j = 0; j < Ny - 1; ++j) {
				for (size_t i = 0; i < Nx - 1; ++i) {
					size_t v0 = v_idx(i, j, k);
					size_t v1 = v_idx(i + 1, j, k);
					size_t v2 = v_idx(i + 1, j + 1, k);
					size_t v3 = v_idx(i, j + 1, k);
					size_t v4 = v_idx(i, j, k + 1);
					size_t v5 = v_idx(i + 1, j, k + 1);
					size_t v6 = v_idx(i + 1, j + 1, k + 1);
					size_t v7 = v_idx(i, j + 1, k + 1);

					if (mesh.vertices[v4].z <= mesh.vertices[v0].z && mesh.vertices[v5].z <= mesh.vertices[v1].z &&
						mesh.vertices[v6].z <= mesh.vertices[v2].z && mesh.vertices[v7].z <= mesh.vertices[v3].z) {
						continue;
					}

					Cell cell;
					cell.id = mesh.cells.size();
					cell.verticesIdx = {v0, v1, v2, v3, v4, v5, v6, v7};
					mesh.cells.push_back(cell);

					FaceType wType = (i == 0) ? FaceType::West : FaceType::Interior;
					FaceType eType = (i == Nx - 2) ? FaceType::East : FaceType::Interior;
					FaceType sType = (j == 0) ? FaceType::South : FaceType::Interior;
					FaceType nType = (j == Ny - 2) ? FaceType::North : FaceType::Interior;

					if (!isCollapsedLateral(v0, v3, v4, v7))
						addFaceToMesh(cell.id, {v0, v4, v7, v3}, wType);
					if (!isCollapsedLateral(v1, v2, v5, v6))
						addFaceToMesh(cell.id, {v1, v2, v6, v5}, eType);
					if (!isCollapsedLateral(v0, v1, v4, v5))
						addFaceToMesh(cell.id, {v0, v1, v5, v4}, sType);
					if (!isCollapsedLateral(v3, v2, v7, v6))
						addFaceToMesh(cell.id, {v3, v7, v6, v2}, nType);

					addFaceToMesh(cell.id, {v4, v5, v6, v7}, FaceType::Top);

					if (k == 0) {
						// Triangulate to handle non-planar terrain surface
						double diag02 = (mesh.vertices[v2] - mesh.vertices[v0]).norm();
						double diag13 = (mesh.vertices[v3] - mesh.vertices[v1]).norm();

						if (diag02 <= diag13) {
							addFaceToMesh(cell.id, {v0, v1, v2}, FaceType::Bottom);
							addFaceToMesh(cell.id, {v0, v2, v3}, FaceType::Bottom);
						} else {
							addFaceToMesh(cell.id, {v0, v1, v3}, FaceType::Bottom);
							addFaceToMesh(cell.id, {v1, v2, v3}, FaceType::Bottom);
						}
					} else {
						// Flat quad — will match the top face of the cell below exactly
						addFaceToMesh(cell.id, {v0, v1, v2, v3}, FaceType::Interior);
					}
				}
			}
		}

		mesh.cellCount = mesh.cells.size();

#pragma omp parallel for
		for (Cell &cell : mesh.getCells()) {
			cell.build(mesh.vertices, mesh.faces);
		}

		// ── Ghost cells ──────────────────────────────────────────────────────
		for (size_t fIdx = 0; fIdx < mesh.faces.size(); ++fIdx) {
			Face &f = mesh.faces[fIdx];
			if (f.cellL != ID_NONE && f.cellR != ID_NONE)
				continue;

			if (f.type == FaceType::Interior)
				f.type = FaceType::Bottom;

			bool isLeftMissing = (f.cellL == ID_NONE);
			size_t innerIdx = isLeftMissing ? f.cellR : f.cellL;
			const Cell &inner = mesh.cells[innerIdx];

			Cell ghost = Cell::Ghost(mesh.cells.size(), inner, f);
			mesh.cells.push_back(ghost);

			if (isLeftMissing)
				f.cellL = ghost.id;
			else
				f.cellR = ghost.id;
		}

		mesh.vertices.shrink_to_fit();
		mesh.faces.shrink_to_fit();
		mesh.cells.shrink_to_fit();

		return mesh;
	}
};