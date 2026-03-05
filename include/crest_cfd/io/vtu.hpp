#pragma once

#include "crest_cfd/core/vector.hpp"
#include "crest_cfd/mesh/cell.hpp"
#include "crest_cfd/mesh/face.hpp"
#include "crest_cfd/mesh/mesh.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

std::string encodeBase64(const unsigned char *bytes_to_encode, size_t in_len) {
	static const std::string base64_chars = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
	std::string ret;
	int i = 0, j = 0;
	unsigned char char_array_3[3], char_array_4[4];

	while (in_len--) {
		char_array_3[i++] = *(bytes_to_encode++);
		if (i == 3) {
			char_array_4[0] = (char_array_3[0] & 0xfc) >> 2;
			char_array_4[1] = ((char_array_3[0] & 0x03) << 4) + ((char_array_3[1] & 0xf0) >> 4);
			char_array_4[2] = ((char_array_3[1] & 0x0f) << 2) + ((char_array_3[2] & 0xc0) >> 6);
			char_array_4[3] = char_array_3[2] & 0x3f;
			for (i = 0; i < 4; i++)
				ret += base64_chars[char_array_4[i]];
			i = 0;
		}
	}
	if (i) {
		for (j = i; j < 3; j++)
			char_array_3[j] = '\0';
		char_array_4[0] = (char_array_3[0] & 0xfc) >> 2;
		char_array_4[1] = ((char_array_3[0] & 0x03) << 4) + ((char_array_3[1] & 0xf0) >> 4);
		char_array_4[2] = ((char_array_3[1] & 0x0f) << 2) + ((char_array_3[2] & 0xc0) >> 6);
		char_array_4[3] = char_array_3[2] & 0x3f;
		for (j = 0; j < i + 1; j++)
			ret += base64_chars[char_array_4[j]];
		while ((i++ < 3))
			ret += '=';
	}
	return ret;
}

template <typename T>
void writeVtkDataArray(std::ofstream &file, const std::string &name, const std::vector<T> &data, int numComponents,
					   const std::string &typeStr) {
	file << "        <DataArray type=\"" << typeStr << "\" Name=\"" << name << "\" NumberOfComponents=\"" << numComponents
		 << "\" format=\"binary\">\n";

	uint32_t numBytes = data.size() * sizeof(T);
	std::vector<unsigned char> buffer(sizeof(uint32_t) + numBytes);

	std::memcpy(buffer.data(), &numBytes, sizeof(uint32_t));

	if (numBytes > 0) {
		std::memcpy(buffer.data() + sizeof(uint32_t), data.data(), numBytes);
	}

	file << "          " << encodeBase64(buffer.data(), buffer.size()) << "\n";
	file << "        </DataArray>\n";
}

void saveToVtuBase64(const Mesh &mesh, const std::string &filename) {
	std::ofstream file(filename);
	if (!file.is_open()) {
		std::cerr << "Error: Could not open file " << filename << " for writing." << std::endl;
		return;
	}

	file << "<?xml version=\"1.0\"?>\n";
	file << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\">\n";
	file << "  <UnstructuredGrid>\n";
	file << "    <Piece NumberOfPoints=\"" << mesh.vertices.size() << "\" NumberOfCells=\"" << mesh.cellCount << "\">\n";

	file << "      <Points>\n";
	std::vector<double> pointsData;
	pointsData.reserve(mesh.vertices.size() * 3);
	for (const auto &v : mesh.vertices) {
		pointsData.push_back(v.x);
		pointsData.push_back(v.y);
		pointsData.push_back(v.z);
	}
	writeVtkDataArray(file, "Points", pointsData, 3, "Float64");
	file << "      </Points>\n";

	file << "      <Cells>\n";
	std::vector<int32_t> connectivity;
	std::vector<int32_t> offsets;
	std::vector<uint8_t> cellTypes;

	int32_t currentOffset = 0;
	for (const auto &cell : mesh.getCells()) {
		for (size_t idx : cell.verticesIdx) {
			connectivity.push_back(static_cast<int32_t>(idx));
		}
		currentOffset += cell.verticesIdx.size();
		offsets.push_back(currentOffset);

		size_t n = cell.verticesIdx.size();
		if (n == 4)
			cellTypes.push_back(10); // VTK_TETRA
		else if (n == 8)
			cellTypes.push_back(12); // VTK_HEXAHEDRON
		else
			cellTypes.push_back(41); // VTK_CONVEX_POINT_SET
	}

	writeVtkDataArray(file, "connectivity", connectivity, 1, "Int32");
	writeVtkDataArray(file, "offsets", offsets, 1, "Int32");
	writeVtkDataArray(file, "types", cellTypes, 1, "UInt8");
	file << "      </Cells>\n";

	// --- CELL DATA ---
	file << "      <CellData>\n";

	std::vector<int32_t> cellIds;
	std::vector<double> volumes, pressures, densities, energies, phis;
	std::vector<double> velocities, vorticities;

	// Reservamos memoria para vectores 3D (Vx, Vy, Vz)
	velocities.reserve(mesh.cellCount * 3);
	vorticities.reserve(mesh.cellCount * 3);

	for (const auto &cell : mesh.getCells()) {
		cellIds.push_back(cell.id); // Asumiendo que guardamos Ghost como CellType aparte si quisieras
		volumes.push_back(cell.volume);
		pressures.push_back(cell.U.getPressure());
		densities.push_back(cell.U.rho);
		energies.push_back(cell.U.E);
		phis.push_back(cell.U.rphi);

		velocities.push_back(cell.U.ru / cell.U.rho);
		velocities.push_back(cell.U.rv / cell.U.rho);
		velocities.push_back(cell.U.rw / cell.U.rho);

		vorticities.push_back(cell.grads.w.y - cell.grads.v.z);
		vorticities.push_back(cell.grads.u.z - cell.grads.w.x);
		vorticities.push_back(cell.grads.v.x - cell.grads.u.y);
	}

	writeVtkDataArray(file, "CellID", cellIds, 1, "Int32");
	writeVtkDataArray(file, "Volume", volumes, 1, "Float64");
	writeVtkDataArray(file, "Pressure", pressures, 1, "Float64");
	writeVtkDataArray(file, "Density", densities, 1, "Float64");
	writeVtkDataArray(file, "Energy", energies, 1, "Float64");
	writeVtkDataArray(file, "Phi", phis, 1, "Float64");

	writeVtkDataArray(file, "Velocity", velocities, 3, "Float64");
	writeVtkDataArray(file, "Vorticity", vorticities, 3, "Float64");

	file << "      </CellData>\n";

	// Cierre
	file << "    </Piece>\n";
	file << "  </UnstructuredGrid>\n";
	file << "</VTKFile>\n";

	file.close();
}