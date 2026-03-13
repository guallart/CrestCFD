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
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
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

// =============================================================================
// importStateFromVtu
// =============================================================================
// Reads a .vtu file written by saveToVtuBase64() and loads the conserved
// state (rho, ru, rv, rw, E, rphi) into the normal cells of an already-built
// mesh (e.g. one returned by importFromMsh).
//
// After loading, ghost cells are updated by mirroring their inner cell's state,
// so the solver can start immediately.
//
// Assumptions:
//   - The VTU was written by saveToVtuBase64() — binary base64, UInt32 header.
//   - Cell ordering in the VTU matches mesh.getCells() (same .msh export order).
//   - The mesh already has faces, ghost cells, and Cell::build() called.
// =============================================================================

namespace vtu_detail {

inline int b64val(char c) {
	if (c >= 'A' && c <= 'Z')
		return c - 'A';
	if (c >= 'a' && c <= 'z')
		return c - 'a' + 26;
	if (c >= '0' && c <= '9')
		return c - '0' + 52;
	if (c == '+')
		return 62;
	if (c == '/')
		return 63;
	return -1;
}

inline std::vector<unsigned char> decodeBase64(const std::string &in) {
	std::vector<unsigned char> out;
	out.reserve(in.size() * 3 / 4);
	int val = 0, bits = -8;
	for (unsigned char c : in) {
		int d = b64val(static_cast<char>(c));
		if (d == -1)
			continue;
		val = (val << 6) + d;
		bits += 6;
		if (bits >= 0) {
			out.push_back(static_cast<unsigned char>((val >> bits) & 0xFF));
			bits -= 8;
		}
	}
	return out;
}

// Decode a base64 block with a leading UInt32 byte-count header.
template <typename T> std::vector<T> decodeVtkArray(const std::string &b64) {
	auto raw = decodeBase64(b64);
	if (raw.size() < sizeof(uint32_t))
		throw std::runtime_error("VTU base64 block too short");

	uint32_t payloadBytes = 0;
	std::memcpy(&payloadBytes, raw.data(), sizeof(uint32_t));

	size_t n = payloadBytes / sizeof(T);
	std::vector<T> result(n);
	if (n > 0)
		std::memcpy(result.data(), raw.data() + sizeof(uint32_t), payloadBytes);
	return result;
}

// Extract the value of an XML attribute, e.g. Name="Density" -> "Density"
inline std::string xmlAttr(const std::string &line, const std::string &attr) {
	std::string key = attr + "=\"";
	size_t pos = line.find(key);
	if (pos == std::string::npos)
		return "";
	pos += key.size();
	size_t end = line.find('"', pos);
	if (end == std::string::npos)
		return "";
	return line.substr(pos, end - pos);
}

} // namespace vtu_detail

// -----------------------------------------------------------------------------
inline void importStateFromVtu(const std::string &filename, Mesh &mesh) {
	std::ifstream in(filename);
	if (!in.is_open())
		throw std::runtime_error("Cannot open VTU file: " + filename);

	// Fields we care about — must match the Name="..." written by saveToVtuBase64
	const std::vector<std::string> wantedFields = {"Density", "Energy", "Phi", "Velocity"};

	std::unordered_map<std::string, std::vector<double>> data;

	// -------------------------------------------------------------------------
	// Parse DataArray blocks.
	// saveToVtuBase64 writes the base64 payload on a single line immediately
	// after the opening <DataArray ...> tag.
	// -------------------------------------------------------------------------
	std::string line;
	while (std::getline(in, line)) {
		if (line.find("<DataArray") == std::string::npos)
			continue;

		std::string name = vtu_detail::xmlAttr(line, "Name");
		if (name.empty())
			continue;

		bool wanted = std::find(wantedFields.begin(), wantedFields.end(), name) != wantedFields.end();
		if (!wanted)
			continue;

		// The base64 payload is on the next line
		std::string b64line;
		if (!std::getline(in, b64line))
			throw std::runtime_error("Unexpected EOF after DataArray tag for: " + name);

		// Trim leading whitespace
		size_t start = b64line.find_first_not_of(" \t");
		if (start != std::string::npos)
			b64line = b64line.substr(start);

		data[name] = vtu_detail::decodeVtkArray<double>(b64line);
	}

	// -------------------------------------------------------------------------
	// Validate sizes
	// -------------------------------------------------------------------------
	size_t N = mesh.cellCount;

	auto checkSize = [&](const std::string &name, size_t expected) {
		auto it = data.find(name);
		if (it == data.end())
			throw std::runtime_error("Field not found in VTU: " + name);
		if (it->second.size() != expected)
			throw std::runtime_error("Field size mismatch for '" + name + "': expected " + std::to_string(expected) + ", got " +
									 std::to_string(it->second.size()));
	};

	checkSize("Density", N);
	checkSize("Energy", N);
	checkSize("Phi", N);
	checkSize("Velocity", N * 3); // stored as [Vx0,Vy0,Vz0, Vx1,Vy1,Vz1, ...]

	const auto &density = data["Density"];
	const auto &energy = data["Energy"];
	const auto &phi = data["Phi"];
	const auto &velocity = data["Velocity"];

	// -------------------------------------------------------------------------
	// Load conserved state into normal cells.
	// saveToVtuBase64 stored primitive velocities (u = ru/rho), so we
	// reconstruct the conserved momenta as rho*u.
	// -------------------------------------------------------------------------
	for (size_t i = 0; i < N; ++i) {
		Cell &c = mesh.cells[i];

		double rho = density[i];
		double u = velocity[i * 3 + 0];
		double v = velocity[i * 3 + 1];
		double w = velocity[i * 3 + 2];

		c.U.rho = rho;
		c.U.ru = rho * u;
		c.U.rv = rho * v;
		c.U.rw = rho * w;
		c.U.E = energy[i];
		c.U.rphi = phi[i];

		c.prim = c.U.toPrimitive();
	}

	// -------------------------------------------------------------------------
	// Propagate state to ghost cells so the first solver step has valid data.
	// Each ghost stores the index of its inner neighbour in innerCellIdx.
	// -------------------------------------------------------------------------
	for (size_t i = N; i < mesh.cells.size(); ++i) {
		Cell &ghost = mesh.cells[i];
		const Cell &inner = mesh.cells[ghost.innerCellIdx];
		ghost.U = inner.U;
		ghost.prim = inner.prim;
	}
}
