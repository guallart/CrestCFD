#pragma once

#include "crest_cfd/io/pvd.hpp"
#include "crest_cfd/io/vtk.hpp"
#include "crest_cfd/io/vtu.hpp"
#include "crest_cfd/mesh/mesh.hpp"

enum class OutputFormat { VTK, VTU };

void exportMeshData(const Mesh &mesh, const std::string filename, OutputFormat outFormat) {
	switch (outFormat) {

	case OutputFormat::VTK:
		saveToVtk(mesh, filename);
		break;

	case OutputFormat::VTU:
		saveToVtuBase64(mesh, filename);
		break;

	default:
		break;
	}
}