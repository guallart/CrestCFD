#include "test_cell.hpp"
#include "test_face.hpp"
#include "test_mesh.hpp"
#include "test_vector.hpp"

#include <iostream>
#include <string>

void runSuite(const std::string &name, void (*suite_func)()) {
	try {
		suite_func();
		std::cout << "[  PASSED  ] " << name << std::endl;
	} catch (const std::exception &e) {
		std::cerr << "[  FAILED  ] " << name << std::endl;
		std::cerr << "    Reason: " << e.what() << std::endl;
		exit(1);
	} catch (...) {
		std::cerr << "[  FAILED  ] " << name << " (Unknown exception thrown)" << std::endl;
		exit(1);
	}
}
int main() {
	runSuite("Vector Basics", testVectorBasics);
	runSuite("Vector Aritmetic", testVectorArithmetic);
	runSuite("Vector Geometric Operations", testVectorGeometricOperations);
	runSuite("Vector Rotations", testVectorRotation);
	runSuite("Vector Edge Cases", testVectorEdgeCases);

	runSuite("Face Triangle", testTriangleFace);
	runSuite("Face Quad", testQuadFace);
	runSuite("Face Equality", testFaceEqualityAndHash);
	runSuite("Face Setter", testFaceSetters);
	runSuite("Face Degeneracy", testFaceDegeneracy);
	runSuite("Face Normals", testFaceNormals);

	runSuite("Cell Properties", testCellProperties);
	runSuite("Cell Ghost", testCellGhostGeneration);
	runSuite("Cell Volume", testCellVolumeComputation);
	runSuite("Cell Terrain BC", testCellTerrainBC);
	runSuite("Cell Inlet BC", testCellInletBC);
	runSuite("Cell Outlet BC", testCellOutletBC);
	runSuite("Cell Sky BC", testCellSkyBC);

	runSuite("Mesh Connectivity", testMeshConnectivity);
	runSuite("Mesh Boundary Conditions", testMeshBoundaries);
	runSuite("Mesh Irregular Layers", testMeshIrregularLayers);
	runSuite("Mesh Volume", testMeshVolume);

	std::cout << "\nAll Tests Passed Successfully" << std::endl;
	return 0;
}