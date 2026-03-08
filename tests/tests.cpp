#include "test_boundary_conditions.hpp"
#include "test_cell.hpp"
#include "test_face.hpp"
#include "test_math.hpp"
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
	runSuite("Math Invert Identity", testInvert3x3Identity);
	runSuite("Math Invert Diagonal", testInvert3x3Diagonal);
	runSuite("Math Invert Symetric", testInvert3x3Symmetric);
	runSuite("Math Invert Singular", testInvert3x3Singular);

	runSuite("Vector Basics", testVectorBasics);
	runSuite("Vector Aritmetic", testVectorArithmetic);
	runSuite("Vector Geometric Operations", testVectorGeometricOperations);
	runSuite("Vector Rotations", testVectorRotation);
	runSuite("Vector Edge Cases", testVectorEdgeCases);

	runSuite("Face Triangle", testTriangleFace);
	runSuite("Face Quad", testQuadFace);
	runSuite("Face Equality", testFaceEqualityAndHash);
	runSuite("Face Degeneracy", testFaceDegeneracy);
	runSuite("Face Normals", testFaceNormals);

	runSuite("Cell Properties", testCellProperties);
	runSuite("Cell Ghost", testCellGhostGeneration);
	runSuite("Cell Volume", testCellVolumeComputation);

	runSuite("Boundary Condition Slip Wall", testSlipWallBC);
	runSuite("Boundary Condition Outlet", testOutletBC);

	runSuite("Mesh Connectivity", testMeshConnectivity);
	runSuite("Mesh Irregular Layers", testMeshIrregularLayers);
	runSuite("Mesh Volume", testMeshVolume);
	runSuite("Mesh Terrain Connectivity", testTerrainMeshConnectivity);
	runSuite("Mesh Terrain Culling", testTerrainMeshCulling);
	runSuite("Mesh Terrain WaterTight", testTerrainMeshWatertight);
	runSuite("Mesh Terrain Volume", testTerrainMeshTotalVolume);

	std::cout << "\nAll Tests Passed Successfully" << std::endl;
	return 0;
}