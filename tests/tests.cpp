#include "test_mesh.hpp"

#include <iostream>
#include <string>

void runSuite(const std::string& name, void (*suite_func)()) {
    try {
        suite_func();
        std::cout << "[  PASSED  ] " << name << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "[  FAILED  ] " << name << std::endl;
        std::cerr << "    Reason: " << e.what() << std::endl;
        exit(1); 
    } catch (...) {
        std::cerr << "[  FAILED  ] " << name << " (Unknown exception thrown)" << std::endl;
        exit(1);
    }
}
int main() {
    runSuite("Mesh Connectivity", testMeshConnectivity);
    runSuite("Mesh Boundary Conditions", testMeshBoundaries);
    runSuite("Mesh Irregular Layers", testMeshIrregularLayers);
    runSuite("Mesh Volume", testMeshVolume);

    std::cout << "\nAll Tests Passed Successfully" << std::endl;
    return 0;
}