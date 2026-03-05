#pragma once
#include <fstream>
#include <string>

class PvdSeriesWriter {
private:
    std::string filename;
    std::ofstream file;

public:
    PvdSeriesWriter(const std::string& path) : filename(path) {
        file.open(filename);
        file << "<?xml version=\"1.0\"?>\n";
        file << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
        file << "  <Collection>\n";
    }

    void addStep(double time, const std::string& vtu_relative_filename) {
        file << "    <DataSet timestep=\"" << time << "\" group=\"\" part=\"0\" file=\"" 
             << vtu_relative_filename << "\"/>\n";
        file.flush();
    }

    ~PvdSeriesWriter() {
        if (file.is_open()) {
            file << "  </Collection>\n";
            file << "</VTKFile>\n";
            file.close();
        }
    }
};