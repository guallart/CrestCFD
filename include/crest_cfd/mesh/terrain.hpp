#pragma once

#include "crest_cfd/core/vector.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <vector>

class Terrain {
  public:
	std::vector<double> z;
	double xMin, yMin;
	double xMax, yMax;
	double dx, dy;
	double zMin, zMax;
	double Lx, Ly;
	double normalizer;
	size_t Nx, Ny;

	Terrain() : xMin(0), yMin(0), xMax(0), yMax(0), dx(0), dy(0), zMin(0), zMax(0), Lx(0), Ly(0), Nx(0), Ny(0) {}

	static Terrain FlatTerrain(double xMin, double xMax, double yMin, double yMax, size_t Nx, size_t Ny, double zVal) {
		Terrain terrain;
		terrain.xMin = xMin;
		terrain.xMax = xMax;
		terrain.yMin = yMin;
		terrain.yMax = yMax;
		terrain.Nx = Nx;
		terrain.Ny = Ny;
		terrain.Lx = xMax - xMin;
		terrain.Ly = yMax - yMin;
		terrain.dx = (Nx > 0) ? terrain.Lx / Nx : 0;
		terrain.dy = (Ny > 0) ? terrain.Ly / Ny : 0;
		terrain.zMin = zVal;
		terrain.zMax = zVal;
		terrain.z.assign(terrain.Nx * terrain.Ny, zVal);
		return terrain;
	}

	void print() {
		for (size_t j = 0; j < Ny; ++j) {
			for (size_t i = 0; i < Nx; ++i) {
				std::cout << z[i + j * Nx] << " ";
			}
			std::cout << std::endl;
		}
	}

	static Terrain LoadFromAsc(const std::string &filename) {
		Terrain t;
		std::ifstream file(filename);

		if (!file.is_open()) {
			std::cerr << "Error: Could not open file " << filename << std::endl;
			exit(1);
		}

		std::string key;
		double nodata_val;

		file >> key >> t.Nx;	   // ncols
		file >> key >> t.Ny;	   // nrows
		file >> key >> t.xMin;	   // xllcorner
		file >> key >> t.yMin;	   // yllcorner
		file >> key >> t.dx;	   // cellsize
		file >> key >> nodata_val; // NODATA_value

		t.dy = t.dx;

		t.xMax = t.xMin + (t.Nx - 1) * t.dx;
		t.yMax = t.yMin + (t.Ny - 1) * t.dy;

		t.Lx = t.xMax - t.xMin;
		t.Ly = t.yMax - t.yMin;

		size_t total_points = t.Nx * t.Ny;
		t.z.resize(total_points);

		t.zMin = std::numeric_limits<double>::max();
		t.zMax = std::numeric_limits<double>::lowest();

		for (int j = t.Ny - 1; j >= 0; --j) {
			for (size_t i = 0; i < t.Nx; ++i) {
				double val;
				file >> val;

				t.z[i + j * t.Nx] = val;

				if (val != nodata_val) {
					if (val < t.zMin)
						t.zMin = val;
					if (val > t.zMax)
						t.zMax = val;
				}
			}
		}

		file.close();
		return t;
	}

	static Terrain LoadFromXYZ(const std::string &filename) {
		std::ifstream file(filename);
		if (!file.is_open()) {
			std::cerr << "Error: Could not open file " << filename << std::endl;
			return Terrain();
		}

		struct DoubleLess {
			bool operator()(double a, double b) const {
				if (std::abs(a - b) < EPSILON)
					return false;
				return a < b;
			}
		};

		std::vector<Vector> points;
		std::set<double, DoubleLess> xSet;
		std::set<double, DoubleLess> ySet;

		std::string line;
		double x, y, z;

		while (std::getline(file, line)) {
			if (line.empty())
				continue;
			std::stringstream ss(line);
			if (ss >> x >> y >> z) {
				points.push_back({x, y, z});
				xSet.insert(x);
				ySet.insert(y);
			}
		}

		if (points.empty())
			return Terrain();

		std::vector<double> distinctX(xSet.begin(), xSet.end());
		std::vector<double> distinctY(ySet.begin(), ySet.end());

		Terrain t;
		t.Nx = distinctX.size();
		t.Ny = distinctY.size();

		t.xMin = distinctX.front();
		t.xMax = distinctX.back();
		t.yMin = distinctY.front();
		t.yMax = distinctY.back();

		t.Lx = t.xMax - t.xMin;
		t.Ly = t.yMax - t.yMin;

		t.dx = (t.Nx > 1) ? t.Lx / (t.Nx - 1) : 0.0;
		t.dy = (t.Ny > 1) ? t.Ly / (t.Ny - 1) : 0.0;

		t.z.resize(t.Nx * t.Ny, 0.0);
		t.zMin = std::numeric_limits<double>::max();
		t.zMax = std::numeric_limits<double>::lowest();

		for (const auto &p : points) {
			size_t i = (t.dx > 0) ? static_cast<size_t>(std::round((p.x - t.xMin) / t.dx)) : 0;
			size_t j = (t.dy > 0) ? static_cast<size_t>(std::round((p.y - t.yMin) / t.dy)) : 0;

			if (i < t.Nx && j < t.Ny) {
				t.z[i + j * t.Nx] = p.z;

				if (p.z < t.zMin)
					t.zMin = p.z;
				if (p.z > t.zMax)
					t.zMax = p.z;
			}
		}

		return t;
	}

	double getElevation(size_t i, size_t j) const {
		return z[i + j * Nx];
	}

	Vector getPoint(size_t i, size_t j) const {
		double x = xMin + i * dx;
		double y = yMin + j * dy;
		double z = getElevation(i, j);
		return Vector(x, y, z);
	}

	std::pair<double, double> getElevationRange() const {
		return {zMin, zMax};
	}

	void exportToCSV(const std::string &filename) const {
		std::ofstream file(filename);
		if (!file.is_open()) {
			std::cerr << "Error: Could not open file for export." << std::endl;
			return;
		}

		for (size_t j = 0; j < Ny; ++j) {
			for (size_t i = 0; i < Nx; ++i) {
				file << z[i + j * Nx] << (i == Nx - 1 ? "" : ",");
			}
			file << "\n";
		}
		file.close();
	}
};