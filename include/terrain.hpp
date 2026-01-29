#pragma once

#include "vector.hpp"
#include <algorithm>
#include <vector>

class Terrain {
  public:
	std::vector<double> z;
    double xMin;
    double yMin;
    double xMax;
    double yMax;
    double xRes;
    double yRes;
    double zMin;
    double zMax;
    size_t sizeX;
    size_t sizeY;

	Terrain() {}

	static Terrain FlatTerrain(double xMin, double xMax, double yMin,
							  double yMax, size_t sizeX, size_t sizeY) {
		Terrain terrain;
		terrain.xMin = xMin;
		terrain.xMax = xMax;
		terrain.yMin = yMin;
		terrain.yMax = yMax;
		terrain.sizeX = sizeX;
		terrain.sizeY = sizeY;
		terrain.xRes = (xMax - xMin) / (sizeX - 1);
		terrain.yRes = (yMax - yMin) / (sizeY - 1);
		terrain.zMin = 0.0;
		terrain.zMax = 0.0;
		terrain.z.resize(terrain.sizeX * terrain.sizeY, 0.0);
		return terrain;
	}

	double getElevation(size_t i, size_t j) const {
		return z[i + j * sizeX];
	}

	Vector getPoint(size_t i, size_t j) const {
		double x = i * xRes;
		double y = j * yRes;
		double z = getElevation(i, j);
		return Vector(x, y, z);
	}

	std::pair<double, double> getElevationRange() const {
		if (z.empty())
			return {0.0, 0.0};

		const auto [min_it, max_it] = std::minmax_element(z.begin(), z.end());
		return {*min_it, *max_it};
	}
};