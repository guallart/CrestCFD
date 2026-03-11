#pragma once

#include "crest_cfd/config.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

template <typename T> std::vector<T> linspace(T start, T end, size_t num) {
	std::vector<T> result;

	if (num == 0)
		return result;
	if (num == 1) {
		result.push_back(start);
		return result;
	}

	result.reserve(num);
	T step = (end - start) / static_cast<T>(num - 1);

	for (size_t i = 0; i < num; ++i) {
		result.push_back(start + static_cast<T>(i) * step);
	}

	return result;
}

#include <cstddef>
#include <vector>

template <typename T> std::vector<T> quadspace(T start, T end, size_t num, T min_spacing) {
	std::vector<T> result;

	if (num == 0)
		return result;

	if (num == 1) {
		result.push_back(start);
		return result;
	}

	if (num == 2) {
		result.push_back(start);
		result.push_back(end);
		return result;
	}

	result.reserve(num);

	T L = end - start;
	size_t K = num - 1;

	T d = 2 * (L - static_cast<T>(K) * min_spacing) / static_cast<T>(K * (K - 1));

	if (d < 0) {
		// min_spacing is too large, fall back to uniform spacing
		d = 0;
		min_spacing = L / static_cast<T>(K);
	}
	T current_pos = start;
	T current_spacing = min_spacing;

	result.push_back(current_pos);

	for (size_t i = 0; i < K; ++i) {
		current_pos += current_spacing;
		result.push_back(current_pos);
		current_spacing += d;
	}

	result.back() = end;

	return result;
}

inline double toRadians(double degrees) {
	return degrees * PI / 180.0;
}

inline double toDegrees(double radians) {
	return radians * 180.0 / PI;
}

inline double venkatakrishnan(double delta_lim, double delta_proj, double epsilon_sq) {
	if (std::abs(delta_proj) < EPSILON)
		return 1.0;

	double num = (delta_lim * delta_lim) + epsilon_sq + 2.0 * delta_proj * delta_lim;
	double den = (delta_lim * delta_lim) + 2.0 * (delta_proj * delta_proj) + (delta_lim * delta_proj) + epsilon_sq;

	return num / den;
}

inline double drand(double amplitude = 1.0) {
	return static_cast<double>(rand()) / static_cast<double>(RAND_MAX) * amplitude;
}

inline void invert3x3(const double M[3][3], double Minv[3][3]) {
	double m00 = M[0][0];
	double m01 = M[0][1];
	double m02 = M[0][2];
	double m11 = M[1][1];
	double m12 = M[1][2];
	double m22 = M[2][2];

	double c00 = m11 * m22 - m12 * m12;
	double c01 = m02 * m12 - m01 * m22;
	double c02 = m01 * m12 - m02 * m11;
	double c11 = m00 * m22 - m02 * m02;
	double c12 = m01 * m02 - m00 * m12;
	double c22 = m00 * m11 - m01 * m01;

	double det = m00 * c00 + m01 * c01 + m02 * c02;

	if (std::abs(det) < EPSILON) {
		throw std::runtime_error("Determinant almost zero at invert3x3. Check mesh quality.");
	}

	double invDet = 1.0 / det;

	Minv[0][0] = c00 * invDet;
	Minv[0][1] = c01 * invDet;
	Minv[0][2] = c02 * invDet;

	Minv[1][0] = Minv[0][1];
	Minv[1][1] = c11 * invDet;
	Minv[1][2] = c12 * invDet;

	Minv[2][0] = Minv[0][2];
	Minv[2][1] = Minv[1][2];
	Minv[2][2] = c22 * invDet;
}