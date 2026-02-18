#pragma once

#include "config.hpp"

#include <cstdlib>
#include <iostream>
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

template <typename T> std::vector<T> quadspace(T start, T end, size_t num) {
	std::vector<T> result;

	if (num == 0)
		return result;
	if (num == 1) {
		result.push_back(start);
		return result;
	}

	result.reserve(num);
	T range = end - start;

	for (size_t i = 0; i < num; ++i) {
		T t = static_cast<T>(i) / static_cast<T>(num - 1);
		T quadratic_t = t * t;
		result.push_back(start + quadratic_t * range);
	}

	return result;
}

double toRadians(double degrees) {
	return degrees * PI / 180.0;
}

double toDegrees(double radians) {
	return radians * 180.0 / PI;
}

double venkatakrishnan(double delta_lim, double delta_proj, double epsilon_sq) {
	if (std::abs(delta_proj) < EPSILON)
		return 1.0;

	double num = (delta_lim * delta_lim + epsilon_sq) * delta_proj + 2.0 * (delta_proj * delta_proj) * delta_lim;
	double den =
		(delta_lim * delta_lim + 2.0 * (delta_proj * delta_proj) + delta_lim * delta_proj + epsilon_sq) * delta_proj;

	return num / den;
}

double drand(double amplitude = 1.0) {
	return static_cast<double>(rand()) / static_cast<double>(RAND_MAX) * amplitude;
}