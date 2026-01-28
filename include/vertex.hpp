#pragma once

#include <cmath>
#include <functional>
#include <iostream>
#include <vector>

class Vertex {
  public:
	double x, y, z;
	mutable size_t id;

	Vertex() : x(0.0), y(0.0), z(0.0), id(-1) {}
	Vertex(const Vertex &v) : x(v.x), y(v.y), z(v.z), id(v.id) {}
	Vertex(double x, double y, double z, size_t id = -1)
		: x(x), y(y), z(z), id(id) {}

	Vertex &operator=(const Vertex &v) {
		x = v.x;
		y = v.y;
		z = v.z;
		id = v.id;
		return *this;
	}

	void setId(size_t new_id) const {
		this->id = new_id;
	}

	void add(const Vertex &v) {
		x += v.x;
		y += v.y;
		z += v.z;
	}

	void sub(const Vertex &v) {
		x -= v.x;
		y -= v.y;
		z -= v.z;
	}

	void mul(double scalar) {
		x *= scalar;
		y *= scalar;
		z *= scalar;
	}

	void div(double scalar) {
		if (scalar != 0) {
			x /= scalar;
			y /= scalar;
			z /= scalar;
		}
	}

	Vertex operator+(const Vertex &v) const {
		return {x + v.x, y + v.y, z + v.z};
	}

	Vertex operator-(const Vertex &v) const {
		return {x - v.x, y - v.y, z - v.z};
	}

	double dot(const Vertex &v) const {
		return x * v.x + y * v.y + z * v.z;
	}

	Vertex cross(const Vertex &v) const {
		return {y * v.z - z * v.y, z * v.x - x * v.z, x * v.y - y * v.x};
	}

	double normSq() const {
		return x * x + y * y + z * z;
	}
	double norm() const {
		return std::sqrt(normSq());
	}

	void normalize() {
		double n = norm();
		if (n > 0)
			div(n);
	}

	bool operator==(const Vertex &other) const {
		return x == other.x && y == other.y && z == other.z;
	}

	friend std::ostream &operator<<(std::ostream &os, const Vertex &v) {
		os << "ID[" << v.id << "]: (" << v.x << ", " << v.y << ", " << v.z
		   << ")";
		return os;
	}
};

namespace std {
template <> struct hash<Vertex> {
	size_t operator()(const Vertex &v) const {
		size_t seed = 0;
		combine(seed, v.x);
		combine(seed, v.y);
		combine(seed, v.z);
		return seed;
	}

  private:
	void combine(size_t &seed, double val) const {
		std::hash<long long> hasher;
		long long quantized = static_cast<long long>(std::round(val * 1e6));
		seed ^= hasher(quantized) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
	}
};
} 