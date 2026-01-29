#pragma once

#include <cmath>
#include <iostream>
#include <vector>

class Vector {
  public:
	double x, y, z;
	mutable size_t id;

	Vector() : x(0.0), y(0.0), z(0.0), id(-1) {}
	Vector(const Vector &v) : x(v.x), y(v.y), z(v.z), id(v.id) {}
	Vector(double x, double y, double z, size_t id = -1)
		: x(x), y(y), z(z), id(id) {}

	void setId(size_t newId) const {
		id = newId;
	}

	Vector &operator=(const Vector &v) {
		x = v.x;
		y = v.y;
		z = v.z;
		id = v.id;
		return *this;
	}

	void add(const Vector &v) {
		x += v.x;
		y += v.y;
		z += v.z;
	}

	void sub(const Vector &v) {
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

	Vector operator+(const Vector &v) const {
		return {x + v.x, y + v.y, z + v.z};
	}

	Vector operator-(const Vector &v) const {
		return {x - v.x, y - v.y, z - v.z};
	}

	Vector operator*(const double a) const {
		return {x * a, y * a, z * a};
	}

	Vector operator/(const double a) const {
		return {x / a, y / a, z / a};
	}

	double dot(const Vector &v) const {
		return x * v.x + y * v.y + z * v.z;
	}

	Vector cross(const Vector &v) const {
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

	friend std::ostream &operator<<(std::ostream &os, const Vector &v) {
		os << "ID[" << v.id << "]: (" << v.x << ", " << v.y << ", " << v.z
		   << ")";
		return os;
	}

	bool operator==(const Vector &other) const {
		return x == other.x && y == other.y && z == other.z;
	}
};

namespace std {
template <> struct hash<Vector> {
	size_t operator()(const Vector &v) const {
		size_t h1 = hash<double>{}(v.x);
		size_t h2 = hash<double>{}(v.y);
		size_t h3 = hash<double>{}(v.z);
		return h1 ^ (h2 << 1) ^ (h3 << 2);
	}
};
}