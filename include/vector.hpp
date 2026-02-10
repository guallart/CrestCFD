#pragma once

#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

class Vector {
  public:
	double x, y, z;
	mutable size_t id;

	static constexpr size_t ID_NONE = std::numeric_limits<size_t>::max();

	Vector() : x(0.0), y(0.0), z(0.0), id(ID_NONE) {}

	Vector(double x, double y, double z, size_t id = ID_NONE) : x(x), y(y), z(z), id(id) {}

	Vector(const Vector &v) = default;

	void setId(size_t newId) const {
		id = newId;
	}

	void rotateZ(double angleRadians) {
        double c = std::cos(angleRadians);
        double s = std::sin(angleRadians);
        
        double xOld = x;
        x = xOld * c - y * s;
        y = xOld * s + y * c;
    }

	friend Vector operator+(Vector lhs, const Vector &rhs) {
		lhs += rhs;
		return lhs;
	}

	friend Vector operator-(Vector lhs, const Vector &rhs) {
		lhs -= rhs;
		return lhs;
	}

	friend Vector operator*(Vector lhs, double s) {
		lhs *= s;
		return lhs;
	}

	friend Vector operator*(double s, Vector rhs) {
		rhs *= s;
		return rhs;
	}

	friend Vector operator/(Vector lhs, double s) {
		lhs /= s;
		return lhs;
	}

	Vector &operator=(const Vector &v) = default;

	Vector &operator+=(const Vector &v) {
		x += v.x;
		y += v.y;
		z += v.z;
		return *this;
	}

	Vector &operator-=(const Vector &v) {
		x -= v.x;
		y -= v.y;
		z -= v.z;
		return *this;
	}

	Vector &operator*=(double s) {
		x *= s;
		y *= s;
		z *= s;
		return *this;
	}

	Vector &operator/=(double s) {
		double invS = 1.0 / s;
		x *= invS;
		y *= invS;
		z *= invS;
		return *this;
	}

	double dot(const Vector &v) const {
		return x * v.x + y * v.y + z * v.z;
	}

	Vector cross(const Vector &v) const {
		return Vector(y * v.z - z * v.y, z * v.x - x * v.z, x * v.y - y * v.x, ID_NONE);
	}

	double normSq() const {
		return x * x + y * y + z * z;
	}

	double norm() const {
		return std::sqrt(normSq());
	}

	void normalize() {
		double n = normSq();
		if (n > 1.0e-16) {
			double invNorm = 1.0 / std::sqrt(n);
			x *= invNorm;
			y *= invNorm;
			z *= invNorm;
		}
	}

	friend std::ostream &operator<<(std::ostream &os, const Vector &v) {
		if (v.id == ID_NONE)
			os << "(" << v.x << ", " << v.y << ", " << v.z << ")";
		else
			os << "ID[" << v.id << "]:(" << v.x << ", " << v.y << ", " << v.z << ")";
		return os;
	}

	bool operator==(const Vector &other) const {
		return x == other.x && y == other.y && z == other.z;
	}

	bool operator!=(const Vector &other) const {
		return !(*this == other);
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