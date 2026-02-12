#pragma once

#include "vector.hpp"
#include "helpers.hpp"

#include <cassert>

void testVectorBasics() {
    Vector v1;
    assert(v1.x == 0 && v1.y == 0 && v1.z == 0);
    assert(v1.id == Vector::ID_NONE);

    Vector v2(1.0, 2.0, 3.0, 10);
    assert(v2.x == 1.0 && v2.y == 2.0 && v2.z == 3.0);
    assert(v2.id == 10);
}

void testVectorArithmetic() {
    Vector a(1, 2, 3);
    Vector b(4, 5, 6);

    Vector c = a + b;
    assert(c.x == 5 && c.y == 7 && c.z == 9);

    Vector d = b - a;
    assert(d.x == 3 && d.y == 3 && d.z == 3);

    Vector e = a * 2.0;
    assert(e.x == 2 && e.y == 4 && e.z == 6);
}

void testVectorGeometricOperations() {
    Vector a(1, 0, 0);
    Vector b(0, 1, 0);

    assert(a.dot(b) == 0.0);
    assert(a.dot(a) == 1.0);

    Vector c = a.cross(b);
    assert(c.x == 0 && c.y == 0 && c.z == 1);

    Vector v(3, 4, 0);
    assert(v.norm() == 5.0);
    v.normalize();

    assertEquals(v.norm(), 1.0);
    assertEquals(v.x, 0.6);
    assertEquals(v.y, 0.8);
}

void testVectorRotation() {
    Vector v(1, 0, 0);
    v.rotateZ(M_PI / 2.0);
    
    assertEquals(v.x, 0.0);
    assertEquals(v.y, 1.0);
    assertEquals(v.z, 0.0);
}

void testVectorEdgeCases() {
    Vector zero(0, 0, 0);
    zero.normalize();
    assert(zero.x == 0 && zero.y == 0 && zero.z == 0);

    const Vector v(1, 2, 3, 1);
    v.setId(50);
    assert(v.id == 50);
}