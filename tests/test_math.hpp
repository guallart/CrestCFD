#pragma once

#include "helpers.hpp"
#include "crest_cfd/core/math.hpp"

#include <cassert>

void testInvert3x3Identity() {
    double M[3][3] = {
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0}
    };
    double Minv[3][3];
    
    invert3x3(M, Minv);

    assertEquals(Minv[0][0], 1.0);
    assertEquals(Minv[0][1], 0.0);
    assertEquals(Minv[0][2], 0.0);
    
    assertEquals(Minv[1][0], 0.0);
    assertEquals(Minv[1][1], 1.0);
    assertEquals(Minv[1][2], 0.0);
    
    assertEquals(Minv[2][0], 0.0);
    assertEquals(Minv[2][1], 0.0);
    assertEquals(Minv[2][2], 1.0);
}

void testInvert3x3Diagonal() {
    double M[3][3] = {
        {2.0, 0.0, 0.0},
        {0.0, 4.0, 0.0},
        {0.0, 0.0, 8.0}
    };
    double Minv[3][3];
    
    invert3x3(M, Minv);

    assertEquals(Minv[0][0], 0.5);
    assertEquals(Minv[1][1], 0.25);
    assertEquals(Minv[2][2], 0.125);
    
    assertEquals(Minv[0][1], 0.0);
    assertEquals(Minv[1][2], 0.0);
}

void testInvert3x3Symmetric() {
    double M[3][3] = {
        {2.0, 1.0, 0.0},
        {1.0, 2.0, 1.0},
        {0.0, 1.0, 2.0}
    };
    double Minv[3][3];
    
    invert3x3(M, Minv);

    assertEquals(Minv[0][0],  0.75);
    assertEquals(Minv[0][1], -0.50);
    assertEquals(Minv[0][2],  0.25);
    
    assertEquals(Minv[1][0], -0.50);
    assertEquals(Minv[1][1],  1.00);
    assertEquals(Minv[1][2], -0.50);
    
    assertEquals(Minv[2][0],  0.25);
    assertEquals(Minv[2][1], -0.50);
    assertEquals(Minv[2][2],  0.75);
}

void testInvert3x3Singular() {
    double M[3][3] = {
        {1.0, 1.0, 1.0},
        {1.0, 1.0, 1.0},
        {1.0, 1.0, 1.0}
    };
    double Minv[3][3];
    
    bool threwException = false;
    try {
        invert3x3(M, Minv);
    } catch (const std::runtime_error& e) {
        threwException = true;
    }
    
    assert(threwException && "The function should have thrown std::runtime_error with singular matrix.");
}