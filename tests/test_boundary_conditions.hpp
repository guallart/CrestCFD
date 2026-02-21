#pragma once

#include "config.hpp"
#include "conserved.hpp"
#include "face.hpp"
#include "mesh.hpp"
#include "boundary_condition.hpp"
#include "profiles.hpp"
#include "helpers.hpp"

#include <cassert>

void testSlipWallBC() {
    Cell inner;
    inner.center = Vector(0.0, 0.0, 1.0);
    inner.U.rho = 1.0;
    inner.U.ru = 10.0;
    inner.U.rv = -5.0;
    inner.U.rw = 0.0;
    inner.U.E = inner.U.getEnergy(101325.0); 

    Face boundaryFace(Vector(0,0,0), Vector(1,0,0), Vector(0,0,1)); 
    boundaryFace.normal = Vector(0, 1, 0);

    Cell ghost;
    ghost.center = Vector(0.0, 1.0, 1.0);

    SlipWallBC bc;
    bc.apply(ghost, inner, boundaryFace);

    assertEquals(10.0, ghost.U.ru, EPSILON, "Tangential velocity preserved");
    assertEquals(5.0, ghost.U.rv, EPSILON, "Normal velocity reflected");
    assertEquals(0.0, ghost.U.rw, EPSILON);
    assertEquals(inner.U.rho, ghost.U.rho);
}

void testVelocityInletBC() {
    Conserved expectedU = Conserved::AdiabaticEq(1.0);

    Cell ghost;
    ghost.center = Vector(0.0, 0.0, 1.0);
    Vector velocityIn(100.0, 0.0, 50.0);

    Face dummyFace(Vector(0,0,0), Vector(1,0,0), Vector(0,1,0));
    Cell dummyInner;

    UniformVelocityInletBC bc(velocityIn);
    bc.apply(ghost, dummyInner, dummyFace);

    double expectedRho = expectedU.rho;
    assertEquals(expectedRho * 100.0, ghost.U.ru, EPSILON);
    assertEquals(0.0, ghost.U.rv, EPSILON);
    assertEquals(expectedRho * 50.0, ghost.U.rw, EPSILON);

    double kinE = 0.5 * expectedRho * (100 * 100 + 50 * 50);
    assert(ghost.U.E > kinE);
}

void testOutletBC() {
    double z = 100.0;
    Conserved adiabatic = Conserved::AdiabaticEq(z);

    Cell inner;
    inner.center = Vector(0.0, 0.0, z);
    inner.U.setToAdiabaticEq(z);
    inner.U.ru = 10.0 * inner.U.rho;
    inner.U.rv = 5.0 * inner.U.rho;
    inner.U.rw = -3.0 * inner.U.rho;
    inner.U.rphi = 42.0;

    Cell ghost;
    ghost.center = Vector(1.0, 0.0, z);
    Face dummyFace(Vector(0,0,0), Vector(1,0,0), Vector(0,1,0));

    OutletBC bc;
    bc.apply(ghost, inner, dummyFace);

    assertEquals(adiabatic.rho, ghost.U.rho, EPSILON, "Unexpected rho value");
    assertEquals(10.0 * adiabatic.rho, ghost.U.ru, EPSILON, "Velocity X zero-gradient failed");
    assertEquals(5.0 * adiabatic.rho, ghost.U.rv, EPSILON, "Velocity Y zero-gradient failed");
    assertEquals(-3.0 * adiabatic.rho, ghost.U.rw, EPSILON, "Velocity Z zero-gradient failed");
    assertEquals(42.0, ghost.U.rphi, EPSILON, "Scalar phi zero-gradient failed");
}

void testVelocityInletPhiSourceBC() {
    Cell ghost;
    ghost.center = Vector(0.0, 0.5, 1.5);
    Vector velocityIn(10.0, 0.0, 0.0);
    Face dummyFace(Vector(0,0,0), Vector(1,0,0), Vector(0,1,0));
    Cell dummyInner;

    auto condition = [](const Vector& pos) -> bool {
        return pos.x <= 0.0 && std::abs(pos.y - 0.5) < 0.25 && std::abs(pos.z - 1.5) < 0.25;
    };

    VelocityInletPhiSourceBC bc(velocityIn, condition);

    bc.apply(ghost, dummyInner, dummyFace);
    assertEquals(100.0, ghost.U.rphi, EPSILON, "Phi source should be active here");

    ghost.center = Vector(0.0, 0.9, 1.5);
    bc.apply(ghost, dummyInner, dummyFace);
    assertEquals(0.0, ghost.U.rphi, EPSILON, "Phi source should be inactive here");
}