#pragma once

#include "vector.hpp"
#include "vector.hpp"


struct Gradients {
    Vector rho, ru, rv, rw, E, rphi;

    Gradients() : rho(0,0,0), ru(0,0,0), rv(0,0,0), rw(0,0,0), E(0,0,0), rphi(0,0,0) {}

    void reset() {
        rho = Vector(0,0,0); ru = Vector(0,0,0); rv = Vector(0,0,0); rw = Vector(0,0,0); E = Vector(0,0,0); rphi = Vector(0,0,0);
    }
};
