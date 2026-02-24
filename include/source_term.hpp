#pragma once

#include "cell.hpp"
#include "config.hpp"

struct GravitySource {
    Conserved operator()(const Cell &cell) const {
        Conserved source;
        source.rw = -cell.U.rho * GRAVITY;
        source.E = -cell.U.rw * GRAVITY;
        return source;
    }
};

struct NoSource {
    Conserved operator()(const Cell &) const {
        return Conserved();
    }
};