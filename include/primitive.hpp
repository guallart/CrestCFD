#pragma once

#include <algorithm>

struct Primitive {
    double rho, u, v, w, p, rphi;

    Primitive() : rho(0.0), u(0.0), v(0.0), w(0.0), p(0.0), rphi(0.0) {}
    Primitive(double rho, double u, double v, double w, double p, double rphi) 
        : rho(rho), u(u), v(v), w(w), p(p), rphi(rphi) {}

    inline void min(const Primitive &other) {
        rho = std::min(rho, other.rho);
        u = std::min(u, other.u);
        v = std::min(v, other.v);
        w = std::min(w, other.w);
        p = std::min(p, other.p);
        rphi = std::min(rphi, other.rphi);
    }

    inline void max(const Primitive &other) {
        rho = std::max(rho, other.rho);
        u = std::max(u, other.u);
        v = std::max(v, other.v);
        w = std::max(w, other.w);
        p = std::max(p, other.p);
        rphi = std::max(rphi, other.rphi);
    }
    
    void reset() {
        rho = u = v = w = p = rphi = 0.0;
    }
};