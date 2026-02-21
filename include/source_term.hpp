#pragma once

#include "cell.hpp"
#include "config.hpp"

class SourceTerm {
  public:
	virtual ~SourceTerm() = default;
	virtual Conserved compute(const Cell &cell) const = 0;
};

class GravitySource : public SourceTerm {
  public:
	GravitySource() {}
	Conserved compute(const Cell &cell) const override {
        Conserved source;
		source.rw = -cell.U.rho * GRAVITY;
		source.E = -cell.U.rw * GRAVITY;
        return source;
	}
};

class NoSource : public SourceTerm {
  public:
	NoSource() {}
	Conserved compute(const Cell &) const override {
        return Conserved();
    }
};