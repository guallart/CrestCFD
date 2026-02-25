#pragma once

#include "crest_cfd/config.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

void assertEquals(double expected, double actual, double precision = EPSILON, std::string msg = "") {
	if (std::abs(expected - actual) > precision) {
		throw std::runtime_error(std::string("Assertion failed: expected ") + std::to_string(expected) + ", got " +
								 std::to_string(actual) + (msg.empty() ? "" : " (" + msg + ")"));
	}
}