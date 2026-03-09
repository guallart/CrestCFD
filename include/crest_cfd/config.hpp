#pragma once

inline constexpr double CFL = 0.8;
inline constexpr double GAMMA = 1.4;
inline constexpr double EPSILON = 1e-8;
inline constexpr double MAX_DT = 1e-2;

inline constexpr double PI = 3.14159265358979323846;
inline constexpr double DENSITY_LAPSE_RATE = -0.0013;
inline constexpr double TEMPERATURE_LAPSE_RATE = -0.0065;
inline constexpr double UNIVERSAL_GAS_CONSTANT = 8.31432;
inline constexpr double GRAVITY = 0; // 9.80665;
inline constexpr double AIR_MOLAR_MASS = 0.0289644;
inline constexpr double PRESSURE_SEA_LEVEL = 101325.0;
inline constexpr double TEMPERATURE_SEA_LEVEL = 293.15;
inline constexpr double CALORIFIC_CAPACITY_V = 1214.0;

#include <cstddef>
#include <limits>
inline constexpr size_t ID_NONE = std::numeric_limits<size_t>::max();
