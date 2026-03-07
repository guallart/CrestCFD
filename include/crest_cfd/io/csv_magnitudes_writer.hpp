#pragma once

#include "crest_cfd/core/conserved.hpp"

#include <format>
#include <fstream>
#include <iostream>
#include <string>


class CsvMagnitudesWriter {
  private:
	std::string filename;
	std::ofstream file;

  public:
	CsvMagnitudesWriter(const std::string &path) : filename(path) {
		file.open(filename);
		if (!file.is_open()) {
			std::cerr << "CRITICAL ERROR: Could not open CSV file " << filename << "\n";
			throw std::runtime_error("Failed to open output log file.");
		} else {
			file << "iteration;time;dt;mass;xMomentum;yMomentum;zMomentum;energy;kinetic_energy\n";
			file.flush();
		}
	}

	void addStep(size_t iterCount, double time, double dt, const Conserved &mags) {
		if (file.is_open()) {
			file << std::format("{};{};{};{};{};{};{};{};{}\n", iterCount, time, dt, mags.rho, mags.ru, mags.rv, mags.rw, mags.E,
								mags.rphi);
			file.flush();
		}
	}

	~CsvMagnitudesWriter() {
		if (file.is_open()) {
			file.close();
		}
	}
};