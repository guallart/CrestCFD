#pragma once

#include "crest_cfd/io/io.hpp"

#include <string>

struct SimulationConfig {
	double endTime;
	double outputInterval;
	std::string outputDirectory;
	std::string outputPrefix;
	std::string logFilename;
	size_t consoleOutputInterval;
	size_t nanCheckInterval;
	OutputFormat outputFormat;
};