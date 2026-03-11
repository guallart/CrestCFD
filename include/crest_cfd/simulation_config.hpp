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

void logInfo(const SimulationConfig &config, const Mesh &mesh)
{
	std::cout << std::format("Simulation:               {}\n", config.outputPrefix);
	std::cout << std::format("Number of cells:          {}\n", mesh.getCells().size());
	std::cout << std::format("Number of ghost cells:    {}\n", mesh.getGhostCells().size());
	std::cout << std::format("Number of faces:          {}\n", mesh.faces.size());
	std::cout << std::format("End time:                 {}\n", config.endTime);
	std::cout << std::format("File output interval:     {}\n", config.outputInterval);
	std::cout << std::format("Console output interval:  {}\n", config.consoleOutputInterval);
	std::cout << std::format("NaN check interval:       {}\n", config.nanCheckInterval);
	std::cout << std::format("Output directory:         {}\n", config.outputDirectory);
	std::cout << std::format("Log filename:             {}\n", config.logFilename);
	std::cout << std::format("Output format:            {}\n", getFormat(config.outputFormat));
	std::cout << "\n";
}