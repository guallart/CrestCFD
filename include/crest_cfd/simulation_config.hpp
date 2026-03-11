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

void logInfo(const SimulationConfig &config, const Mesh &mesh) {
	constexpr int W = 65;

	auto row = [&](const std::string &label, const auto &value) {
		std::cout << std::format("  {:<28}  {}\n", label + ":", value);
	};

	auto divider = [&](const std::string &title = "") {
		if (title.empty())
			std::cout << "  " << std::string(W, '-') << "\n";
		else {
			std::string padded = "-- " + title + " ";
			std::cout << "  " << padded << std::string(W - padded.size(), '-') << "\n";
		}
	};

	divider("Mesh");
	row("Cells", std::format("{}", mesh.getCells().size()));
	row("Ghost cells", std::format("{}", mesh.getGhostCells().size()));
	row("Faces", std::format("{}", mesh.faces.size()));
	row("Vertices", std::format("{}", mesh.vertices.size()));

	divider("Simulation");
	row("End time", std::format("{} s", config.endTime));
	row("Output interval", std::format("{} s", config.outputInterval));
	row("Console interval", std::format("every {} iters", config.consoleOutputInterval));
	row("NaN check", std::format("every {} iters", config.nanCheckInterval));

	divider("Output");
	row("Directory", config.outputDirectory);
	row("Prefix", config.outputPrefix);
	row("Log file", config.logFilename);
	row("Format", getFormat(config.outputFormat));
	divider();
	std::cout << "\n";
}