#pragma once

#include <chrono>
#include <format>
#include <iostream>
#include <string>

class SimulationLogger {
  private:
	double endTime;
	std::chrono::time_point<std::chrono::steady_clock> startTime;

	std::string formatTime(double totalSeconds) const {
		if (totalSeconds < 0)
			return "00:00:00";
		int h = static_cast<int>(totalSeconds) / 3600;
		int m = (static_cast<int>(totalSeconds) % 3600) / 60;
		int s = static_cast<int>(totalSeconds) % 60;
		return std::format("{:02d}:{:02d}:{:02d}", h, m, s);
	}

  public:
	SimulationLogger(double targetEndTime) : endTime(targetEndTime) {
		startTime = std::chrono::steady_clock::now();
	}

	void logStep(size_t iterCount, double time, double dt) const {
		auto currentTime = std::chrono::steady_clock::now();
		std::chrono::duration<double> elapsed = currentTime - startTime;
		double elapsedSec = elapsed.count();

		double progress = time / endTime;
		std::string etcStr = "--:--:--";

		if (progress > 0.001) {
			double totalEstimatedSec = elapsedSec / progress;
			etcStr = formatTime(totalEstimatedSec - elapsedSec);
		}

		std::cout << std::format("Iter: {:>6} ({:>5.1f} %) | Time: {:.4f} | dt: {:8.4e} | Elapsed: {} | ETC: {}\n", iterCount,
								 100 * progress, time, dt, formatTime(elapsedSec), etcStr);
	}

	void logDivergence(size_t iterCount) const {
		std::cerr << "\n[CRITICAL] Simulation diverged (NaN detected) at iteration " << iterCount << "\n";
	}

	void logFinished(size_t iterCount, double time, double dt) const {
		auto currentTime = std::chrono::steady_clock::now();
		std::chrono::duration<double> elapsed = currentTime - startTime;
		double elapsedSec = elapsed.count();

		std::cout << std::format("Iter: {:>6} ({:>5.1f} %) | Time: {:.4f} | dt: {:8.4e} | Elapsed: {} | ETC: Finished\n",
								 iterCount, 100.0, time, dt, formatTime(elapsedSec));
	}
};