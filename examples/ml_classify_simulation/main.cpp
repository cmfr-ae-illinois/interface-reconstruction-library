#include "irl/ml_classification/ml_classifier.h"
#include "irl/ml_classification/vtk_in.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;

// Read the next nonempty, non-comment line from the input file.
static std::string readInputLine(std::ifstream& input) {
    std::string line;
    while (std::getline(input, line)) {
        const auto first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos) continue;
        const auto last = line.find_last_not_of(" \t\r");
        line = line.substr(first, last - first + 1);
        if (line.front() != '#') return line;
    }
    throw std::runtime_error("Unexpected end of classification input file.");
}

static int readInteger(std::ifstream& input, const std::string& name) {
    const std::string line = readInputLine(input);
    std::istringstream stream(line);
    int value;
    std::string extra;
    if (!(stream >> value) || (stream >> extra)) {
        throw std::runtime_error("Invalid " + name + ": " + line);
    }
    return value;
}

int main(int argc, char* argv[]) {
    try {
        if (argc > 2) {
            throw std::runtime_error(
                "Usage: ml_simulation_classification [classify_simulation_input.txt]");
        }

        const fs::path inputFile =
            (argc == 2) ? fs::path(argv[1]) :
            fs::path("../../../examples/ml_classify_simulation/classify_simulation_input.txt");
        std::ifstream input(inputFile);
        if (!input) {
            throw std::runtime_error("Cannot open input file: " + inputFile.string());
        }

        const fs::path modelPath = readInputLine(input);
        const fs::path simulationDirectory = readInputLine(input);
        const int downsampleFactor = readInteger(input, "downsample factor");
        const int includeMoments = readInteger(input, "include_Moments");

        if (downsampleFactor < 1) {
            throw std::runtime_error("Downsample factor must be at least 1.");
        }
        if (includeMoments < 0 || includeMoments > 2) {
            throw std::runtime_error("include_Moments must be 0, 1, or 2.");
        }

        const fs::path dataDirectory = simulationDirectory / "data";
        const fs::path plicDirectory = simulationDirectory / "plic";
        const fs::path outputDirectory = ".";//simulationDirectory / "classify_simulation_output";

        if (!fs::is_regular_file(modelPath)) {
            throw std::runtime_error("Model file not found: " + modelPath.string());
        }
        if (!fs::is_directory(dataDirectory)) {
            throw std::runtime_error("Data directory not found: " + dataDirectory.string());
        }
        if (!fs::is_directory(plicDirectory)) {
            throw std::runtime_error("PLIC directory not found: " + plicDirectory.string());
        }

        // Standard classifier parameters, except include_Moments.
        IRL::MLClassifier ml(5, 1e-12f, 48, 0.0f, includeMoments);
        ml.loadModel(modelPath.string());

        std::cout << "Model: " << modelPath << '\n'
                  << "Simulation: " << simulationDirectory << '\n'
                  << "Downsample factor: " << downsampleFactor << '\n'
                  << "include_Moments: " << includeMoments << '\n'
                  << "Output: " << outputDirectory << '\n';

        // Classify all consecutive timesteps and write classified VTK files.
        IRL::classify_simulation(
            ml,
            dataDirectory.string(),
            plicDirectory.string(),
            outputDirectory.string(),
            nullptr,
            downsampleFactor,
            0.0);

        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}