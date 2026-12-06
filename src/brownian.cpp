#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Path = std::vector<double>;
constexpr int steps = 512;
constexpr double dt = 1.0 / steps;
constexpr std::array<double, 3> hurst{0.2, 0.5, 0.8};

std::ofstream output(const std::string& name) {
    std::ofstream file("output/" + name);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file << std::setprecision(12);
    return file;
}

// Lower triangular factor of the covariance of stationary fBm increments.
std::vector<Path> factor(double h) {
    Path covariance(steps);
    for (int k = 0; k < steps; ++k) {
        covariance[k] = 0.5 * std::pow(dt, 2*h) *
            (std::pow(k+1, 2*h) - 2*std::pow(k, 2*h) + std::pow(std::abs(k-1), 2*h));
    }
    std::vector<Path> lower(steps);
    for (int i = 0; i < steps; ++i) {
        lower[i].resize(i+1);
        for (int j = 0; j <= i; ++j) {
            double residual = covariance[i-j];
            for (int k = 0; k < j; ++k) residual -= lower[i][k]*lower[j][k];
            if (i == j && residual <= 0) throw std::runtime_error("Covariance factorisation failed");
            lower[i][j] = (i == j) ? std::sqrt(residual) : residual/lower[j][j];
        }
    }
    return lower;
}

Path fractional_path(const std::vector<Path>& lower, const Path& noise) {
    Path path(steps+1, 0.0);
    for (int i = 0; i < steps; ++i) {
        double increment = 0;
        for (int j = 0; j <= i; ++j) increment += lower[i][j]*noise[j];
        path[i+1] = path[i]+increment;
    }
    return path;
}

void spatial_path() {
    constexpr int count = 65536;
    constexpr double interval = 1.0/count;
    std::mt19937_64 engine(73);
    std::normal_distribution<double> increment(0.0, std::sqrt(interval));
    std::array<double,3> position{};
    auto file = output("trajectory.csv");
    file << "t,x,y,z\n0,0,0,0\n";
    for (int i = 1; i <= count; ++i) {
        for (double& x : position) x += increment(engine);
        file << i*interval << ',' << position[2] << ',' << position[0] << ',' << position[1] << '\n';
    }
}

void fractional_experiment() {
    constexpr int trials = 1024;
    std::mt19937_64 engine(319);
    std::normal_distribution<double> gaussian;
    std::vector<std::vector<Path>> factors;
    for (double h : hurst) factors.push_back(factor(h));
    std::array<Path,3> sums{}, examples{};
    for (auto& sum : sums) sum.assign(steps+1,0.0);
    Path noise(steps);
    for (int trial = 0; trial < trials; ++trial) {
        for (double& value : noise) value = gaussian(engine);
        for (std::size_t j = 0; j < hurst.size(); ++j) {
            auto path = fractional_path(factors[j],noise);
            if (trial == 0) examples[j] = path;
            for (int i = 0; i <= steps; ++i) sums[j][i] += path[i]*path[i];
        }
    }
    auto example = output("fractional.csv");
    auto moments = output("moments.csv");
    for (auto* f : {&example,&moments}) *f << "t,H0.2,H0.5,H0.8\n";
    for (int i = 0; i <= steps; ++i) {
        example << i*dt; moments << i*dt;
        for (std::size_t j = 0; j < hurst.size(); ++j) {
            example << ',' << examples[j][i]; moments << ',' << sums[j][i]/trials;
        }
        example << '\n'; moments << '\n';
    }
}

int main() try {
    std::filesystem::create_directories("output");
    spatial_path();
    fractional_experiment();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
