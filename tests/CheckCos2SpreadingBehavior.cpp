#include <gtest/gtest.h>
#include "FreeSurfaceHydrodynamics/LinearIncidentWave.hpp"
#include <iostream>
#include <random>


double computeStdDev(const std::vector<double>& data, bool isSample = true) {
    size_t n = data.size();
    if (n == 0 || (isSample && n < 2)) {
        throw std::invalid_argument("Not enough data points to compute standard deviation.");
    }

    // 1. Calculate the mean
    double sum = std::accumulate(data.begin(), data.end(), 0.0);
    double mean = sum / n;

    // 2. Calculate the sum of squared differences from the mean
    double sq_diff_sum = 0.0;
    for (double val : data) {
        double diff = val - mean;
        sq_diff_sum += diff * diff;
    }

    // 3. Divide by N (population) or N - 1 (sample) and take the square root
    double variance = sq_diff_sum / (isSample ? (n - 1) : n);
    return std::sqrt(variance);
}

TEST(CheckCos2SpreadingBehaviors, CheckResultingEnergy)
{

  std::random_device rd;
  std::mt19937 gen(rd());

  std::uniform_real_distribution<double> ddist(.1, 4);
  double beta = 0;
  double phase = 0;
  double spreading_factor = 30.0;
  std::uniform_int_distribution<int> dist(10, 100);

    LinearIncidentWave Inc;
    double A = 1.0;
    double T = 12.0;
    int n_phases;
    int n_sectors;
    int ExpectedWaveComponents = 0;

    n_phases = 200;  // dist(gen);
    n_sectors = 21;  // dist(gen);
    //Inc.SetToPiersonMoskowitzSpectrumWithCos2Spreading(2 * A, beta, n_phases, spreading_factor, n_sectors); // Hs, wave_direction, number of phases, spreading angle, number of sectors
    //Inc.SetToPiersonMoskowitzSpectrum(2 * A, beta, n_phases); // Hs, wave_direction, number of phases
    Inc.SetToBretschneiderSpectrumWithCos2Spreading(2 * A, T, beta, n_phases, spreading_factor, n_sectors); // Hs, wave_direction, number of phases, spreading angle, number of sectors
    //Inc.SetToBretschneiderSpectrum(2 * A, T, beta, n_phases);  // Hs, Tp, wave_direction, number of phases
    ExpectedWaveComponents += n_sectors - 1;

    double x = 0.0;
    double y = 0.0;
    double dt = .1;
    double tf = 6000.0;
    std::vector<double> eta_timehistory; 
    for(double t = 0; t < tf; t+=dt)
    {
      double eta = Inc.eta(x, y, t);
      eta_timehistory.push_back(eta);
    }

    std::cout << "4*std_dev(eta_timehistory) = " << 4*computeStdDev(eta_timehistory,true) << std::endl;


}
