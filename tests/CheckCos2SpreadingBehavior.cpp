#include <gtest/gtest.h>
#include "FreeSurfaceHydrodynamics/LinearIncidentWave.hpp"
#include <iostream>
#include <random>

double computeStdDev(const std::vector<double> &data, bool isSample = true)
{
    size_t n = data.size();
    if (n == 0 || (isSample && n < 2))
    {
        throw std::invalid_argument("Not enough data points to compute standard deviation.");
    }

    // 1. Calculate the mean
    double sum = std::accumulate(data.begin(), data.end(), 0.0);
    double mean = sum / n;

    // 2. Calculate the sum of squared differences from the mean
    double sq_diff_sum = 0.0;
    for (double val : data)
    {
        double diff = val - mean;
        sq_diff_sum += diff * diff;
    }

    // 3. Divide by N (population) or N - 1 (sample) and take the square root
    double variance = sq_diff_sum / (isSample ? (n - 1) : n);
    return std::sqrt(variance);
}

double computeMean(const std::vector<double> &data)
{
    size_t n = data.size();
    if (n == 0)
    {
        throw std::invalid_argument("Not enough data points to compute mean.");
    }

    double sum = std::accumulate(data.begin(), data.end(), 0.0);
    double mean = sum / n;
    return mean;
}

TEST(CheckCos2SpreadingBehaviors, CheckResultingHs)
{

    std::random_device rd;
    std::mt19937 gen(rd());

    std::uniform_real_distribution<double> ddist(.1, 4);
    double beta = 0;
    double phase = 0;
    double spreading_factor = 50.0;
    std::uniform_int_distribution<int> dist(10, 100);

    LinearIncidentWave Inc;
    double A = 1.5;
    double T = 10.0;
    int n_phases;
    int n_sectors;

    n_phases = 200;                                                                                         // dist(gen);
    n_sectors = 26;                                                                                         // dist(gen);
    Inc.SetToPiersonMoskowitzSpectrumWithCos2Spreading(2 * A, beta, n_phases, spreading_factor, n_sectors); // Hs, wave_direction, number of phases, spreading angle, number of sectors
    // Inc.SetToPiersonMoskowitzSpectrum(2 * A, beta, n_phases); // Hs, wave_direction, number of phases
    // Inc.SetToBretschneiderSpectrumWithCos2Spreading(2 * A, T, beta, n_phases, spreading_factor, n_sectors); // Hs, wave_direction, number of phases, spreading angle, number of sectors
    // Inc.SetToBretschneiderSpectrum(2 * A, T, beta, n_phases);  // Hs, Tp, wave_direction, number of phases

    std::vector<double> Hs;
    double x = 0.0;
    double y = 0.0;
    double dt = .2;
    double tf = 100 * T;
    int k_length = tf / dt;
    int n_windows_max = 100;
    double t = 0;
    int n = 0;
    double mean_Hs = 0;
    double tol = 0.02 * 2 * A; // Tolerance is within 2% of requested significant wave-height
    while ((n < n_windows_max) && ((mean_Hs < 2 * A - tol) || (mean_Hs > 2 * A + tol)))
    {
        std::vector<double> eta_timehistory;
        for (int k = 0; k < k_length; k++)
        {
            double eta = Inc.eta(x, y, t);
            eta_timehistory.push_back(eta);
            t += dt;
        }
        Hs.push_back(4 * computeStdDev(eta_timehistory, true));
        eta_timehistory.clear();
        mean_Hs = computeMean(Hs);
        std::cout << "[STATUS]   " << n << ":  mean Hs = " << mean_Hs << std::endl;
        n++;
    }
    EXPECT_NEAR(mean_Hs, 2 * A, tol);
}