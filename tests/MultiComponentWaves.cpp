#include <gtest/gtest.h>
#include "FreeSurfaceHydrodynamics/LinearIncidentWave.hpp"
#include <cmath>
#include <random>

// Builds a wave-field with several components of different types and headings.
static void AddMixedComponents(LinearIncidentWave &Inc)
{
  Inc.SetToMonoChromatic(1.0, 8.0, 0.3, 0.0);
  Inc.SetToMonoChromatic(0.5, 5.0, 1.1, 1.0);
  Inc.SetToBretschneiderSpectrum(1.5, 9.0, 2.0, 50);
  Inc.SetToPiersonMoskowitzSpectrumWithCos2Spreading(1.0, -0.5, 40, 4, 6);
}

// etadot (total and per component) must equal the time derivative of eta.
// Guards against etadot(n) ignoring n, and etadot() being scaled by the number of components.
TEST(MultiComponent, EtadotMatchesTimeDerivativeOfEta)
{
  std::mt19937 gen(12345);
  std::uniform_real_distribution<double> space_dist(-200, 200);
  std::uniform_real_distribution<double> time_dist(-50, 50);

  for (double depth : {-1.0, 20.0, 100.0})
  {
    for (CoordSysType cs : {CoordSysType::ENU, CoordSysType::NED})
    {
      LinearIncidentWave Inc(42);
      Inc.SetDepth(depth);
      AddMixedComponents(Inc);
      Inc.SetCoordSysType(cs);
      ASSERT_GT(Inc.NumWaveComponents, 1);

      const double h = 1e-5;
      for (int trial = 0; trial < 20; trial++)
      {
        double x = space_dist(gen), y = space_dist(gen), t = time_dist(gen);

        double numeric_total = (Inc.eta(x, y, t + h) - Inc.eta(x, y, t - h)) / (2 * h);
        EXPECT_NEAR(Inc.etadot(x, y, t), numeric_total, 1e-5 * (1.0 + std::fabs(numeric_total)));

        double sum_of_components = 0.0;
        for (int n = 0; n < Inc.NumWaveComponents; n++)
        {
          double numeric_n = (Inc.eta(x, y, t + h, n) - Inc.eta(x, y, t - h, n)) / (2 * h);
          double etadot_n = Inc.etadot(x, y, t, n);
          EXPECT_NEAR(etadot_n, numeric_n, 1e-5 * (1.0 + std::fabs(numeric_n))) << "component " << n;
          sum_of_components += etadot_n;
        }
        EXPECT_NEAR(sum_of_components, Inc.etadot(x, y, t), 1e-9);
      }
    }
  }
}

// Out-of-range component indices return zero.
TEST(MultiComponent, InvalidComponentIndexReturnsZero)
{
  LinearIncidentWave Inc(7);
  AddMixedComponents(Inc);
  double vx, vy, vz, deta_dx, deta_dy, u, v;
  for (int n : {-1, Inc.NumWaveComponents, Inc.NumWaveComponents + 10})
  {
    EXPECT_EQ(Inc.etadot(1.0, 2.0, 3.0, n), 0.0);
    EXPECT_EQ(Inc.eta(1.0, 2.0, 3.0, &deta_dx, &deta_dy, &u, &v, n), 0.0);
    EXPECT_EQ(deta_dx, 0.0);
    EXPECT_EQ(u, 0.0);
    Inc.vel(1.0, 2.0, -3.0, 3.0, &vx, &vy, &vz, n);
    EXPECT_EQ(vx, 0.0);
    EXPECT_EQ(vz, 0.0);
  }
}

// The summed eta() outputs (slopes and surface velocities) equal the sum over components.
TEST(MultiComponent, SummedOutputsEqualSumOfComponents)
{
  LinearIncidentWave Inc(3);
  Inc.SetDepth(30.0);
  AddMixedComponents(Inc);

  double x = 12.0, y = -7.0, t = 4.2;
  double deta_dx, deta_dy, u, v;
  double eta_total = Inc.eta(x, y, t, &deta_dx, &deta_dy, &u, &v);

  double s_eta = 0, s_dx = 0, s_dy = 0, s_u = 0, s_v = 0;
  for (int n = 0; n < Inc.NumWaveComponents; n++)
  {
    double dx, dy, un, vn;
    s_eta += Inc.eta(x, y, t, &dx, &dy, &un, &vn, n);
    s_dx += dx;
    s_dy += dy;
    s_u += un;
    s_v += vn;
  }
  EXPECT_NEAR(eta_total, s_eta, 1e-10);
  EXPECT_NEAR(deta_dx, s_dx, 1e-10);
  EXPECT_NEAR(deta_dy, s_dy, 1e-10);
  EXPECT_NEAR(u, s_u, 1e-10);
  EXPECT_NEAR(v, s_v, 1e-10);
}

// SetDepth may be called before or after the wave components are added.
TEST(MultiComponent, SetDepthOrderDoesNotMatter)
{
  LinearIncidentWave before(99), after(99);
  before.SetDepth(10.0);
  AddMixedComponents(before);
  AddMixedComponents(after);
  after.SetDepth(10.0);

  ASSERT_EQ(before.NumWaveComponents, after.NumWaveComponents);
  for (int n = 0; n < before.NumWaveComponents; n++)
    for (int i = 0; i < before.m_k[n].size(); i++)
      EXPECT_NEAR(before.m_k[n](i), after.m_k[n](i), 1e-12);

  double vx1, vy1, vz1, vx2, vy2, vz2;
  before.vel(5.0, 3.0, -2.0, 1.5, &vx1, &vy1, &vz1);
  after.vel(5.0, 3.0, -2.0, 1.5, &vx2, &vy2, &vz2);
  EXPECT_NEAR(vx1, vx2, 1e-10);
  EXPECT_NEAR(vy1, vy2, 1e-10);
  EXPECT_NEAR(vz1, vz2, 1e-10);

  // Switching back to infinite depth restores the deep-water dispersion relation.
  after.SetDepth(-1.0);
  for (int n = 0; n < after.NumWaveComponents; n++)
    for (int i = 0; i < after.m_k[n].size(); i++)
    {
      double w = after.m_omega[n](i);
      EXPECT_NEAR(after.m_k[n](i), w * w / after.m_grav, 1e-12);
    }
}

// Each instance owns its random generator.
TEST(MultiComponent, RandomPhasesArePerInstance)
{
  // Same seed -> identical phases, regardless of what other instances do in between.
  LinearIncidentWave a(2024);
  LinearIncidentWave other(1);
  other.SetToPiersonMoskowitzSpectrum(2.0, 0.0, 100);
  LinearIncidentWave b(2024);
  a.SetToPiersonMoskowitzSpectrum(2.0, 0.0, 100);
  other.SetToPiersonMoskowitzSpectrum(2.0, 0.0, 100);
  b.SetToPiersonMoskowitzSpectrum(2.0, 0.0, 100);
  EXPECT_TRUE(a.m_phases[0].isApprox(b.m_phases[0]));
  EXPECT_TRUE(a.m_omega[0].isApprox(b.m_omega[0]));

  // Default-constructed instances created back to back must not share phases.
  LinearIncidentWave c, d;
  c.SetToPiersonMoskowitzSpectrum(2.0, 0.0, 100);
  d.SetToPiersonMoskowitzSpectrum(2.0, 0.0, 100);
  EXPECT_FALSE(c.m_phases[0].isApprox(d.m_phases[0]));

  // Phases are in [0, 2*pi) and frequency jitter stays within +/- 25% of the bin spacing.
  double d_omega = MAX_FREQ * 2 * M_PI / 100;
  for (int i = 0; i < 100; i++)
  {
    EXPECT_GE(a.m_phases[0](i), 0.0);
    EXPECT_LT(a.m_phases[0](i), 2 * M_PI);
    EXPECT_LE(std::fabs(a.m_omega[0](i) - d_omega * (i + 1)), 0.25 * d_omega + 1e-12);
  }
}
