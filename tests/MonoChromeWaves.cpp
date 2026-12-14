#include <gtest/gtest.h>
#include "FreeSurfaceHydrodynamics/LinearIncidentWave.hpp"
#include <iostream>
#include <random>

// compute wave elevation for one single-frequency wave.
double confirm_eta_ENU(double A, double w, double k, double phi, double beta, double x, double y, double t)
{
  double xx = x * cos(beta) + y * sin(beta);
  return A * cos(k * xx - w * t + phi);
}

// compute wave elevation slope for one single-frequency wave.
double confirm_deta_dx_ENU(double A, double w, double k, double phi, double beta, double x, double y, double t)
{
  double xx = x * cos(beta) + y * sin(beta);
  return -A * k * sin(k * xx - w * t + phi) * cos(beta);
}

// compute wave elevation slope for one single-frequency wave.
double confirm_deta_dy_ENU(double A, double w, double k, double phi, double beta, double x, double y, double t)
{
  double xx = x * cos(beta) + y * sin(beta);
  return -A * k * sin(k * xx - w * t + phi) * sin(beta);
}

// compute surface velocity for one single-frequency wave.
double confirm_u_ENU(double A, double w, double k, double phi, double beta, double g, double x, double y, double z, double t, double depth)
{
  double xx = x * cos(beta) + y * sin(beta);
  double u;
  if (depth <= 0)
    u = (g * k * A / w) * exp(k * z) * cos(k * xx - w * t + phi) * cos(beta);
  else
    u = (g * k * A / w) * (cosh(k * (z + depth)) / cosh(k * depth)) * cos(k * xx - w * t + phi) * cos(beta);
  return u;
}

// compute surface velocity for one single-frequency wave.
double confirm_v_ENU(double A, double w, double k, double phi, double beta, double g, double x, double y, double z, double t, double depth)
{
  double xx = x * cos(beta) + y * sin(beta);
  double v;
  if (depth <= 0)
    v = (g * k * A / w) * exp(k * z) * cos(k * xx - w * t + phi) * sin(beta);
  else
    v = (g * k * A / w) * (cosh(k * (z + depth)) / cosh(k * depth)) * cos(k * xx - w * t + phi) * sin(beta);
  return v;
}

// compute surface velocity for one single-frequency wave.
double confirm_w_ENU(double A, double w, double k, double phi, double beta, double g, double x, double y, double z, double t, double depth)
{
  double xx = x * cos(beta) + y * sin(beta);
  double vel_z;
  if (depth <= 0)
    vel_z = (g * k * A / w) * exp(k * z) * sin(k * xx - w * t + phi);
  else
    vel_z = (g * k * A / w) * (sinh(k * (z + depth)) / cosh(k * depth)) * sin(k * xx - w * t + phi);
  return vel_z;
}

TEST(MonoChrome, CheckElevations)
{
  std::mt19937 gen(42); // Use specific seed so the tests run the same each time.

  std::uniform_real_distribution<double> Amp_dist(0.0, 10.0);
  std::uniform_real_distribution<double> Period_dist(2.0, 20.0);
  std::uniform_real_distribution<double> Angle_dist(0.0, 360.0);

  for (double depth = -25.0; depth <= 200; depth += 25.0) // <=0 is infinite depth
  {
    // std::cout << "Depth = " << depth << std::endl;
    for (int m = 0; m < 10; m++) // Perform tests on ten random wave amplitudes.
    {
      double A = Amp_dist(gen);
      double T = Period_dist(gen);
      double phase = Angle_dist(gen) * M_PI / 180.0;

      double beta_Cart = Angle_dist(gen) * M_PI / 180.0;
      double beta_Met = 3 * M_PI / 2 - beta_Cart;
      while (beta_Met < 0)
        beta_Met += 2 * M_PI;

      LinearIncidentWave Inc_Cart;
      LinearIncidentWave Inc_Met;

      Inc_Cart.SetDepth(depth);
      Inc_Met.SetDepth(depth);

      Inc_Met.SetWaveDirConvention(WaveDirectionConvention::Meteorological);

      Inc_Cart.SetToMonoChromatic(A, T, phase, beta_Cart);
      Inc_Met.SetToMonoChromatic(A, T, phase, beta_Met);
      double w = 2.0 * M_PI / T;
      double k = Inc_Cart.m_k[0](0);
      std::uniform_real_distribution<double> space_dist(-300, 300);
      std::uniform_real_distribution<double> time_dist(-100, 100);
      for (int i = 0; i < 100; i++)
      {
        double x = space_dist(gen);
        double y = space_dist(gen);
        double t = time_dist(gen);
        // std::cout << x << "  " << y << "  " << t << std::endl;
        Inc_Cart.SetCoordSysType(CoordSysType::ENU);
        Inc_Met.SetCoordSysType(CoordSysType::ENU);
        double eta_Cart_ENU = Inc_Cart.eta(x, y, t);
        double eta_Met_ENU = Inc_Met.eta(x, y, t);
        double eta0_ENU = confirm_eta_ENU(A, w, k, phase, beta_Cart, x, y, t);
        Inc_Cart.SetCoordSysType(CoordSysType::NED);
        Inc_Met.SetCoordSysType(CoordSysType::NED);
        double eta_Cart_NED = Inc_Cart.eta(y, x, t);
        double eta_Met_NED = Inc_Met.eta(y, x, t);
        EXPECT_NEAR(eta_Cart_ENU, eta0_ENU, 1e-10);
        EXPECT_NEAR(eta_Met_NED, -eta0_ENU, 1e-10);
        EXPECT_NEAR(eta_Cart_ENU, eta_Met_ENU, 1e-10);
        EXPECT_NEAR(eta_Cart_NED, eta_Met_NED, 1e-10);

        double deta_dx_Cart_ENU, deta_dy_Cart_ENU;
        double deta_dx_Met_ENU, deta_dy_Met_ENU;
        double u_Cart_ENU, v_Cart_ENU;
        double u_Met_ENU, v_Met_ENU;
        Inc_Cart.SetCoordSysType(CoordSysType::ENU);
        Inc_Met.SetCoordSysType(CoordSysType::ENU);
        eta_Cart_ENU = Inc_Cart.eta(x, y, t, &deta_dx_Cart_ENU, &deta_dy_Cart_ENU, &u_Cart_ENU, &v_Cart_ENU);
        eta_Met_ENU = Inc_Met.eta(x, y, t, &deta_dx_Met_ENU, &deta_dy_Met_ENU, &u_Met_ENU, &v_Met_ENU);
        eta0_ENU = confirm_eta_ENU(A, w, k, phase, beta_Cart, x, y, t);
        double deta0_dx_ENU = confirm_deta_dx_ENU(A, w, k, phase, beta_Cart, x, y, t);
        double deta0_dy_ENU = confirm_deta_dy_ENU(A, w, k, phase, beta_Cart, x, y, t);
        double u0_ENU = confirm_u_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, 0.0, t, 0);
        double v0_ENU = confirm_v_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, 0.0, t, 0);

        EXPECT_NEAR(eta_Cart_ENU, eta0_ENU, 1e-10);
        EXPECT_NEAR(deta_dx_Cart_ENU, deta0_dx_ENU, 1e-10);
        EXPECT_NEAR(deta_dy_Met_ENU, deta0_dy_ENU, 1e-10);
        EXPECT_NEAR(u_Cart_ENU, u0_ENU, 1e-10);
        EXPECT_NEAR(u_Met_ENU, u0_ENU, 1e-10);
        EXPECT_NEAR(v_Cart_ENU, v0_ENU, 1e-10);
        EXPECT_NEAR(v_Met_ENU, v0_ENU, 1e-10);

        EXPECT_NEAR(eta_Cart_ENU, eta_Met_ENU, 1e-10);
        EXPECT_NEAR(deta_dx_Cart_ENU, deta_dx_Met_ENU, 1e-10);
        EXPECT_NEAR(deta_dy_Cart_ENU, deta_dy_Met_ENU, 1e-10);
        EXPECT_NEAR(u_Cart_ENU, u_Met_ENU, 1e-10);
        EXPECT_NEAR(v_Cart_ENU, v_Met_ENU, 1e-10);

        Inc_Cart.SetCoordSysType(CoordSysType::NED);
        Inc_Met.SetCoordSysType(CoordSysType::NED);
        double deta_dx_Cart_NED, deta_dy_Cart_NED;
        double deta_dx_Met_NED, deta_dy_Met_NED;
        double u_Cart_NED, v_Cart_NED;
        double u_Met_NED, v_Met_NED;
        eta_Cart_NED = Inc_Cart.eta(y, x, t, &deta_dx_Cart_NED, &deta_dy_Cart_NED, &u_Cart_NED, &v_Cart_NED);
        eta_Met_NED = Inc_Met.eta(y, x, t, &deta_dx_Met_NED, &deta_dy_Met_NED, &u_Met_NED, &v_Met_NED);
        EXPECT_NEAR(eta_Cart_ENU, -eta_Cart_NED, 1e-10);
        EXPECT_NEAR(deta_dx_Cart_ENU, -deta_dy_Cart_NED, 1e-10);
        EXPECT_NEAR(deta_dy_Cart_ENU, -deta_dx_Cart_NED, 1e-10);
        EXPECT_NEAR(u_Cart_ENU, v_Cart_NED, 1e-10);
        EXPECT_NEAR(v_Cart_ENU, u_Cart_NED, 1e-10);
        EXPECT_NEAR(eta_Met_ENU, -eta_Met_NED, 1e-10);
        EXPECT_NEAR(deta_dx_Met_ENU, -deta_dy_Met_NED, 1e-10);
        EXPECT_NEAR(deta_dy_Met_ENU, -deta_dx_Met_NED, 1e-10);
        EXPECT_NEAR(u_Met_ENU, v_Met_NED, 1e-10);
        EXPECT_NEAR(v_Met_ENU, u_Met_NED, 1e-10);

        //  Test Surface Velocities
        double vel_x_Cart_ENU, vel_y_Cart_ENU, vel_z_Cart_ENU;
        double vel_x_Met_ENU, vel_y_Met_ENU, vel_z_Met_ENU;
        Inc_Cart.SetCoordSysType(CoordSysType::ENU);
        Inc_Met.SetCoordSysType(CoordSysType::ENU);
        double etadot_Cart_ENU = Inc_Cart.etadot(x, y, t);
        double etadot_Met_ENU = Inc_Met.etadot(x, y, t);
        Inc_Cart.vel(x, y, 0, t, &vel_x_Cart_ENU, &vel_y_Cart_ENU, &vel_z_Cart_ENU);
        Inc_Met.vel(x, y, 0, t, &vel_x_Met_ENU, &vel_y_Met_ENU, &vel_z_Met_ENU);
        eta_Cart_ENU = Inc_Cart.eta(x, y, t, &deta_dx_Cart_ENU, &deta_dy_Cart_ENU, &u_Cart_ENU, &v_Cart_ENU);
        eta_Met_ENU = Inc_Met.eta(x, y, t, &deta_dx_Met_ENU, &deta_dy_Met_ENU, &u_Met_ENU, &v_Met_ENU);
        u0_ENU = confirm_u_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, 0.0, t, depth);
        v0_ENU = confirm_v_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, 0.0, t, depth);
        double w0_ENU = confirm_w_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, 0.0, t, depth);
        // std::cout << "u_Cart_ENU  " << u_Cart_ENU << "  " << u_Met_ENU << "  " << vel_x_Cart_ENU << "  " << vel_x_Met_ENU << "  " << u0_ENU << std::endl;
        // std::cout << "v_Cart_ENU  " << v_Cart_ENU << "  " << v_Met_ENU << "  " << vel_y_Cart_ENU << "  " << vel_y_Met_ENU << "  " << v0_ENU << std::endl;
        // std::cout << "w_Cart_ENU  " << etadot_Cart_ENU << "  " << etadot_Met_ENU << "  " << vel_z_Cart_ENU << "  " << vel_z_Met_ENU << "  " << w0_ENU << std::endl;
        EXPECT_NEAR(u_Cart_ENU, u0_ENU, 1e-10);
        EXPECT_NEAR(u_Met_ENU, u0_ENU, 1e-10);
        EXPECT_NEAR(vel_x_Cart_ENU, u0_ENU, 1e-10);
        EXPECT_NEAR(vel_x_Met_ENU, u0_ENU, 1e-10);
        EXPECT_NEAR(v_Cart_ENU, v0_ENU, 1e-10);
        EXPECT_NEAR(v_Met_ENU, v0_ENU, 1e-10);
        EXPECT_NEAR(vel_y_Cart_ENU, v0_ENU, 1e-10);
        EXPECT_NEAR(vel_y_Met_ENU, v0_ENU, 1e-10);
        EXPECT_NEAR(etadot_Cart_ENU, w0_ENU, 1e-10);
        EXPECT_NEAR(etadot_Met_ENU, w0_ENU, 1e-10);
        EXPECT_NEAR(vel_z_Cart_ENU, w0_ENU, 1e-10);
        EXPECT_NEAR(vel_z_Met_ENU, w0_ENU, 1e-10);

        double vel_x_Cart_NED, vel_y_Cart_NED, vel_z_Cart_NED;
        double vel_x_Met_NED, vel_y_Met_NED, vel_z_Met_NED;
        Inc_Cart.SetCoordSysType(CoordSysType::NED);
        Inc_Met.SetCoordSysType(CoordSysType::NED);
        double etadot_Cart_NED = Inc_Cart.etadot(y, x, t);
        double etadot_Met_NED = Inc_Met.etadot(y, x, t);
        Inc_Cart.vel(y, x, 0, t, &vel_x_Cart_NED, &vel_y_Cart_NED, &vel_z_Cart_NED);
        Inc_Met.vel(y, x, 0, t, &vel_x_Met_NED, &vel_y_Met_NED, &vel_z_Met_NED);
        eta_Cart_NED = Inc_Cart.eta(y, x, t, &deta_dx_Cart_NED, &deta_dy_Cart_NED, &u_Cart_NED, &v_Cart_NED);
        eta_Met_NED = Inc_Met.eta(y, x, t, &deta_dx_Met_NED, &deta_dy_Met_NED, &u_Met_NED, &v_Met_NED);
        // std::cout << "u_Cart_NED  " << u_Cart_NED << "  " << u_Met_NED << "  " << vel_x_Cart_NED << "  " << vel_x_Met_NED << "  " << vel_y_Cart_ENU << std::endl;
        // std::cout << "v_Cart_NED  " << v_Cart_NED << "  " << v_Met_NED << "  " << vel_y_Cart_NED << "  " << vel_y_Met_NED << "  " << vel_x_Cart_ENU << std::endl;
        // std::cout << "w_Cart_NED  " << etadot_Cart_NED << "  " << etadot_Met_NED << "  " << vel_z_Cart_NED << "  " << vel_z_Met_NED << "  " << -vel_z_Cart_ENU << std::endl;
        EXPECT_NEAR(u_Cart_NED, vel_y_Cart_ENU, 1e-10);
        EXPECT_NEAR(u_Met_NED, vel_y_Cart_ENU, 1e-10);
        EXPECT_NEAR(vel_x_Cart_NED, vel_y_Cart_ENU, 1e-10);
        EXPECT_NEAR(vel_x_Met_NED, vel_y_Cart_ENU, 1e-10);
        EXPECT_NEAR(v_Cart_NED, vel_x_Cart_ENU, 1e-10);
        EXPECT_NEAR(v_Met_NED, vel_x_Cart_ENU, 1e-10);
        EXPECT_NEAR(vel_y_Cart_NED, vel_x_Cart_ENU, 1e-10);
        EXPECT_NEAR(vel_y_Met_NED, vel_x_Cart_ENU, 1e-10);
        EXPECT_NEAR(etadot_Cart_NED, -vel_z_Cart_ENU, 1e-10);
        EXPECT_NEAR(etadot_Met_NED, -vel_z_Cart_ENU, 1e-10);
        EXPECT_NEAR(vel_z_Cart_NED, -vel_z_Cart_ENU, 1e-10);
        EXPECT_NEAR(vel_z_Met_NED, -vel_z_Cart_ENU, 1e-10);

        //  Test Velocities at various depths
        double z_max, dz;
        if (depth <= 0)
        {
          z_max = -100;
          dz = -10;
        }
        else
        {
          z_max = -depth;
          dz = -depth / 10;
        }
        for (double z = 0; z >= z_max; z += dz)
        {
          Inc_Cart.SetCoordSysType(CoordSysType::ENU);
          Inc_Met.SetCoordSysType(CoordSysType::ENU);
          Inc_Cart.vel(x, y, z, t, &vel_x_Cart_ENU, &vel_y_Cart_ENU, &vel_z_Cart_ENU);
          Inc_Met.vel(x, y, z, t, &vel_x_Met_ENU, &vel_y_Met_ENU, &vel_z_Met_ENU);
          u0_ENU = confirm_u_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, z, t, depth);
          v0_ENU = confirm_v_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, z, t, depth);
          w0_ENU = confirm_w_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, z, t, depth);
          // std::cout << "depth = " << depth << "  z = " << z << std::endl;
          // std::cout << "u_Cart_ENU  " << vel_x_Cart_ENU << "  " << vel_x_Met_ENU << "  " << u0_ENU << std::endl;
          // std::cout << "v_Cart_ENU  " << vel_y_Cart_ENU << "  " << vel_y_Met_ENU << "  " << v0_ENU << std::endl;
          // std::cout << "w_Cart_ENU  " << vel_z_Cart_ENU << "  " << vel_z_Met_ENU << "  " << w0_ENU << std::endl;
          EXPECT_NEAR(vel_x_Cart_ENU, u0_ENU, 1e-10);
          EXPECT_NEAR(vel_x_Met_ENU, u0_ENU, 1e-10);
          EXPECT_NEAR(vel_y_Cart_ENU, v0_ENU, 1e-10);
          EXPECT_NEAR(vel_y_Met_ENU, v0_ENU, 1e-10);
          EXPECT_NEAR(vel_z_Cart_ENU, w0_ENU, 1e-10);
          EXPECT_NEAR(vel_z_Met_ENU, w0_ENU, 1e-10);

          Inc_Cart.SetCoordSysType(CoordSysType::NED);
          Inc_Met.SetCoordSysType(CoordSysType::NED);
          Inc_Cart.vel(y, x, -z, t, &vel_x_Cart_NED, &vel_y_Cart_NED, &vel_z_Cart_NED);
          Inc_Met.vel(y, x, -z, t, &vel_x_Met_NED, &vel_y_Met_NED, &vel_z_Met_NED);
          // std::cout << "u_Cart_NED  " << vel_x_Cart_NED << "  " << vel_x_Met_NED << "  " << vel_y_Cart_ENU << std::endl;
          // std::cout << "v_Cart_NED  " << vel_y_Cart_NED << "  " << vel_y_Met_NED << "  " << vel_x_Cart_ENU << std::endl;
          // std::cout << "w_Cart_NED  " << vel_z_Cart_NED << "  " << vel_z_Met_NED << "  " << -vel_z_Cart_ENU << std::endl;
          EXPECT_NEAR(vel_x_Cart_NED, vel_x_Met_NED, 1e-10);
          EXPECT_NEAR(vel_x_Cart_NED, vel_y_Cart_ENU, 1e-10);
          EXPECT_NEAR(vel_y_Cart_NED, vel_y_Met_NED, 1e-10);
          EXPECT_NEAR(vel_y_Cart_NED, vel_x_Cart_ENU, 1e-10);
          EXPECT_NEAR(vel_z_Cart_NED, vel_z_Met_NED, 1e-10);
          EXPECT_NEAR(vel_z_Cart_NED, -vel_z_Cart_ENU, 1e-10);
        }
      }
    }
  }
}
