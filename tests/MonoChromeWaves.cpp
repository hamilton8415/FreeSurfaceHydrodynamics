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
double confirm_u_ENU(double A, double w, double k, double phi, double beta, double g, double x, double y, double t)
{
  double xx = x * cos(beta) + y * sin(beta);
  return (g * k * A / w) * cos(k * xx - w * t + phi) * cos(beta);
}

// compute surface velocity for one single-frequency wave.
double confirm_v_ENU(double A, double w, double k, double phi, double beta, double g, double x, double y, double t)
{
  double xx = x * cos(beta) + y * sin(beta);
  return (g * k * A / w) * cos(k * xx - w * t + phi) * sin(beta);
}

TEST(MonoChrome, CheckElevations)
{
  std::random_device rd;
  std::mt19937 gen(rd());

  LinearIncidentWave Inc_Cart;
  LinearIncidentWave Inc_Met;

  double A = 1.1;
  double T = 11.1;
  double phase = 33 * M_PI / 180.0;
  double beta_Cart = 22 * M_PI / 180.0;
  double beta_Met = 3*M_PI/2 - beta_Cart;
  while(beta_Met < 0)
    beta_Met += 2*M_PI;
  std::cout << "beta_Cart = " << beta_Cart*180/M_PI << "   beta_Met = " << beta_Met*180/M_PI << std::endl;

  Inc_Met.SetWaveDirConvention(WaveDirectionConvention::Meteorological);

  Inc_Cart.SetToMonoChromatic(A, T, phase, beta_Cart);
  Inc_Met.SetToMonoChromatic(A, T, phase, beta_Met);
  double w = 2.0 * M_PI / T;
  double k = Inc_Cart.m_k[0](0);
  std::uniform_real_distribution<double> dist(-100, 100);
  for (int i = 0; i < 10; i++)
  {
    double x = dist(gen);
    double y = dist(gen);
    double t = dist(gen);
    Inc_Cart.SetCoordSysType(CoordSysType::ENU);
    Inc_Met.SetCoordSysType(CoordSysType::ENU);
    double eta_Cart_ENU = Inc_Cart.eta(x,y,t);
    double eta_Met_ENU = Inc_Met.eta(x, y, t);
    double eta0_ENU = confirm_eta_ENU(A, w, k, phase, beta_Cart, x, y, t);
    Inc_Cart.SetCoordSysType(CoordSysType::NED);
    Inc_Met.SetCoordSysType(CoordSysType::NED);
    double eta_Cart_NED = Inc_Cart.eta(y, x, t);
    double eta_Met_NED = Inc_Met.eta(y, x, t);
    //std::cout << eta_Cart_ENU << "  " << "  " << eta_Met_ENU << "  eta0 = " << eta0_ENU << std::endl;
    //std::cout << eta_Cart_NED << "  " << "  " << eta_Met_NED << std::endl;
    EXPECT_NEAR(eta_Cart_ENU, eta0_ENU,1e-12);
    EXPECT_NEAR(eta_Met_NED, -eta0_ENU,1e-12);
    EXPECT_NEAR(eta_Cart_ENU, eta_Met_ENU,1e-12);
    EXPECT_NEAR(eta_Cart_NED, eta_Met_NED,1e-12);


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
    double u0_ENU = confirm_u_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, t);
    double v0_ENU = confirm_v_ENU(A, w, k, phase, beta_Cart, Inc_Cart.m_grav, x, y, t);
    //std::cout << eta_Cart_ENU << "  " << "  " << eta_Met_ENU << "  eta0 = " << eta0_ENU << std::endl;
    //std::cout << deta_dx_Cart_ENU << "  " << "  " << deta_dx_Met_ENU << "  deta0_dx_ENU = " << deta0_dx_ENU << std::endl;
    //std::cout << deta_dy_Cart_ENU << "  " << "  " << deta_dy_Met_ENU << "  deta0_dy_ENU = " << deta0_dy_ENU << std::endl;
    //std::cout << u_Cart_ENU << "  " << "  " << u_Met_ENU << "  u0_dx_ENU = " << u0_ENU << std::endl;
    //std::cout << v_Cart_ENU << "  " << "  " << v_Met_ENU << "  v0_dy_ENU = " << v0_ENU << std::endl;
 
    EXPECT_NEAR(eta_Cart_ENU, eta0_ENU,1e-12);
    EXPECT_NEAR(deta_dx_Cart_ENU, deta0_dx_ENU,1e-12);
    EXPECT_NEAR(deta_dy_Met_ENU, deta0_dy_ENU,1e-12);
    EXPECT_NEAR(u_Cart_ENU, u0_ENU,1e-12);
    EXPECT_NEAR(u_Met_ENU, u0_ENU,1e-12);
    EXPECT_NEAR(v_Cart_ENU, v0_ENU,1e-12);
    EXPECT_NEAR(v_Met_ENU, v0_ENU,1e-12);
    EXPECT_NEAR(eta_Cart_ENU, eta_Met_ENU,1e-12);
    EXPECT_NEAR(deta_dx_Cart_ENU, deta_dx_Met_ENU,1e-12);
    EXPECT_NEAR(deta_dy_Cart_ENU, deta_dy_Met_ENU,1e-12);
    EXPECT_NEAR(u_Cart_ENU, u_Met_ENU,1e-12);
    EXPECT_NEAR(v_Cart_ENU, v_Met_ENU,1e-12);

    Inc_Cart.SetCoordSysType(CoordSysType::NED);
    Inc_Met.SetCoordSysType(CoordSysType::NED);
    double deta_dx_Cart_NED, deta_dy_Cart_NED;
    double deta_dx_Met_NED, deta_dy_Met_NED;
    double u_Cart_NED, v_Cart_NED;
    double u_Met_NED, v_Met_NED;
    eta_Cart_NED = Inc_Cart.eta(y, x, t, &deta_dx_Cart_NED, &deta_dy_Cart_NED, &u_Cart_NED, &v_Cart_NED);
    eta_Met_NED = Inc_Met.eta(y, x, t, &deta_dx_Met_NED, &deta_dy_Met_NED, &u_Met_NED, &v_Met_NED);
    EXPECT_NEAR(eta_Cart_ENU, -eta_Cart_NED,1e-12);
    EXPECT_NEAR(deta_dx_Cart_ENU, -deta_dy_Cart_NED,1e-12);
    EXPECT_NEAR(deta_dy_Cart_ENU, -deta_dx_Cart_NED,1e-12);
    EXPECT_NEAR(u_Cart_ENU, v_Cart_NED,1e-12);
    EXPECT_NEAR(v_Cart_ENU, u_Cart_NED,1e-12);
    EXPECT_NEAR(eta_Met_ENU, -eta_Met_NED,1e-12);
    EXPECT_NEAR(deta_dx_Met_ENU, -deta_dy_Met_NED,1e-12);
    EXPECT_NEAR(deta_dy_Met_ENU, -deta_dx_Met_NED,1e-12);
    EXPECT_NEAR(u_Met_ENU, v_Met_NED,1e-12);
    EXPECT_NEAR(v_Met_ENU, u_Met_NED,1e-12);

  }
}
