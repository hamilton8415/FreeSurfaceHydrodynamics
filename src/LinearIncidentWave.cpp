//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include <Eigen/Dense>
#include <unsupported/Eigen/NonLinearOptimization>
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdlib>

#include <FreeSurfaceHydrodynamics/config.h>
#include <FreeSurfaceHydrodynamics/interp1d.hpp>
#include <FreeSurfaceHydrodynamics/LinearIncidentWave.hpp>

// Define a functor for the system of nonlinear equations
struct DispersionFunctor
{
  // Constructor
  DispersionFunctor(double omega, double depth, double grav) : w(omega), h(depth), g(grav) {};
  // Number of variables and equations (n x n)
  int inputs() const { return 1; }
  int values() const { return 1; }

  // Compute the residual vector fvec given x
  int operator()(const Eigen::VectorXd &x, Eigen::VectorXd &fvec) const
  {
    fvec(0) = x(0) * tanh(x(0) * h) - w * w / g;
    return 0;
  }

private:
  double h;
  double g;
  double w;
};

/// \brief Constructor, defaults to monotchromatic wave and default gravity and density
LinearIncidentWave::LinearIncidentWave() : m_grav(9.81), m_rho(1025), m_depth(-1.0)
{
  // std::srand(time(0)); // TODO:  Objects created within the same second have the same random phase patterns
  SetSeed(0);
}

/// \brief Constructor, sets seed and defaults to monotchromatic wave and default gravity and density
LinearIncidentWave::LinearIncidentWave(unsigned int seed) : m_grav(9.81), m_rho(1025), m_depth(-1.0)
{
  SetSeed(seed);
}

/// \brief Sets seed of this instance's random number generator.
/// A seed of 0 selects a non-deterministic seed from std::random_device.
/// Each LinearIncidentWave owns its own generator, so instances do not affect each other.
void LinearIncidentWave::SetSeed(unsigned int seed)
{
  if (seed == 0)
    m_rng.seed(std::random_device{}());
  else
    m_rng.seed(seed);
}


/// \brief Sets depth, negative values indicate infinite depth
void LinearIncidentWave::SetDepth(double h)
{
  m_depth = h;
  for (int n = 0; n < NumWaveComponents; n++)
    for (int i = 0; i < m_k[n].size(); i++)
      m_k[n](i) = WaveNumber(m_omega[n](i));
}

/// \brief Set output coordinate system type, ENU or NED
void LinearIncidentWave::SetCoordSysType(CoordSysType CS)
{
  m_CoordSys = CS;
}

/// \brief Set Wave Direction Specification Convention
void LinearIncidentWave::SetWaveDirConvention(WaveDirectionConvention Conv)
{
  m_WaveDirConv = Conv;
}

/// \brief Select single frequency wave
void LinearIncidentWave::SetToMonoChromatic(double A, double T, double phase, double beta)
{
  beta = ConvertToCartessianDirection(beta); // Adjust wave-direction depending on selected convention.
  m_SpectrumType.push_back(WaveSpectrumType::MonoChromatic);
  m_Hs.push_back(2 * A);
  m_Tp.push_back(T);
  m_beta.push_back(beta);
  Eigen::VectorXd tmp_array(1); // Create array and push a copy and put a copy in each relevant std::vector
  m_omega.push_back(tmp_array);
  m_k.push_back(tmp_array);
  m_phases.push_back(tmp_array);
  m_Spectrum.push_back(tmp_array);
  m_A.push_back(tmp_array);
  m_phases[NumWaveComponents](0) = phase;
  m_omega[NumWaveComponents](0) = 2 * M_PI / T;
  m_k[NumWaveComponents](0) = WaveNumber(m_omega[NumWaveComponents](0));
  m_A[NumWaveComponents](0) = A;
  NumWaveComponents++; // Adding a wave component
}

/// \brief Select PM-Spectrum (default num of phases)
void LinearIncidentWave::SetToBretschneiderSpectrum(double Hs, double Tp, double beta)
{
  SetToBretschneiderSpectrum(Hs, Tp, beta, DEFAULT_N_PHASES);
}

void LinearIncidentWave::SetToBretschneiderSpectrumWithCos2Spreading(double Hs, double Tp, double beta_0, int spreading_factor, int n_sectors)
{
  SetToBretschneiderSpectrumWithCos2Spreading(Hs, Tp, beta_0, DEFAULT_N_PHASES, spreading_factor, n_sectors);
}

void LinearIncidentWave::SetToBretschneiderSpectrumWithCos2Spreading(double Hs, double Tp, double beta_0, int n_phases, int spreading_factor, int n_sectors)
{
  double d_beta = 2.0 * M_PI / n_sectors;
  for (int n = 1; n < n_sectors; n++) // start with n = 1 b/c the reciprocal heading wave is of identically zero  (cos(pi/2) = 0)
  {
    double beta = beta_0 - (n * d_beta - M_PI);
    double D = std::pow(cos((beta - beta_0) / 2), 2 * spreading_factor) * std::tgamma(1.0 + spreading_factor) / (2 * sqrt(M_PI) * std::tgamma(0.5 + spreading_factor));
    SetToBretschneiderSpectrum(Hs * sqrt(D * d_beta), Tp, beta, n_phases); // Spectrum energy scales as the square of Hs, so sqrt(D*d_beta) introduces a factor of D into the Spectrum
  }
}

/// \brief Select Bretschneider Spectrum (set num of phases)
void LinearIncidentWave::SetToBretschneiderSpectrum(
    double Hs, double Tp, double beta,
    int n_phases)
{
  beta = ConvertToCartessianDirection(beta); // Adjust wave-direction depending on selected convention.
  m_SpectrumType.push_back(WaveSpectrumType::Bretschneider);
  m_Hs.push_back(Hs);
  m_Tp.push_back(Tp);
  m_beta.push_back(beta);
  Eigen::VectorXd tmp_array(n_phases); // Create array and push a copy and put a copy in each relevant std::vector
  m_omega.push_back(tmp_array);
  m_k.push_back(tmp_array);
  m_phases.push_back(tmp_array);
  m_Spectrum.push_back(tmp_array);
  m_A.push_back(tmp_array);

  double wp = 2.0 * M_PI / Tp;
  double d_omega = MAX_FREQ * 2 * M_PI / n_phases;

  for (int i = 0; i < m_k[NumWaveComponents].size(); i++)
  {
    m_omega[NumWaveComponents](i) = d_omega * (i + 1) + d_omega * std::uniform_real_distribution<double>(-0.25, 0.25)(m_rng);
    m_k[NumWaveComponents](i) = WaveNumber(m_omega[NumWaveComponents](i));
    m_Spectrum[NumWaveComponents](i) = 5.0 * Hs * Hs * pow(wp, 4) * exp(-1.25 * pow(wp / m_omega[NumWaveComponents](i), 4)) / (16.0 * pow(m_omega[NumWaveComponents](i), 5));
    if (i == 0)
      m_A[NumWaveComponents](i) = sqrt(2.0 * m_omega[NumWaveComponents](0) * m_Spectrum[NumWaveComponents](i)); // Precompute components once here.
    else
      m_A[NumWaveComponents](i) = sqrt(2.0 * (m_omega[NumWaveComponents](i) - m_omega[NumWaveComponents](i - 1)) * m_Spectrum[NumWaveComponents](i)); // Precompute components once here.
    m_phases[NumWaveComponents](i) = std::uniform_real_distribution<double>(0.0, 2 * M_PI)(m_rng);
  }
  NumWaveComponents++; // Adding a wave component
}

void LinearIncidentWave::SetToPiersonMoskowitzSpectrumWithCos2Spreading(double Hs, double beta_0, int spreading_factor, int n_sectors)
{
  SetToPiersonMoskowitzSpectrumWithCos2Spreading(Hs, beta_0, DEFAULT_N_PHASES, spreading_factor, n_sectors);
}

void LinearIncidentWave::SetToPiersonMoskowitzSpectrumWithCos2Spreading(double Hs, double beta_0, int n_phases, int spreading_factor, int n_sectors)
{
  double d_beta = 2.0 * M_PI / n_sectors;
  for (int n = 1; n < n_sectors; n++) // start with n = 1 b/c the reciprocal heading wave is of identically zero  (cos(pi/2) = 0)
  {
    double beta = beta_0 - (n * d_beta - M_PI);
    double D = std::pow(cos((beta - beta_0) / 2), 2 * spreading_factor) * std::tgamma(1.0 + spreading_factor) / (2 * sqrt(M_PI) * std::tgamma(0.5 + spreading_factor));
    SetToPiersonMoskowitzSpectrum(Hs * sqrt(D * d_beta), beta, n_phases); // Spectrum energy scales as the square of Hs, so sqrt(D*d_beta) introduces a factor of D into the Spectrum
  }
}

/// \brief Select PM-Spectrum (default num of phases)
/// [DEPRECATED - This version including the unused Tp specificatoin may be removed in the future]
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum(double Hs, double UnusedTp, double beta)
{
  SetToPiersonMoskowitzSpectrum(Hs, beta, DEFAULT_N_PHASES);
}

/// \brief Select PM-Spectrum (set num of phases)
/// [DEPRECATED - This version including the unused Tp specificatoin may be removed in the future]
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum(
    double Hs, double UnusedTp, double beta, int n_phases)
{
  SetToPiersonMoskowitzSpectrum(Hs, beta, n_phases);
}

/// \brief Select PM-Spectrum (default num of phases)
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum(double Hs, double beta)
{
  SetToPiersonMoskowitzSpectrum(Hs, beta, DEFAULT_N_PHASES);
}

/// \brief Select PM-Spectrum (set num of phases)
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum(
    double Hs, double beta, int n_phases)
{
  beta = ConvertToCartessianDirection(beta); // Adjust wave-direction depending on selected convention.
  m_SpectrumType.push_back(WaveSpectrumType::PiersonMoskowitz);
  m_Hs.push_back(Hs);
  m_Tp.push_back(2 * M_PI * sqrt(Hs / m_grav) / 0.4019);
  m_beta.push_back(beta);
  Eigen::VectorXd tmp_array(n_phases); // Create array and push a copy and put a copy in each relevant std::vector
  m_omega.push_back(tmp_array);
  m_k.push_back(tmp_array);
  m_phases.push_back(tmp_array);
  m_Spectrum.push_back(tmp_array);
  m_A.push_back(tmp_array);

  double w0 = sqrt(.21 * m_grav / Hs);
  double a = 0.0081;
  // double b = 0.74;
  double b = 0.032 * m_grav * m_grav / (Hs * Hs);

  double d_omega = MAX_FREQ * 2 * M_PI / n_phases;

  for (int i = 0; i < m_k[NumWaveComponents].size(); i++)
  {
    m_omega[NumWaveComponents](i) = d_omega * (i + 1) + d_omega * std::uniform_real_distribution<double>(-0.25, 0.25)(m_rng);
    m_k[NumWaveComponents](i) = WaveNumber(m_omega[NumWaveComponents](i));
    // m_Spectrum[NumWaveComponents](i) = (a * m_grav * m_grav / pow(m_omega[NumWaveComponents](i), 5)) * exp(-b * pow(w0 / m_omega[NumWaveComponents](i), 4));
    m_Spectrum[NumWaveComponents](i) = (a * m_grav * m_grav / pow(m_omega[NumWaveComponents](i), 5)) * exp(-b / pow(m_omega[NumWaveComponents](i), 4));
    if (i == 0)
      m_A[NumWaveComponents](i) = sqrt(2.0 * m_omega[NumWaveComponents](0) * m_Spectrum[NumWaveComponents](i)); // Precompute components once here.
    else
      m_A[NumWaveComponents](i) = sqrt(2.0 * (m_omega[NumWaveComponents](i) - m_omega[NumWaveComponents](i - 1)) * m_Spectrum[NumWaveComponents](i)); // Precompute components once here.
    m_phases[NumWaveComponents](i) = std::uniform_real_distribution<double>(0.0, 2 * M_PI)(m_rng);
  }
  NumWaveComponents++; // Adding a wave component
}

/// \brief Specify Custom Spectrum (default num of phases)
void LinearIncidentWave::SetToCustomSpectrum(std::vector<double> freq, std::vector<double> S, double beta)
{
  SetToCustomSpectrum(freq, S, beta, DEFAULT_N_PHASES);
}

/// \brief Specify Custom Spectrum (set num of phases)
/// freq[Hz], S[m^2/Hz]
void LinearIncidentWave::SetToCustomSpectrum(std::vector<double> freq, std::vector<double> S, double beta, int n_phases)
{
  beta = ConvertToCartessianDirection(beta);       // Adjust wave-direction depending on selected convention.
  simple_interp::Interp1d CustomSpectrum(freq, S); // Subsequent calculations are done in ang freq

  m_SpectrumType.push_back(WaveSpectrumType::Custom);
  m_Hs.push_back(0.0); // Not defined, could be computed from supplied spectrum
  m_Tp.push_back(0.0); // Not defined, could be computed from supplied spectrum
  m_beta.push_back(beta);
  Eigen::VectorXd tmp_array(n_phases); // Create array and push a copy and put a copy in each relevant std::vector
  m_omega.push_back(tmp_array);
  m_k.push_back(tmp_array);
  m_phases.push_back(tmp_array);
  m_Spectrum.push_back(tmp_array);
  m_A.push_back(tmp_array);

  double d_omega = MAX_FREQ * 2 * M_PI / n_phases;
  Eigen::VectorXd f;
  f.resize(n_phases);

  for (int i = 0; i < m_k[NumWaveComponents].size(); i++)
  {
    m_omega[NumWaveComponents](i) = d_omega * (i + 1) + d_omega * std::uniform_real_distribution<double>(-0.25, 0.25)(m_rng);
    f(i) = m_omega[NumWaveComponents](i) / (2 * M_PI);
    m_k[NumWaveComponents](i) = WaveNumber(m_omega[NumWaveComponents](i));
    m_Spectrum[NumWaveComponents](i) = CustomSpectrum(f(i)); // Interpolate from supplied spectrum
    if (i == 0)
      m_A[NumWaveComponents](i) = sqrt(2.0 * f(0) * m_Spectrum[NumWaveComponents](i)); // Precompute components once here.
    else
      m_A[NumWaveComponents](i) = sqrt(2.0 * (f(i) - f(i - 1)) * m_Spectrum[NumWaveComponents](i)); // Precompute components once here.
    m_phases[NumWaveComponents](i) = std::uniform_real_distribution<double>(0.0, 2 * M_PI)(m_rng);
  }
  NumWaveComponents++; // Adding a wave component
}

std::ostream &operator<<(std::ostream &out, const LinearIncidentWave &IncWave)
{
  out << "# IncidentWave consists of " << IncWave.NumWaveComponents << " Components" << std::endl;
  for (int n = 0; n < IncWave.NumWaveComponents; n++)
  {
    switch (IncWave.m_SpectrumType[n])
    {
    case WaveSpectrumType::MonoChromatic:
      out << "# IncidentWave Type = Mono-Chromatic" << std::endl;
      out << "# Amplitude = " << IncWave.m_Hs[n] / 2 << std::endl;
      out << "# Period = " << IncWave.m_Tp[n] << std::endl;
      out << "# Num Phases = " << IncWave.m_Spectrum[n].size() << std::endl;
      out << "# Wave Freq = " << IncWave.m_omega[n].transpose() << std::endl;
      out << "# Wave Numbers = " << IncWave.m_k[n].transpose() << std::endl;
      out << "# Phases = " << IncWave.m_phases[n].transpose() << std::endl;
      out << "# Component Amplitudes = " << IncWave.m_A[n].transpose() << std::endl;
      break;
    case WaveSpectrumType::PiersonMoskowitz:
      out << "# IncidentWave Type = Pierson Moskowitz" << std::endl;
      out << "# Hs = " << IncWave.m_Hs[n] << std::endl;
      out << "# Tp = " << IncWave.m_Tp[n] << std::endl;
      out << "# Num Phases = " << IncWave.m_Spectrum[n].size() << std::endl;
      out << "# Wave Freq = " << IncWave.m_omega[n].transpose() << std::endl;
      out << "# Wave Numbers = " << IncWave.m_k[n].transpose() << std::endl;
      out << "# Phases = " << IncWave.m_phases[n].transpose() << std::endl;
      out << "# Spectrum = " << IncWave.m_Spectrum[n].transpose() << std::endl;
      out << "# Component Amplitudes = " << IncWave.m_A[n].transpose() << std::endl;
      break;
    case WaveSpectrumType::Bretschneider:
      out << "# IncidentWave Type = Bretschneider" << std::endl;
      out << "# Hs = " << IncWave.m_Hs[n] << std::endl;
      out << "# Tp = " << IncWave.m_Tp[n] << std::endl;
      out << "# Beta = " << IncWave.m_beta[n] << std::endl;
      out << "# Num Phases = " << IncWave.m_Spectrum[n].size() << std::endl;
      out << "# Wave Freq = " << IncWave.m_omega[n].transpose() << std::endl;
      out << "# Wave Numbers = " << IncWave.m_k[n].transpose() << std::endl;
      out << "# Phases = " << IncWave.m_phases[n].transpose() << std::endl;
      out << "# Spectrum = " << IncWave.m_Spectrum[n].transpose() << std::endl;
      out << "# Component Amplitudes = " << IncWave.m_A[n].transpose() << std::endl;
      break;
    case WaveSpectrumType::Custom:
      out << "# IncidentWave Type = Custom Spectrum";
      out << "# Num Phases = " << IncWave.m_Spectrum[n].size() << std::endl;
      out << "# Wave Freq = " << IncWave.m_omega[n].transpose() << std::endl;
      out << "# Wave Numbers = " << IncWave.m_k[n].transpose() << std::endl;
      out << "# Phases = " << IncWave.m_phases[n].transpose() << std::endl;
      out << "# Spectrum = " << IncWave.m_Spectrum[n].transpose() << std::endl;
      out << "# Component Amplitudes = " << IncWave.m_A[n].transpose() << std::endl;
      break;
    }
    out << std::endl;
  }
  return out; // return std::ostream so we can chain calls to operator<<
}

double LinearIncidentWave::ComputeDistanceFromOriginAlongWaveDir(double x, double y, int n) const
{
  double xx;
  switch (m_CoordSys)
  {
  case CoordSysType::ENU:
    xx = x * cos(m_beta[n]) + y * sin(m_beta[n]); // Distance From Origin, component in the direction the wave is traveling.
                                                  //   xx = x * cos(m_beta[n]) + y * sin(m_beta[n]); // Distance From Origin, component in the direction the wave is traveling.
    break;
  case CoordSysType::NED:
    xx = y * cos(m_beta[n]) + x * sin(m_beta[n]); // Distance From Origin, component in the direction the wave is traveling.
    break;
  }
  return xx;
}

double LinearIncidentWave::eta(double x, double y, double t,
                               double *deta_dx, double *deta_dy,
                               double *u, double *v, int n) const
{
  double eta = 0.0;

  if (deta_dx)
    *deta_dx = 0.0;
  if (deta_dy)
    *deta_dy = 0.0;
  if (u)
    *u = 0.0;
  if (v)
    *v = 0.0;

  if ((n < 0) || (n >= NumWaveComponents)) // Test to be sure wave component argument is valid, return zero otherwise
    return eta;

  //  double xx = x * cos(m_beta[n]) + y * sin(m_beta[n]);  // Distance along-wave from origin.  Beta in math coordinates from ENU coordinates
  double xx = ComputeDistanceFromOriginAlongWaveDir(x, y, n);

  // Per-direction-component slope / along-wave velocity contributions.
  // These must be reset for each directional component before projecting
  // into global East/North. Accumulating them across `n` and then applying
  // the current component heading mixes previous sectors into the wrong
  // direction, which especially corrupts multi-sector directional seas.
  double deta_dxx = 0.0;
  double u_along = 0.0;

  for (int i = 0; i < m_A[n].size(); i++)
  {
    double k = m_k[n](i);
    double omega = m_omega[n](i);
    double phase = m_phases[n](i);

    double arg = k * xx - omega * t + phase;
    double cosarg = cos(arg);

    double a = m_A[n](i);

    // freesurface heave
    eta += a * cosarg;

    // water plane slope
    if (deta_dx || deta_dy) // Only compute this if needed
    {
      double sinarg = sin(arg);
      deta_dxx -= k * a * sinarg;
    }

    // Eulerian along-wave surface velocity
    u_along += (m_grav * k * a / omega) * cosarg;
  }

  switch (m_CoordSys)
  {
  case CoordSysType::ENU:
    // water plane slope
    if (deta_dx)
      *deta_dx += deta_dxx * cos(m_beta[n]); // deta/dx
    if (deta_dy)
      *deta_dy += deta_dxx * sin(m_beta[n]); // deta/dy

    // u/v Eulerian surface velocities
    if (u)
      *u += u_along * cos(m_beta[n]);
    if (v)
      *v += u_along * sin(m_beta[n]);
    break;

  case CoordSysType::NED:
    eta = -eta; // Invert direction for positive down coordinate system
    // water plane slope
    if (deta_dx)
      *deta_dx -= deta_dxx * sin(m_beta[n]); // deta/dy  // Sign inverts b/c eta changes sign
    if (deta_dy)
      *deta_dy -= deta_dxx * cos(m_beta[n]); // deta/dx  // Sign inverts b/c eta changes sign

    // u/v Eulerian surface velocities
    if (u)
      *u += u_along * sin(m_beta[n]);
    if (v)
      *v += u_along * cos(m_beta[n]);
    break;
  }
  return eta;
}

double LinearIncidentWave::eta(double x, double y, double t, double *deta_dx, double *deta_dy, int n) const
{
  return eta(x, y, t, deta_dx, deta_dy, nullptr, nullptr, n);
}

double LinearIncidentWave::eta(double x, double y, double t, int n) const
{
  return eta(x, y, t, nullptr, nullptr, nullptr, nullptr, n);
}

double LinearIncidentWave::eta(double x, double y, double t,
                               double *deta_dx, double *deta_dy,
                               double *u, double *v) const
{
  double eta_sum = 0;
  double deta_dx_sum = 0;
  double deta_dy_sum = 0;
  double u_sum = 0;
  double v_sum = 0;

  // zero out the variables passed in
  if (deta_dx)
    *deta_dx = 0;
  if (deta_dy)
    *deta_dy = 0;
  if (u)
    *u = 0;
  if (v)
    *v = 0;

  // local copies for individual components
  double deta_dx_n = 0;
  double deta_dy_n = 0;
  double u_n = 0;
  double v_n = 0;

  // init or null if input is null
  double *loc_deta_dx = deta_dx ? &deta_dx_n : nullptr;
  double *loc_deta_dy = deta_dy ? &deta_dy_n : nullptr;
  double *loc_u = u ? &u_n : nullptr;
  double *loc_v = v ? &v_n : nullptr;

  for (int n = 0; n < NumWaveComponents; n++)
  {
    eta_sum += eta(x, y, t, loc_deta_dx, loc_deta_dy, loc_u, loc_v, n);
    if (deta_dx)
      *deta_dx += deta_dx_n;
    if (deta_dy)
      *deta_dy += deta_dy_n;
    if (u)
      *u += u_n;
    if (v)
      *v += v_n;
  }
  return eta_sum;
}

double LinearIncidentWave::eta(double x, double y, double t, double *deta_dx, double *deta_dy) const
{
  return eta(x, y, t, deta_dx, deta_dy, nullptr, nullptr);
}

double LinearIncidentWave::eta(double x, double y, double t) const
{
  return eta(x, y, t, nullptr, nullptr, nullptr, nullptr);
}

double LinearIncidentWave::etadot(double x, double y, double t, int n) const
{
  if ((n < 0) || (n >= NumWaveComponents)) // Test to be sure wave component argument is valid, return zero otherwise
    return 0.0;

  double z = 0;
  double vel_x, vel_y, vel_z;
  vel(x, y, z, t, &vel_x, &vel_y, &vel_z, n);
  return vel_z;
}

double LinearIncidentWave::etadot(double x, double y, double t) const
{
  double etadot_sum = 0;
  for (int n = 0; n < NumWaveComponents; n++)
    etadot_sum += etadot(x, y, t, n);

  return etadot_sum;
}

void LinearIncidentWave::vel(double x, double y, double z, double t, double *vel_x, double *vel_y, double *vel_z) const
{
  *vel_x = 0;
  *vel_y = 0;
  *vel_z = 0;

  for (int n = 0; n < NumWaveComponents; n++)
  {
    double loc_vel_x;
    double loc_vel_y;
    double loc_vel_z;
    vel(x, y, z, t, &loc_vel_x, &loc_vel_y, &loc_vel_z, n);
    *vel_x += loc_vel_x;
    *vel_y += loc_vel_y;
    *vel_z += loc_vel_z;
  }
  return;
}

void LinearIncidentWave::vel(double x, double y, double z, double t, double *vel_x, double *vel_y, double *vel_z, int n) const
{

  double v_z = 0.0;
  double v_along = 0.0;

  if ((n < 0) || (n >= NumWaveComponents)) // Test to be sure wave component argument is valid, return zero otherwise
  {
    *vel_x = 0.0;
    *vel_y = 0.0;
    *vel_z = 0.0;
    return;
  }

  double xx = ComputeDistanceFromOriginAlongWaveDir(x, y, n);
  double zz = (m_CoordSys == CoordSysType::NED) ? -z : z; // vertical coordinate, positive down 
  double depth = (m_CoordSys == CoordSysType::NED) ? -m_depth : m_depth; // vertical coordinate, positive down

  for (int i = 0; i < m_A[n].size(); i++)
  {
    double arg = m_k[n](i) * xx - m_omega[n](i) * t + m_phases[n](i);
    double sinarg = sin(arg);
    double cosarg = cos(arg);
    if (m_depth <= 0) // Infinite depth
    {
      v_z += m_omega[n](i) * m_A[n](i) * exp(m_k[n](i) * zz) * sinarg;
      v_along += m_omega[n](i) * m_A[n](i) * exp(m_k[n](i) * zz) * cosarg;
    }
    else
    {
      v_z += m_grav * m_A[n](i) * m_k[n](i) * (sinh(m_k[n](i) * (zz + m_depth)) / cosh(m_k[n](i) * m_depth)) * sinarg / m_omega[n](i);
      v_along += m_grav * m_A[n](i) * m_k[n](i) * (cosh(m_k[n](i) * (zz + m_depth)) / cosh(m_k[n](i) * m_depth)) * cosarg / m_omega[n](i);
    }
  }

  switch (m_CoordSys)
  {
  case CoordSysType::ENU:
    *vel_x = v_along * cos(m_beta[n]);
    *vel_y = v_along * sin(m_beta[n]);
    *vel_z = v_z;
    break;

  case CoordSysType::NED:
    *vel_x = v_along * sin(m_beta[n]);
    *vel_y = v_along * cos(m_beta[n]);
    *vel_z = -v_z;
    break;
  }

  return;
}

double LinearIncidentWave::WaveNumber(double w)
{
  DispersionFunctor functor(w, m_depth, m_grav);
  Eigen::HybridNonLinearSolver<DispersionFunctor> solver(functor);

  Eigen::VectorXd k(1);
  k(0) = w * w / m_grav; // Infinite depth result, used as initial guess if needed
  if (m_depth > 0)
  {
    int status = solver.solveNumericalDiff(k); // Solve using numerical differentiation and Newton's method
    if (status != 1)
      std::cout << "WARNING:  Numerical Solution for WaveNumber failed.  Status = " << status << std::endl;
  }
  return k(0);
}

double LinearIncidentWave::ConvertToCartessianDirection(double beta_0)
{
  double beta;
  switch (m_WaveDirConv)
  {
  case WaveDirectionConvention::Cartessian:
    beta = beta_0;
    break;
  case WaveDirectionConvention::Meteorological:
    beta = 3 * M_PI / 2 - beta_0;
    while (beta < 0.0)
      beta += 2 * M_PI;
    break;
  }
  return beta;
}

/// \brief Returns Version String
std::string LinearIncidentWave::Version() { return PROJECT_VER; }

/// \brief Returns Major Version Number
int LinearIncidentWave::MajorVersionNumber() { return PROJECT_VER_MAJOR; }

/// \brief Returns Minor Version Number
int LinearIncidentWave::MinorVersionNumber() { return PROJECT_VER_MINOR; }

/// \brief Returns Major Version Number
int LinearIncidentWave::PatchVersionNumber() { return PROJECT_VER_PATCH; }
