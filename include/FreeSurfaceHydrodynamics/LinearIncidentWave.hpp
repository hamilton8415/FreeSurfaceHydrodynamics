// Copyright 2022 Monterey Bay Aquarium Research Institute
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

#ifndef FREESURFACEHYDRODYNAMICS__LIB__LINEARINCIDENTWAVE_HPP_
#define FREESURFACEHYDRODYNAMICS__LIB__LINEARINCIDENTWAVE_HPP_

/**
 * @file LinearIncidentWave.hpp
 * @brief Defines LinearIncidentWave code and associated classes. 
 */

#include <Eigen/Dense>
#include <vector>
#include <random>
#include <string>
#include <ostream>
#include "IncidentWave.hpp"

#define DEFAULT_N_PHASES 750
#define MAX_FREQ 0.5 // Hz


/**
 * @brief Describes a wave-spectrum type
 */
enum class WaveSpectrumType 
{
  MonoChromatic,  ///< Single frequency wave, specified by amplitude, period, and phase.
  Bretschneider,  ///< Bretschneider spectrum, specified by significant wave height and peak period.
  PiersonMoskowitz,  ///< PiersonMoskowitz spectrum, specified by significant wave height.
  Custom  ///< Two-Dimensional Spectra, speciefied by total energy versus frequency, and directional spreading
};

/**
 * @brief Describes the convention by which wave-direction is specified.
 */
enum class WaveDirectionConvention
{
  Meteorological,  ///< Wave direction specified as from a direction that is specified clockwise from North, looking down.
  Cartessian       ///< Wave direction ispecified as towards a direction that is specified counterclockwise from East, looking down.
};

/**
 * @brief Specifies the coordinate system in which wave-measurements are reported in. 
 */
enum class CoordSysType
{
  ENU,  ///< East-North-Up.  x-axis points East, y-axis points North, z-axis points Up.  Wave-elevation above mean-water level is reported as positive.
  NED   ///< North-East-Down.  x-axis points North, y-axis points East, z-axis points Down.  Wave-elevation above mean-water level is reported as negative.
};

/**
\brief The IncidentWave class generates wave heights and fluid velocities at specified points and times.
The waves are specfied as Monochromatic, Pierson-Moskowitz, or by a supplied spectrum. The wave direction
(beta) is specified at the time of wave-type selection.  At this time the resulting waves are from a
single direction.

 \brief After initialization, member functions provide the wave height and fluid velocities at specified points in
space and time.

 \author Andrew Hamilton
*/

class LinearIncidentWave : public IncidentWave
{
public:
  LinearIncidentWave();
  LinearIncidentWave(unsigned int seed);
  void SetSeed(unsigned int seed);
  void SetToMonoChromatic(double A, double T, double phase, double beta);
  void SetDepth(double h);
  void SetCoordSysType(CoordSysType CS);
  void SetWaveDirConvention(WaveDirectionConvention Conv);
  void SetToPiersonMoskowitzSpectrum(double Hs, double beta);
  void SetToPiersonMoskowitzSpectrum(double Hs, double beta, int n_phases);
  void SetToPiersonMoskowitzSpectrum(double Hs, double UnusedTp, double beta);
  void SetToPiersonMoskowitzSpectrum(double Hs, double UnusedTp, double beta, int n_phases);
  void SetToPiersonMoskowitzSpectrumWithCos2Spreading(double Hs, double beta, int n_phases, int spreading_factor, int n_sectors);
  void SetToPiersonMoskowitzSpectrumWithCos2Spreading(double Hs, double beta, int spreading_factor, int n_sectors);
  void SetToBretschneiderSpectrum(double Hs, double Tp, double beta);
  void SetToBretschneiderSpectrum(double Hs, double Tp, double beta, int n_phases);
  void SetToBretschneiderSpectrumWithCos2Spreading(double Hs, double Tp, double beta, int spreading_factor, int n_sectors);
  void SetToBretschneiderSpectrumWithCos2Spreading(double Hs, double Tp, double beta, int n_phases, int spreading_factor, int n_sectors);
  void SetToCustomSpectrum(std::vector<double> freq, std::vector<double> S, double beta);
  void SetToCustomSpectrum(std::vector<double> freq, std::vector<double> S, double beta, int n_phases);
  friend std::ostream &operator<<(std::ostream &out, const LinearIncidentWave &IncWave);
  double eta(double x, double y, double t, int n) const;
  double eta(double x, double y, double t) const;

  double eta(double x, double y, double t, double *deta_dx, double *deta_dy, int n) const;
  double eta(double x, double y, double t, double *deta_dx, double *deta_dy) const;

  double eta(double x, double y, double t,
             double *deta_dx, double *deta_dy,
             double *u, double *v, int n) const; // includes Eulerian surface velocities
  double eta(double x, double y, double t,
             double *deta_dx, double *deta_dy,
             double *u, double *v) const; // includes Eulerian surface velocities

  double etadot(double x, double y, double t, int n) const;
  double etadot(double x, double y, double t) const;

  void vel(double x, double y,double z, double t, double *vel_x, double *vel_y, double *vel_z, int n) const;
  void vel(double x, double y, double z, double t, double *vel_x, double *vel_y, double *vel_z) const;

  std::string Version();
  int MajorVersionNumber();
  int MinorVersionNumber();
  int PatchVersionNumber();

public:
  double m_grav{9.81};
  double m_rho{1025.0};
  double m_depth{-1.0};
  int NumWaveComponents{0};
  CoordSysType m_CoordSys{CoordSysType::ENU};
  WaveDirectionConvention m_WaveDirConv{WaveDirectionConvention::Cartessian};
  std::vector<WaveSpectrumType> m_SpectrumType;
  std::vector<Eigen::VectorXd> m_Spectrum;
  std::vector<Eigen::VectorXd> m_A;
  std::vector<Eigen::VectorXd> m_omega;
  std::vector<Eigen::VectorXd> m_k;
  std::vector<Eigen::VectorXd> m_phases;
  std::vector<double> m_beta;
  std::vector<double> m_Hs;
  std::vector<double> m_Tp;

private:
  std::mt19937 m_rng; ///< Per-instance random number generator (frequency jitter and phases)
  double WaveNumber(double w);
  double ComputeDistanceFromOriginAlongWaveDir(double x, double y, int n) const;
  double ConvertToCartessianDirection(double beta_0);

public:


};

#endif // FREESURFACEHYDRODYNAMICS__LIB__LINEARINCIDENTWAVE_HPP_
