#include <iostream>
#include <sstream>
#include "mex.hpp"
#include "mexAdapter.hpp"
#include "FreeSurfaceHydrodynamics/LinearIncidentWave.hpp"

static std::string toUpper(std::string s)
{
  std::transform(s.begin(), s.end(), s.begin(),
                 [](unsigned char c)
                 { return static_cast<char>(std::toupper(c)); });
  return s;
}

// Raise a MATLAB error (does not return).
static void throwError(const std::shared_ptr<matlab::engine::MATLABEngine> &matlabPtr,
                       matlab::data::ArrayFactory &factory, const std::string &msg)
{
  matlabPtr->feval(u"error", 0,
                   std::vector<matlab::data::Array>({factory.createScalar("LinearIncidentWave: " + msg)}));
}

static void issueWarning(const std::shared_ptr<matlab::engine::MATLABEngine> &matlabPtr,
                         matlab::data::ArrayFactory &factory, const std::string &msg)
{
  matlabPtr->feval(u"warning", 0,
                   std::vector<matlab::data::Array>({factory.createScalar("LinearIncidentWave: " + msg)}));
}

// Convert a std::vector<Eigen::VectorXd> member (one vector per wave component)
// into a 1xN MATLAB cell array of column vectors.
static matlab::data::CellArray toCellArray(matlab::data::ArrayFactory &factory,
                                           const std::vector<Eigen::VectorXd> &vecs)
{
  matlab::data::CellArray cell = factory.createCellArray({1, vecs.size()});
  for (size_t i = 0; i < vecs.size(); i++)
  {
    const Eigen::VectorXd &v = vecs[i];
    cell[0][i] = factory.createArray<double>({static_cast<size_t>(v.size()), 1},
                                             v.data(), v.data() + v.size());
  }
  return cell;
}

// Convert a std::vector<double> (one value per wave component) into a 1xN MATLAB row vector.
static matlab::data::TypedArray<double> toRowVector(matlab::data::ArrayFactory &factory,
                                                    const std::vector<double> &v)
{
  return factory.createArray<double>({1, v.size()}, v.data(), v.data() + v.size());
}

class MexFunction : public matlab::mex::Function
{

public:
  void operator()(matlab::mex::ArgumentList outputs, matlab::mex::ArgumentList inputs) override
  {
    std::shared_ptr<matlab::engine::MATLABEngine> matlabPtr = getEngine();
    matlab::data::ArrayFactory factory;

    if (inputs.empty() || inputs[0].getType() != matlab::data::ArrayType::CHAR)
    {
      // matlabPtr->error("First argument must be an action string ('New', 'Delete').");
      return;
    }

    // Convert the action argument to a standard C++ string
    matlab::data::CharArray actionArr = inputs[0];
    std::string action = actionArr.toAscii();

    // ----------------- ACTION: CREATE -----------------
    if (action == "New")
    {

      // Instantiate the C++ class on the heap
      switch (inputs.size())
      {
      case 1: // No additional arguments
      {
        LinearIncidentWave *obj = new LinearIncidentWave();
        // Cast the pointer to a uint64 to pass safely to MATLAB
        matlab::data::TypedArray<uint64_t> handle = factory.createScalar<uint64_t>(reinterpret_cast<uint64_t>(obj));
        outputs[0] = handle;
        break;
      }
      case 2: // One additional argument
      {
        unsigned int newVal = inputs[1][0];
        LinearIncidentWave *obj = new LinearIncidentWave(newVal);
        // Cast the pointer to a uint64 to pass safely to MATLAB
        matlab::data::TypedArray<uint64_t> handle = factory.createScalar<uint64_t>(reinterpret_cast<uint64_t>(obj));
        outputs[0] = handle;
        break;
      }
      }
    }

    // ----------------- SetSeed(unsigned int seed) -----------------
    else if (action == "SetSeed")
    {
      uint64_t handle = inputs[1][0];
      unsigned int newVal = inputs[2][0];

      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      obj->SetSeed(newVal);
    }

    // ----------------- SetDepth(double h) -----------------
    else if (action == "SetDepth")
    {
      uint64_t handle = inputs[1][0];
      double newVal = inputs[2][0];

      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      obj->SetDepth(newVal);
    }

    // ----------------- SetCoordSysType(CoordSysType CS) -----------------
    // MATLAB usage: LinearIncidentWave_mex('SetCoordSysType', handle, 'ENU' | 'NED')
    else if (action == "SetCoordSysType")
    {
      if (inputs.size() != 3 || inputs[2].getType() != matlab::data::ArrayType::CHAR)
        throwError(matlabPtr, factory, "SetCoordSysType: expected a char argument, 'ENU' or 'NED'.");

      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      std::string cs = toUpper(matlab::data::CharArray(inputs[2]).toAscii());

      if (cs == "ENU")
        obj->SetCoordSysType(CoordSysType::ENU);
      else if (cs == "NED")
        obj->SetCoordSysType(CoordSysType::NED);
      else
        throwError(matlabPtr, factory, "SetCoordSysType: unknown coordinate system '" + cs + "'. Use 'ENU' or 'NED'.");
    }

    // ----------------- SetWaveDirConvention(WaveDirectionConvention Conv) -----------------
    // MATLAB usage: LinearIncidentWave_mex('SetWaveDirConvention', handle, 'Cartesian' | 'Meteorological')
    else if (action == "SetWaveDirConvention")
    {
      if (inputs.size() != 3 || inputs[2].getType() != matlab::data::ArrayType::CHAR)
        throwError(matlabPtr, factory, "SetWaveDirConvention: expected a char argument, 'Cartesian' or 'Meteorological'.");

      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      std::string conv = toUpper(matlab::data::CharArray(inputs[2]).toAscii());

      // The convention is applied when components are added (SetTo* methods),
      // so it does not affect components that already exist.
      if (obj->NumWaveComponents > 0)
        issueWarning(matlabPtr, factory,
                     "SetWaveDirConvention called after wave components were added; "
                     "it only applies to components added from now on.");

      if (conv == "CARTESIAN" || conv == "CARTESSIAN")
        obj->SetWaveDirConvention(WaveDirectionConvention::Cartessian);
      else if (conv == "METEOROLOGICAL")
        obj->SetWaveDirConvention(WaveDirectionConvention::Meteorological);
      else
        throwError(matlabPtr, factory, "SetWaveDirConvention: unknown convention '" + conv + "'. Use 'Cartesian' or 'Meteorological'.");
    }

    // ----------------- SetToMonoChromatic -----------------
    else if (action == "SetToMonoChromatic")
    {
      uint64_t handle = inputs[1][0];
      double A = inputs[2][0];
      double T = inputs[3][0];
      double phase = inputs[4][0];
      double beta = inputs[5][0];

      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      obj->SetToMonoChromatic(A, T, phase, beta);
    }

    // ----------------- SetToPiersonMoskowitzSpectrum -----------------
    else if (action == "SetToPiersonMoskowitzSpectrum")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      switch (inputs.size())
      {
      case 4: // Two arguments
      {
        double Hs = inputs[2][0];
        double beta = inputs[3][0];
        obj->SetToPiersonMoskowitzSpectrum(Hs, beta);
        break;
      }
      case 5: // Three Arguments
      {
        double Hs = inputs[2][0];
        double beta = inputs[3][0];
        int n_phases = inputs[4][0];
        obj->SetToPiersonMoskowitzSpectrum(Hs, beta, n_phases);
        break;
      }
      }
    }
    // ----------------- SetToPiersonMoskowitzSpectrumWithCos2Spreading -----------------
    else if (action == "SetToPiersonMoskowitzSpectrumWithCos2Spreading")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      switch (inputs.size())
      {
      case 6: // Four arguments
      {
        double Hs = inputs[2][0];
        double beta = inputs[3][0];
        double spreading_factor = inputs[4][0];
        int n_sectors = inputs[5][0];
        obj->SetToPiersonMoskowitzSpectrumWithCos2Spreading(Hs, beta, spreading_factor, n_sectors);
        break;
      }
      case 7: // Five arguments
      {
        double Hs = inputs[2][0];
        double beta = inputs[3][0];
        int n_phases = inputs[4][0];
        double spreading_factor = inputs[5][0];
        int n_sectors = inputs[6][0];
        obj->SetToPiersonMoskowitzSpectrumWithCos2Spreading(Hs, beta, n_phases, spreading_factor, n_sectors);
        break;
      }
      }
    }

    // ----------------- SetToBretschneiderSpectrum -----------------
    else if (action == "SetToBretschneiderSpectrum")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      switch (inputs.size())
      {
      case 5: // Three arguments
      {
        double Hs = inputs[2][0];
        double Tp = inputs[3][0];
        double beta = inputs[4][0];
        obj->SetToBretschneiderSpectrum(Hs, Tp, beta);
        break;
      }
      case 6: // Four Arguments
      {
        double Hs = inputs[2][0];
        double Tp = inputs[3][0];
        double beta = inputs[4][0];
        int n_phases = inputs[5][0];
        obj->SetToBretschneiderSpectrum(Hs, Tp, beta, n_phases);
        break;
      }
      }
    }

    // ----------------- SetToBretschneiderSpectrumWithCos2Spreading -----------------
    else if (action == "SetToBretschneiderSpectrumWithCos2Spreading")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      switch (inputs.size())
      {
      case 7: // Five arguments
      {
        double Hs = inputs[2][0];
        double Tp = inputs[3][0];
        double beta = inputs[4][0];
        double spreading_factor = inputs[5][0];
        int n_sectors = inputs[6][0];
        obj->SetToBretschneiderSpectrumWithCos2Spreading(Hs, Tp, beta, spreading_factor, n_sectors);
        break;
      }
      case 8: // Six arguments
      {
        double Hs = inputs[2][0];
        double Tp = inputs[3][0];
        double beta = inputs[4][0];
        int n_phases = inputs[5][0];
        double spreading_factor = inputs[6][0];
        int n_sectors = inputs[7][0];
        obj->SetToBretschneiderSpectrumWithCos2Spreading(Hs, Tp, beta, n_phases, spreading_factor, n_sectors);
        break;
      }
      }
    }

    // ----------------- eta -----------------
    else if (action == "eta")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      double x, y, t;
      int n;
      if (inputs.size() >= 5)
      {
        x = inputs[2][0];
        y = inputs[3][0];
        t = inputs[4][0];
      }
      if (inputs.size() == 6)
        n = inputs[5][0];

      double eta;
      double deta_dx;
      double deta_dy;
      double u_east;
      double v_north;

      switch (outputs.size())
      {
      case 1:
        if (inputs.size() == 5)
          eta = obj->eta(x, y, t);
        if (inputs.size() == 6)
          eta = obj->eta(x, y, t, n);
        outputs[0] = factory.createScalar<double>(eta);
        break;

      case 3:
        if (inputs.size() == 5)
          eta = obj->eta(x, y, t, &deta_dx, &deta_dy);
        if (inputs.size() == 6)
          eta = obj->eta(x, y, t, &deta_dx, &deta_dy, n);

        outputs[0] = factory.createScalar<double>(eta);
        outputs[1] = factory.createScalar<double>(deta_dx);
        outputs[2] = factory.createScalar<double>(deta_dy);
        break;

      case 5:
        if (inputs.size() == 5)
          eta = obj->eta(x, y, t, &deta_dx, &deta_dy, &u_east, &v_north);
        if (inputs.size() == 6)
          eta = obj->eta(x, y, t, &deta_dx, &deta_dy, &u_east, &v_north, n);
        outputs[0] = factory.createScalar<double>(eta);
        outputs[1] = factory.createScalar<double>(deta_dx);
        outputs[2] = factory.createScalar<double>(deta_dy);
        outputs[3] = factory.createScalar<double>(u_east);
        outputs[4] = factory.createScalar<double>(v_north);
        break;
      }
    }

    // ----------------- etadot -----------------
    else if (action == "etadot")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      double x, y, t;
      int n;
      if (inputs.size() >= 5)
      {
        x = inputs[2][0];
        y = inputs[3][0];
        t = inputs[4][0];
      }
      if (inputs.size() == 6)
        n = inputs[5][0];

      double etadot;

      if (inputs.size() == 5)
        etadot = obj->etadot(x, y, t);
      if (inputs.size() == 6)
        etadot = obj->etadot(x, y, t, n);

      outputs[0] = factory.createScalar<double>(etadot);
    }

    // ----------------- vel -----------------
    else if (action == "vel")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      double x, y, z, t;
      int n;
      if (inputs.size() >= 6)
      {
        x = inputs[2][0];
        y = inputs[3][0];
        z = inputs[4][0];
        t = inputs[5][0];
      }
      if (inputs.size() == 7)
        n = inputs[6][0];

      double vel_x;
      double vel_y;
      double vel_z;

      if (inputs.size() == 6)
        obj->vel(x, y, z, t, &vel_x, &vel_y, &vel_z);
      if (inputs.size() == 7)
        obj->vel(x, y, z, t, &vel_x, &vel_y, &vel_z, n);

      if (outputs.size() == 3)
      {
        outputs[0] = factory.createScalar<double>(vel_x);
        outputs[1] = factory.createScalar<double>(vel_y);
        outputs[2] = factory.createScalar<double>(vel_z);
      }
    }

    // ----------------- Int MajorVersionNumber(); -----------------
    else if (action == "MajorVersionNumber")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      int val = obj->MajorVersionNumber();
      outputs[0] = factory.createScalar<int>(val);
    }

    // ----------------- Int MinorVersionNumber(); -----------------
    else if (action == "MinorVersionNumber")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      int val = obj->MinorVersionNumber();
      outputs[0] = factory.createScalar<int>(val);
    }

    // ----------------- Int PatchVersionNumber(); -----------------
    else if (action == "PatchVersionNumber")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      int val = obj->PatchVersionNumber();
      outputs[0] = factory.createScalar<int>(val);
    }

    // ----------------- ACTION: DELETE -----------------
    else if (action == "Delete")
    {
      if (inputs.size() < 2)
        return;
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      // Clean up heap memory safely
      delete obj;
    }

    else if (action == "toString")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      // 2. Capture the << operator output
      std::ostringstream oss;
      oss << *obj;

      // 3. Return as a MATLAB char array
      matlab::data::ArrayFactory factory;
      outputs[0] = factory.createCharArray(oss.str());
    }

    // ----------------- m_Spectrum -----------------
    else if (action == "m_Spectrum")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toCellArray(factory, obj->m_Spectrum);
    }

    // ----------------- m_A -----------------
    else if (action == "m_A")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toCellArray(factory, obj->m_A);
    }
    // ----------------- m_omega -----------------
    else if (action == "m_omega")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toCellArray(factory, obj->m_omega);
    }

    // ----------------- m_k -----------------
    else if (action == "m_k")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toCellArray(factory, obj->m_k);
    }

    // ----------------- m_phases -----------------
    else if (action == "m_phases")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toCellArray(factory, obj->m_phases);
    }

    // ----------------- m_beta -----------------
    else if (action == "m_beta")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toRowVector(factory, obj->m_beta);
    }

    // ----------------- m_Hs -----------------
    else if (action == "m_Hs")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toRowVector(factory, obj->m_Hs);
    }

    // ----------------- m_Tp -----------------
    else if (action == "m_Tp")
    {
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      outputs[0] = toRowVector(factory, obj->m_Tp);
    }

    else
    {
      throwError(matlabPtr, factory, "Unknown action '" + action + "'.");
    }
  }
};