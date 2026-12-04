#include <iostream>
#include "mex.hpp"
#include "mexAdapter.hpp"
#include "FreeSurfaceHydrodynamics/LinearIncidentWave.hpp"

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

      // int initVal = (inputs.size() > 1) ? inputs[1][0] : 0.0;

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
        unsigned int newVal = inputs[2][0];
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
      unsigned int newVal = inputs[2][0];

      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);
      obj->SetDepth(newVal);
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

    else if (action == "display")
    {
      std::cout << "Implement display " << std::endl;
    }

    else if (action == "toString")
    {
      std::cout << "In toString " << std::endl;
      uint64_t handle = inputs[1][0];
      LinearIncidentWave *obj = reinterpret_cast<LinearIncidentWave *>(handle);

      // 2. Capture the << operator output
      std::ostringstream oss;
      oss << *obj;

      // 3. Return as a MATLAB char array
      matlab::data::ArrayFactory factory;
      outputs[0] = factory.createCharArray(oss.str());
    }

    else
    {
      // matlabPtr->error("Unknown action string provided.");
    }
  }
};
