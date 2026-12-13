

# Class FS\_HydroDynamics



[**ClassList**](annotated.md) **>** [**FS\_HydroDynamics**](classFS__HydroDynamics.md)


























## Public Attributes

| Type | Name |
| ---: | :--- |
|  Eigen::Vector3d | [**COB**](#variable-cob)  <br>_Center of Buoyancy relative to water-plane coordinate system._  |
|  Eigen::Vector3d | [**COG**](#variable-cog)  <br>_Center of gravity relative to water-plane coordinate system._  |
|  Eigen::Matrix&lt; double, 6, 6 &gt; | [**M**](#variable-m)  <br>_Mass Matrix, required only for complex amplitude calculation._  |
|  double | [**S**](#variable-s)  <br>_Buoy WaterPlane Area._  |
|  double | [**S11**](#variable-s11)  <br>_Buoy WaterPlane Area Second Moment of Area around x._  |
|  double | [**S22**](#variable-s22)  <br>_Buoy WaterPlane Area Second Moment of Area around y._  |
|  double | [**Vol**](#variable-vol)  <br>_Submerged Volume._  |
|  std::shared\_ptr&lt; [**IncidentWave**](classIncidentWave.md) &gt; | [**\_IncWave**](#variable-_incwave)  <br> |
|  std::vector&lt; Eigen::VectorXd &gt; | [**\_eta0**](#variable-_eta0)  <br> |
|  std::vector&lt; int &gt; | [**\_exc\_tstep\_index**](#variable-_exc_tstep_index)  <br> |
|  int | [**\_n\_exc\_intpts**](#variable-_n_exc_intpts)   = `0`<br> |
|  int | [**\_n\_rad\_intpts**](#variable-_n_rad_intpts)   = `0`<br> |
|  int | [**\_rad\_tstep\_index**](#variable-_rad_tstep_index)   = `0`<br> |
|  std::vector&lt; double &gt; | [**\_t\_eta**](#variable-_t_eta)  <br> |
|  Eigen::Matrix&lt; double, 6, 6 &gt; | [**c**](#variable-c)  <br> |
|  std::vector&lt; Eigen::Matrix&lt; double, 6, 6 &gt; &gt; | [**fd\_A**](#variable-fd_a)  <br> |
|  Eigen::Matrix&lt; double, 6, 6 &gt; | [**fd\_A\_inf\_freq**](#variable-fd_a_inf_freq)  <br> |
|  std::vector&lt; Eigen::Matrix&lt; double, 6, 6 &gt; &gt; | [**fd\_B**](#variable-fd_b)  <br> |
|  Eigen::Matrix&lt; double, 6, 6 &gt; | [**fd\_B\_inf\_freq**](#variable-fd_b_inf_freq)  <br> |
|  std::vector&lt; Eigen::Matrix&lt; double, Eigen::Dynamic, 1 &gt; &gt; | [**fd\_Im\_Chi**](#variable-fd_im_chi)  <br> |
|  std::vector&lt; Eigen::Matrix&lt; double, Eigen::Dynamic, 1 &gt; &gt; | [**fd\_Mod\_Chi**](#variable-fd_mod_chi)  <br> |
|  std::vector&lt; Eigen::Matrix&lt; double, Eigen::Dynamic, 1 &gt; &gt; | [**fd\_Pha\_Chi**](#variable-fd_pha_chi)  <br> |
|  std::vector&lt; Eigen::Matrix&lt; double, Eigen::Dynamic, 1 &gt; &gt; | [**fd\_Re\_Chi**](#variable-fd_re_chi)  <br> |
|  Eigen::VectorXd | [**fd\_am\_dmp\_omega**](#variable-fd_am_dmp_omega)  <br> |
|  Eigen::VectorXd | [**fd\_am\_dmp\_tps**](#variable-fd_am_dmp_tps)  <br> |
|  Eigen::VectorXd | [**fd\_ext\_beta**](#variable-fd_ext_beta)  <br> |
|  Eigen::VectorXd | [**fd\_ext\_omega**](#variable-fd_ext_omega)  <br> |
|  Eigen::VectorXd | [**fd\_ext\_tps**](#variable-fd_ext_tps)  <br> |
|  Eigen::VectorXd | [**m\_Area**](#variable-m_area)  <br> |
|  Eigen::VectorXd | [**m\_Cd**](#variable-m_cd)  <br> |
|  std::array&lt; std::array&lt; Eigen::VectorXd, 6 &gt;, 6 &gt; | [**m\_IR\_cosint**](#variable-m_ir_cosint)  <br> |
|  std::array&lt; Eigen::VectorXd, 6 &gt; | [**m\_IR\_exc**](#variable-m_ir_exc)  <br> |
|  std::array&lt; std::array&lt; Eigen::VectorXd, 6 &gt;, 6 &gt; | [**m\_IR\_sinint**](#variable-m_ir_sinint)  <br> |
|  double | [**m\_L**](#variable-m_l)   = `{1.0}`<br> |
|  std::array&lt; Eigen::VectorXd, 6 &gt; | [**m\_L\_exc**](#variable-m_l_exc)  <br> |
|  std::array&lt; std::array&lt; Eigen::VectorXd, 6 &gt;, 6 &gt; | [**m\_L\_rad**](#variable-m_l_rad)  <br> |
|  Eigen::VectorXd | [**m\_b**](#variable-m_b)  <br> |
|  double | [**m\_dt**](#variable-m_dt)   = `0`<br> |
|  double | [**m\_dtau\_exc**](#variable-m_dtau_exc)  <br> |
|  std::string | [**m\_fd\_filename**](#variable-m_fd_filename)  <br> |
|  double | [**m\_gam**](#variable-m_gam)   = `0.15`<br> |
|  double | [**m\_grav**](#variable-m_grav)   = `{9.81}`<br> |
|  double | [**m\_rho**](#variable-m_rho)   = `{1025}`<br> |
|  Eigen::VectorXd | [**m\_tau\_exc**](#variable-m_tau_exc)  <br> |
|  Eigen::VectorXd | [**m\_tau\_rad**](#variable-m_tau_rad)  <br> |
|  std::string | [**m\_td\_filename**](#variable-m_td_filename)  <br> |
|  std::array&lt; Eigen::VectorXd, 6 &gt; | [**m\_xddot**](#variable-m_xddot)  <br> |
















## Public Functions

| Type | Name |
| ---: | :--- |
|  double | [**AddedMass**](#function-addedmass-12) (double omega, int i, int j) <br>_Returns added mass at specified frequency Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._  |
|  Eigen::Matrix&lt; double, 6, 6 &gt; | [**AddedMass**](#function-addedmass-22) (double omega) <br> |
|  void | [**AssignIncidentWave**](#function-assignincidentwave) (std::shared\_ptr&lt; [**IncidentWave**](classIncidentWave.md) &gt; I) <br> |
|  Eigen::VectorXd | [**BuoyancyForce**](#function-buoyancyforce) (Eigen::VectorXd x) <br> |
|  Eigen::Matrix&lt; std::complex&lt; double &gt;, 6, 1 &gt; | [**ComplexAmplitude**](#function-complexamplitude-12) (double omega) <br> |
|  std::complex&lt; double &gt; | [**ComplexAmplitude**](#function-complexamplitude-22) (double omega, int mode) <br> |
|  Eigen::VectorXd | [**ExcitingForce**](#function-excitingforce-14) () <br> |
|  Eigen::VectorXd | [**ExcitingForce**](#function-excitingforce-24) (int n) <br> |
|  Eigen::VectorXd | [**ExcitingForce**](#function-excitingforce-34) (double x, double y, double yaw\_angle) <br> |
|  Eigen::VectorXd | [**ExcitingForce**](#function-excitingforce-44) (double x, double y, double yaw\_angle, int n) <br> |
|   | [**FS\_HydroDynamics**](#function-fs_hydrodynamics-12) () <br> |
|   | [**FS\_HydroDynamics**](#function-fs_hydrodynamics-22) (double L, double g, double rho) <br> |
|  double | [**GetTimestepSize**](#function-gettimestepsize) () <br> |
|  Eigen::VectorXd | [**GravityForce**](#function-gravityforce) (Eigen::VectorXd x) <br> |
|  Eigen::VectorXd | [**LinearDampingForce**](#function-lineardampingforce) (Eigen::VectorXd xdot) <br> |
|  int | [**MajorVersionNumber**](#function-majorversionnumber) () <br>_Returns Major Version Number._  |
|  int | [**MinorVersionNumber**](#function-minorversionnumber) () <br>_Returns Minor Version Number._  |
|  int | [**PatchVersionNumber**](#function-patchversionnumber) () <br>_Returns Major Version Number._  |
|  void | [**Plot\_FD\_Coeffs**](#function-plot_fd_coeffs) () <br> |
|  void | [**Plot\_TD\_Coeffs**](#function-plot_td_coeffs) () <br> |
|  double | [**RadiationDamping**](#function-radiationdamping-12) (double omega, int i, int j) <br>_Returns radiation damping at specified frequency for specified mode (i,j) Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._  |
|  Eigen::Matrix&lt; double, 6, 6 &gt; | [**RadiationDamping**](#function-radiationdamping-22) (double omega) <br>_Returns damping at specified frequency, for all modes Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._  |
|  Eigen::VectorXd | [**RadiationForce**](#function-radiationforce) (Eigen::VectorXd last\_xddot) <br> |
|  void | [**ReadWAMITData\_FD**](#function-readwamitdata_fd) (std::string filenm) <br>_Read frequency domain coefficients from WAMIT._  |
|  void | [**ReadWAMITData\_TD**](#function-readwamitdata_td) (std::string filenm) <br>_Read time-domain coefficients from WAMIT._  |
|  void | [**SetAreas**](#function-setareas) (Eigen::VectorXd A) <br> |
|  void | [**SetCOB**](#function-setcob) (double x, double y, double z) <br> |
|  void | [**SetCOG**](#function-setcog) (double x, double y, double z) <br> |
|  void | [**SetDampingCoeffs**](#function-setdampingcoeffs) (Eigen::VectorXd b) <br> |
|  void | [**SetDensity**](#function-setdensity) (double rho) <br> |
|  void | [**SetDragCoeffs**](#function-setdragcoeffs) (Eigen::VectorXd Cd) <br> |
|  void | [**SetGravity**](#function-setgravity) (double g) <br> |
|  void | [**SetI**](#function-seti) (Eigen::Matrix&lt; double, 3, 3 &gt; I) <br> |
|  void | [**SetMass**](#function-setmass) (double m) <br> |
|  void | [**SetTimestepSize**](#function-settimestepsize) (double dt) <br> |
|  void | [**SetVolume**](#function-setvolume) (double V) <br> |
|  void | [**SetWaterplane**](#function-setwaterplane) (double S, double S11, double S22) <br> |
|  std::string | [**Version**](#function-version) () <br>_Returns Version String._  |
|  Eigen::VectorXd | [**ViscousDragForce**](#function-viscousdragforce) (Eigen::VectorXd xdot) <br> |
|  std::complex&lt; double &gt; | [**WaveExcitingForceComponents**](#function-waveexcitingforcecomponents-12) (double omega, int j) <br>_Returns Wave Exciting Forces at specified frequency for mode (j) Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._  |
|  Eigen::Matrix&lt; std::complex&lt; double &gt;, 6, 1 &gt; | [**WaveExcitingForceComponents**](#function-waveexcitingforcecomponents-22) (double omega) <br>_Returns Wave Exciting Forces at specified frequency for all modes Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._  |
|  void | [**operator()**](#function-operator) (const std::vector&lt; double &gt; & x, std::vector&lt; double &gt; & dxdt, const double) <br> |




























## Public Attributes Documentation




### variable COB 

_Center of Buoyancy relative to water-plane coordinate system._ 
```C++
Eigen::Vector3d FS_HydroDynamics::COB;
```




<hr>



### variable COG 

_Center of gravity relative to water-plane coordinate system._ 
```C++
Eigen::Vector3d FS_HydroDynamics::COG;
```




<hr>



### variable M 

_Mass Matrix, required only for complex amplitude calculation._ 
```C++
Eigen::Matrix<double, 6, 6> FS_HydroDynamics::M;
```




<hr>



### variable S 

_Buoy WaterPlane Area._ 
```C++
double FS_HydroDynamics::S;
```




<hr>



### variable S11 

_Buoy WaterPlane Area Second Moment of Area around x._ 
```C++
double FS_HydroDynamics::S11;
```




<hr>



### variable S22 

_Buoy WaterPlane Area Second Moment of Area around y._ 
```C++
double FS_HydroDynamics::S22;
```




<hr>



### variable Vol 

_Submerged Volume._ 
```C++
double FS_HydroDynamics::Vol;
```




<hr>



### variable \_IncWave 

```C++
std::shared_ptr<IncidentWave> FS_HydroDynamics::_IncWave;
```




<hr>



### variable \_eta0 

```C++
std::vector<Eigen::VectorXd> FS_HydroDynamics::_eta0;
```




<hr>



### variable \_exc\_tstep\_index 

```C++
std::vector<int> FS_HydroDynamics::_exc_tstep_index;
```




<hr>



### variable \_n\_exc\_intpts 

```C++
int FS_HydroDynamics::_n_exc_intpts;
```




<hr>



### variable \_n\_rad\_intpts 

```C++
int FS_HydroDynamics::_n_rad_intpts;
```




<hr>



### variable \_rad\_tstep\_index 

```C++
int FS_HydroDynamics::_rad_tstep_index;
```




<hr>



### variable \_t\_eta 

```C++
std::vector<double> FS_HydroDynamics::_t_eta;
```




<hr>



### variable c 

```C++
Eigen::Matrix<double, 6, 6> FS_HydroDynamics::c;
```




<hr>



### variable fd\_A 

```C++
std::vector<Eigen::Matrix<double, 6, 6> > FS_HydroDynamics::fd_A;
```




<hr>



### variable fd\_A\_inf\_freq 

```C++
Eigen::Matrix<double, 6, 6> FS_HydroDynamics::fd_A_inf_freq;
```




<hr>



### variable fd\_B 

```C++
std::vector<Eigen::Matrix<double, 6, 6> > FS_HydroDynamics::fd_B;
```




<hr>



### variable fd\_B\_inf\_freq 

```C++
Eigen::Matrix<double, 6, 6> FS_HydroDynamics::fd_B_inf_freq;
```




<hr>



### variable fd\_Im\_Chi 

```C++
std::vector<Eigen::Matrix<double, Eigen::Dynamic, 1> > FS_HydroDynamics::fd_Im_Chi;
```




<hr>



### variable fd\_Mod\_Chi 

```C++
std::vector<Eigen::Matrix<double, Eigen::Dynamic, 1> > FS_HydroDynamics::fd_Mod_Chi;
```




<hr>



### variable fd\_Pha\_Chi 

```C++
std::vector<Eigen::Matrix<double, Eigen::Dynamic, 1> > FS_HydroDynamics::fd_Pha_Chi;
```




<hr>



### variable fd\_Re\_Chi 

```C++
std::vector<Eigen::Matrix<double, Eigen::Dynamic, 1> > FS_HydroDynamics::fd_Re_Chi;
```




<hr>



### variable fd\_am\_dmp\_omega 

```C++
Eigen::VectorXd FS_HydroDynamics::fd_am_dmp_omega;
```




<hr>



### variable fd\_am\_dmp\_tps 

```C++
Eigen::VectorXd FS_HydroDynamics::fd_am_dmp_tps;
```




<hr>



### variable fd\_ext\_beta 

```C++
Eigen::VectorXd FS_HydroDynamics::fd_ext_beta;
```




<hr>



### variable fd\_ext\_omega 

```C++
Eigen::VectorXd FS_HydroDynamics::fd_ext_omega;
```




<hr>



### variable fd\_ext\_tps 

```C++
Eigen::VectorXd FS_HydroDynamics::fd_ext_tps;
```




<hr>



### variable m\_Area 

```C++
Eigen::VectorXd FS_HydroDynamics::m_Area;
```




<hr>



### variable m\_Cd 

```C++
Eigen::VectorXd FS_HydroDynamics::m_Cd;
```




<hr>



### variable m\_IR\_cosint 

```C++
std::array<std::array<Eigen::VectorXd, 6>, 6> FS_HydroDynamics::m_IR_cosint;
```




<hr>



### variable m\_IR\_exc 

```C++
std::array<Eigen::VectorXd, 6> FS_HydroDynamics::m_IR_exc;
```




<hr>



### variable m\_IR\_sinint 

```C++
std::array<std::array<Eigen::VectorXd, 6>, 6> FS_HydroDynamics::m_IR_sinint;
```




<hr>



### variable m\_L 

```C++
double FS_HydroDynamics::m_L;
```




<hr>



### variable m\_L\_exc 

```C++
std::array<Eigen::VectorXd, 6> FS_HydroDynamics::m_L_exc;
```




<hr>



### variable m\_L\_rad 

```C++
std::array<std::array<Eigen::VectorXd, 6>, 6> FS_HydroDynamics::m_L_rad;
```




<hr>



### variable m\_b 

```C++
Eigen::VectorXd FS_HydroDynamics::m_b;
```




<hr>



### variable m\_dt 

```C++
double FS_HydroDynamics::m_dt;
```




<hr>



### variable m\_dtau\_exc 

```C++
double FS_HydroDynamics::m_dtau_exc;
```




<hr>



### variable m\_fd\_filename 

```C++
std::string FS_HydroDynamics::m_fd_filename;
```




<hr>



### variable m\_gam 

```C++
double FS_HydroDynamics::m_gam;
```




<hr>



### variable m\_grav 

```C++
double FS_HydroDynamics::m_grav;
```




<hr>



### variable m\_rho 

```C++
double FS_HydroDynamics::m_rho;
```




<hr>



### variable m\_tau\_exc 

```C++
Eigen::VectorXd FS_HydroDynamics::m_tau_exc;
```




<hr>



### variable m\_tau\_rad 

```C++
Eigen::VectorXd FS_HydroDynamics::m_tau_rad;
```




<hr>



### variable m\_td\_filename 

```C++
std::string FS_HydroDynamics::m_td_filename;
```




<hr>



### variable m\_xddot 

```C++
std::array<Eigen::VectorXd, 6> FS_HydroDynamics::m_xddot;
```




<hr>
## Public Functions Documentation




### function AddedMass [1/2]

_Returns added mass at specified frequency Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._ 
```C++
double FS_HydroDynamics::AddedMass (
    double omega,
    int i,
    int j
) 
```




<hr>



### function AddedMass [2/2]

```C++
Eigen::Matrix< double, 6, 6 > FS_HydroDynamics::AddedMass (
    double omega
) 
```




<hr>



### function AssignIncidentWave 

```C++
void FS_HydroDynamics::AssignIncidentWave (
    std::shared_ptr< IncidentWave > I
) 
```




<hr>



### function BuoyancyForce 

```C++
Eigen::VectorXd FS_HydroDynamics::BuoyancyForce (
    Eigen::VectorXd x
) 
```




<hr>



### function ComplexAmplitude [1/2]

```C++
Eigen::Matrix< std::complex< double >, 6, 1 > FS_HydroDynamics::ComplexAmplitude (
    double omega
) 
```




<hr>



### function ComplexAmplitude [2/2]

```C++
std::complex< double > FS_HydroDynamics::ComplexAmplitude (
    double omega,
    int mode
) 
```




<hr>



### function ExcitingForce [1/4]

```C++
Eigen::VectorXd FS_HydroDynamics::ExcitingForce () 
```




<hr>



### function ExcitingForce [2/4]

```C++
Eigen::VectorXd FS_HydroDynamics::ExcitingForce (
    int n
) 
```




<hr>



### function ExcitingForce [3/4]

```C++
Eigen::VectorXd FS_HydroDynamics::ExcitingForce (
    double x,
    double y,
    double yaw_angle
) 
```




<hr>



### function ExcitingForce [4/4]

```C++
Eigen::VectorXd FS_HydroDynamics::ExcitingForce (
    double x,
    double y,
    double yaw_angle,
    int n
) 
```




<hr>



### function FS\_HydroDynamics [1/2]

```C++
FS_HydroDynamics::FS_HydroDynamics () 
```




<hr>



### function FS\_HydroDynamics [2/2]

```C++
FS_HydroDynamics::FS_HydroDynamics (
    double L,
    double g,
    double rho
) 
```




<hr>



### function GetTimestepSize 

```C++
double FS_HydroDynamics::GetTimestepSize () 
```




<hr>



### function GravityForce 

```C++
Eigen::VectorXd FS_HydroDynamics::GravityForce (
    Eigen::VectorXd x
) 
```




<hr>



### function LinearDampingForce 

```C++
Eigen::VectorXd FS_HydroDynamics::LinearDampingForce (
    Eigen::VectorXd xdot
) 
```




<hr>



### function MajorVersionNumber 

_Returns Major Version Number._ 
```C++
int FS_HydroDynamics::MajorVersionNumber () 
```




<hr>



### function MinorVersionNumber 

_Returns Minor Version Number._ 
```C++
int FS_HydroDynamics::MinorVersionNumber () 
```




<hr>



### function PatchVersionNumber 

_Returns Major Version Number._ 
```C++
int FS_HydroDynamics::PatchVersionNumber () 
```




<hr>



### function Plot\_FD\_Coeffs 

```C++
void FS_HydroDynamics::Plot_FD_Coeffs () 
```




<hr>



### function Plot\_TD\_Coeffs 

```C++
void FS_HydroDynamics::Plot_TD_Coeffs () 
```




<hr>



### function RadiationDamping [1/2]

_Returns radiation damping at specified frequency for specified mode (i,j) Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._ 
```C++
double FS_HydroDynamics::RadiationDamping (
    double omega,
    int i,
    int j
) 
```




<hr>



### function RadiationDamping [2/2]

_Returns damping at specified frequency, for all modes Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._ 
```C++
Eigen::Matrix< double, 6, 6 > FS_HydroDynamics::RadiationDamping (
    double omega
) 
```




<hr>



### function RadiationForce 

```C++
Eigen::VectorXd FS_HydroDynamics::RadiationForce (
    Eigen::VectorXd last_xddot
) 
```




<hr>



### function ReadWAMITData\_FD 

_Read frequency domain coefficients from WAMIT._ 
```C++
void FS_HydroDynamics::ReadWAMITData_FD (
    std::string filenm
) 
```



.1 files include added mass and damping coefficients


.3 files include wave-exciting force coefficients 


        

<hr>



### function ReadWAMITData\_TD 

_Read time-domain coefficients from WAMIT._ 
```C++
void FS_HydroDynamics::ReadWAMITData_TD (
    std::string filenm
) 
```



\_IR.1 files include radiation force impulse response functions


\_IR.3 files include wave-exciting force impulse response functions 


        

<hr>



### function SetAreas 

```C++
void FS_HydroDynamics::SetAreas (
    Eigen::VectorXd A
) 
```




<hr>



### function SetCOB 

```C++
void FS_HydroDynamics::SetCOB (
    double x,
    double y,
    double z
) 
```




<hr>



### function SetCOG 

```C++
void FS_HydroDynamics::SetCOG (
    double x,
    double y,
    double z
) 
```




<hr>



### function SetDampingCoeffs 

```C++
void FS_HydroDynamics::SetDampingCoeffs (
    Eigen::VectorXd b
) 
```




<hr>



### function SetDensity 

```C++
void FS_HydroDynamics::SetDensity (
    double rho
) 
```




<hr>



### function SetDragCoeffs 

```C++
void FS_HydroDynamics::SetDragCoeffs (
    Eigen::VectorXd Cd
) 
```




<hr>



### function SetGravity 

```C++
void FS_HydroDynamics::SetGravity (
    double g
) 
```




<hr>



### function SetI 

```C++
void FS_HydroDynamics::SetI (
    Eigen::Matrix< double, 3, 3 > I
) 
```




<hr>



### function SetMass 

```C++
void FS_HydroDynamics::SetMass (
    double m
) 
```




<hr>



### function SetTimestepSize 

```C++
void FS_HydroDynamics::SetTimestepSize (
    double dt
) 
```




<hr>



### function SetVolume 

```C++
void FS_HydroDynamics::SetVolume (
    double V
) 
```




<hr>



### function SetWaterplane 

```C++
void FS_HydroDynamics::SetWaterplane (
    double S,
    double S11,
    double S22
) 
```




<hr>



### function Version 

_Returns Version String._ 
```C++
std::string FS_HydroDynamics::Version () 
```




<hr>



### function ViscousDragForce 

```C++
Eigen::VectorXd FS_HydroDynamics::ViscousDragForce (
    Eigen::VectorXd xdot
) 
```




<hr>



### function WaveExcitingForceComponents [1/2]

_Returns Wave Exciting Forces at specified frequency for mode (j) Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._ 
```C++
std::complex< double > FS_HydroDynamics::WaveExcitingForceComponents (
    double omega,
    int j
) 
```




<hr>



### function WaveExcitingForceComponents [2/2]

_Returns Wave Exciting Forces at specified frequency for all modes Interpolates from tabulated WAMIT data, omega must be greater than or equal to zero._ 
```C++
Eigen::Matrix< std::complex< double >, 6, 1 > FS_HydroDynamics::WaveExcitingForceComponents (
    double omega
) 
```




<hr>



### function operator() 

```C++
void FS_HydroDynamics::operator() (
    const std::vector< double > & x,
    std::vector< double > & dxdt,
    const double
) 
```




<hr>## Friends Documentation





### friend operator&lt;&lt; 

```C++
std::ostream & FS_HydroDynamics::operator<< (
    std::ostream & out,
    const FS_HydroDynamics & f
) 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `include/FreeSurfaceHydrodynamics/FS_Hydrodynamics.hpp`

