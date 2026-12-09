

# Class LinearIncidentWave



[**ClassList**](annotated.md) **>** [**LinearIncidentWave**](classLinearIncidentWave.md)



_The_ [_**IncidentWave**_](classIncidentWave.md) _class generates wave heights and fluid velocities at specified points and times. The waves are specfied as Monochromatic, Pierson-Moskowitz, or by a supplied spectrum. The wave direction (beta) is specified at the time of wave-type selection. At this time the resulting waves are from a single direction._[More...](#detailed-description)

* `#include <LinearIncidentWave.hpp>`



Inherits the following classes: [IncidentWave](classIncidentWave.md)






















## Public Attributes

| Type | Name |
| ---: | :--- |
|  int | [**NumWaveComponents**](#variable-numwavecomponents)   = `{0}`<br> |
|  std::vector&lt; Eigen::VectorXd &gt; | [**m\_A**](#variable-m_a)  <br> |
|  [**CoordSysType**](LinearIncidentWave_8hpp.md#enum-coordsystype) | [**m\_CoordSys**](#variable-m_coordsys)   = `{CoordSysType::ENU}`<br> |
|  std::vector&lt; double &gt; | [**m\_Hs**](#variable-m_hs)  <br> |
|  std::vector&lt; Eigen::VectorXd &gt; | [**m\_Spectrum**](#variable-m_spectrum)  <br> |
|  std::vector&lt; [**WaveSpectrumType**](LinearIncidentWave_8hpp.md#enum-wavespectrumtype) &gt; | [**m\_SpectrumType**](#variable-m_spectrumtype)  <br> |
|  std::vector&lt; double &gt; | [**m\_Tp**](#variable-m_tp)  <br> |
|  [**WaveDirectionConvention**](LinearIncidentWave_8hpp.md#enum-wavedirectionconvention) | [**m\_WaveDirConv**](#variable-m_wavedirconv)   = `{WaveDirectionConvention::Cartessian}`<br> |
|  std::vector&lt; double &gt; | [**m\_beta**](#variable-m_beta)  <br> |
|  double | [**m\_depth**](#variable-m_depth)   = `{-1.0}`<br> |
|  double | [**m\_grav**](#variable-m_grav)   = `{9.81}`<br> |
|  std::vector&lt; Eigen::VectorXd &gt; | [**m\_k**](#variable-m_k)  <br> |
|  std::vector&lt; Eigen::VectorXd &gt; | [**m\_omega**](#variable-m_omega)  <br> |
|  std::vector&lt; Eigen::VectorXd &gt; | [**m\_phases**](#variable-m_phases)  <br> |
|  double | [**m\_rho**](#variable-m_rho)   = `{1025.0}`<br> |
































## Public Functions

| Type | Name |
| ---: | :--- |
|   | [**LinearIncidentWave**](#function-linearincidentwave-12) () <br>_Constructor, defaults to monotchromatic wave and default gravity and density._  |
|   | [**LinearIncidentWave**](#function-linearincidentwave-22) (unsigned int seed) <br>_Constructor, sets seed and defaults to monotchromatic wave and default gravity and density._  |
|  int | [**MajorVersionNumber**](#function-majorversionnumber) () <br>_Returns Major Version Number._  |
|  int | [**MinorVersionNumber**](#function-minorversionnumber) () <br>_Returns Minor Version Number._  |
|  int | [**PatchVersionNumber**](#function-patchversionnumber) () <br>_Returns Major Version Number._  |
|  void | [**SetCoordSysType**](#function-setcoordsystype) ([**CoordSysType**](LinearIncidentWave_8hpp.md#enum-coordsystype) CS) <br>_Set output coordinate system type, ENU or NED._  |
|  void | [**SetDepth**](#function-setdepth) (double h) <br>_Sets depth, negative values indicate infinite depth._  |
|  void | [**SetSeed**](#function-setseed) (unsigned int seed) <br>_Sets seed of this instance's random number generator. A seed of 0 selects a non-deterministic seed from std::random\_device. Each_ [_**LinearIncidentWave**_](classLinearIncidentWave.md) _owns its own generator, so instances do not affect each other._ |
|  void | [**SetToBretschneiderSpectrum**](#function-settobretschneiderspectrum-12) (double Hs, double Tp, double beta) <br>_Select PM-Spectrum (default num of phases)._  |
|  void | [**SetToBretschneiderSpectrum**](#function-settobretschneiderspectrum-22) (double Hs, double Tp, double beta, int n\_phases) <br>_Select Bretschneider Spectrum (set num of phases)._  |
|  void | [**SetToBretschneiderSpectrumWithCos2Spreading**](#function-settobretschneiderspectrumwithcos2spreading-12) (double Hs, double Tp, double beta, int spreading\_factor, int n\_sectors) <br> |
|  void | [**SetToBretschneiderSpectrumWithCos2Spreading**](#function-settobretschneiderspectrumwithcos2spreading-22) (double Hs, double Tp, double beta, int n\_phases, int spreading\_factor, int n\_sectors) <br> |
|  void | [**SetToCustomSpectrum**](#function-settocustomspectrum-12) (std::vector&lt; double &gt; freq, std::vector&lt; double &gt; S, double beta) <br>_Specify Custom Spectrum (default num of phases)._  |
|  void | [**SetToCustomSpectrum**](#function-settocustomspectrum-22) (std::vector&lt; double &gt; freq, std::vector&lt; double &gt; S, double beta, int n\_phases) <br>_Specify Custom Spectrum (set num of phases) freq[Hz], S[m^2/Hz]._  |
|  void | [**SetToMonoChromatic**](#function-settomonochromatic) (double A, double T, double phase, double beta) <br>_Select single frequency wave._  |
|  void | [**SetToPiersonMoskowitzSpectrum**](#function-settopiersonmoskowitzspectrum-14) (double Hs, double beta) <br>_Select PM-Spectrum (default num of phases)._  |
|  void | [**SetToPiersonMoskowitzSpectrum**](#function-settopiersonmoskowitzspectrum-24) (double Hs, double beta, int n\_phases) <br>_Select PM-Spectrum (set num of phases)._  |
|  void | [**SetToPiersonMoskowitzSpectrum**](#function-settopiersonmoskowitzspectrum-34) (double Hs, double UnusedTp, double beta) <br>_Select PM-Spectrum (default num of phases) [DEPRECATED - This version including the unused Tp specificatoin may be removed in the future]._  |
|  void | [**SetToPiersonMoskowitzSpectrum**](#function-settopiersonmoskowitzspectrum-44) (double Hs, double UnusedTp, double beta, int n\_phases) <br>_Select PM-Spectrum (set num of phases) [DEPRECATED - This version including the unused Tp specificatoin may be removed in the future]._  |
|  void | [**SetToPiersonMoskowitzSpectrumWithCos2Spreading**](#function-settopiersonmoskowitzspectrumwithcos2spreading-12) (double Hs, double beta, int n\_phases, int spreading\_factor, int n\_sectors) <br> |
|  void | [**SetToPiersonMoskowitzSpectrumWithCos2Spreading**](#function-settopiersonmoskowitzspectrumwithcos2spreading-22) (double Hs, double beta, int spreading\_factor, int n\_sectors) <br> |
|  void | [**SetWaveDirConvention**](#function-setwavedirconvention) ([**WaveDirectionConvention**](LinearIncidentWave_8hpp.md#enum-wavedirectionconvention) Conv) <br>_Set Wave Direction Specification Convention._  |
|  std::string | [**Version**](#function-version) () <br>_Returns Version String._  |
| virtual double | [**eta**](#function-eta-16) (double x, double y, double t, int n) const<br> |
| virtual double | [**eta**](#function-eta-26) (double x, double y, double t) const<br> |
|  double | [**eta**](#function-eta-36) (double x, double y, double t, double \* deta\_dx, double \* deta\_dy, int n) const<br> |
|  double | [**eta**](#function-eta-46) (double x, double y, double t, double \* deta\_dx, double \* deta\_dy) const<br> |
|  double | [**eta**](#function-eta-56) (double x, double y, double t, double \* deta\_dx, double \* deta\_dy, double \* u, double \* v, int n) const<br> |
|  double | [**eta**](#function-eta-66) (double x, double y, double t, double \* deta\_dx, double \* deta\_dy, double \* u, double \* v) const<br> |
|  double | [**etadot**](#function-etadot-12) (double x, double y, double t, int n) const<br> |
|  double | [**etadot**](#function-etadot-22) (double x, double y, double t) const<br> |
|  void | [**vel**](#function-vel-12) (double x, double y, double z, double t, double \* vel\_x, double \* vel\_y, double \* vel\_z, int n) const<br> |
|  void | [**vel**](#function-vel-22) (double x, double y, double z, double t, double \* vel\_x, double \* vel\_y, double \* vel\_z) const<br> |


## Public Functions inherited from IncidentWave

See [IncidentWave](classIncidentWave.md)

| Type | Name |
| ---: | :--- |
| virtual double | [**eta**](classIncidentWave.md#function-eta-12) (double x, double y, double t, int n) const = 0<br> |
| virtual double | [**eta**](classIncidentWave.md#function-eta-22) (double x, double y, double t) const = 0<br> |
| virtual  | [**~IncidentWave**](classIncidentWave.md#function-incidentwave) () = default<br> |






















































## Detailed Description


After initialization, member functions provide the wave height and fluid velocities at specified points in space and time.




**Author:**

Andrew Hamilton 





    
## Public Attributes Documentation




### variable NumWaveComponents 

```C++
int LinearIncidentWave::NumWaveComponents;
```




<hr>



### variable m\_A 

```C++
std::vector<Eigen::VectorXd> LinearIncidentWave::m_A;
```




<hr>



### variable m\_CoordSys 

```C++
CoordSysType LinearIncidentWave::m_CoordSys;
```




<hr>



### variable m\_Hs 

```C++
std::vector<double> LinearIncidentWave::m_Hs;
```




<hr>



### variable m\_Spectrum 

```C++
std::vector<Eigen::VectorXd> LinearIncidentWave::m_Spectrum;
```




<hr>



### variable m\_SpectrumType 

```C++
std::vector<WaveSpectrumType> LinearIncidentWave::m_SpectrumType;
```




<hr>



### variable m\_Tp 

```C++
std::vector<double> LinearIncidentWave::m_Tp;
```




<hr>



### variable m\_WaveDirConv 

```C++
WaveDirectionConvention LinearIncidentWave::m_WaveDirConv;
```




<hr>



### variable m\_beta 

```C++
std::vector<double> LinearIncidentWave::m_beta;
```




<hr>



### variable m\_depth 

```C++
double LinearIncidentWave::m_depth;
```




<hr>



### variable m\_grav 

```C++
double LinearIncidentWave::m_grav;
```




<hr>



### variable m\_k 

```C++
std::vector<Eigen::VectorXd> LinearIncidentWave::m_k;
```




<hr>



### variable m\_omega 

```C++
std::vector<Eigen::VectorXd> LinearIncidentWave::m_omega;
```




<hr>



### variable m\_phases 

```C++
std::vector<Eigen::VectorXd> LinearIncidentWave::m_phases;
```




<hr>



### variable m\_rho 

```C++
double LinearIncidentWave::m_rho;
```




<hr>
## Public Functions Documentation




### function LinearIncidentWave [1/2]

_Constructor, defaults to monotchromatic wave and default gravity and density._ 
```C++
LinearIncidentWave::LinearIncidentWave () 
```




<hr>



### function LinearIncidentWave [2/2]

_Constructor, sets seed and defaults to monotchromatic wave and default gravity and density._ 
```C++
LinearIncidentWave::LinearIncidentWave (
    unsigned int seed
) 
```




<hr>



### function MajorVersionNumber 

_Returns Major Version Number._ 
```C++
int LinearIncidentWave::MajorVersionNumber () 
```




<hr>



### function MinorVersionNumber 

_Returns Minor Version Number._ 
```C++
int LinearIncidentWave::MinorVersionNumber () 
```




<hr>



### function PatchVersionNumber 

_Returns Major Version Number._ 
```C++
int LinearIncidentWave::PatchVersionNumber () 
```




<hr>



### function SetCoordSysType 

_Set output coordinate system type, ENU or NED._ 
```C++
void LinearIncidentWave::SetCoordSysType (
    CoordSysType CS
) 
```




<hr>



### function SetDepth 

_Sets depth, negative values indicate infinite depth._ 
```C++
void LinearIncidentWave::SetDepth (
    double h
) 
```




<hr>



### function SetSeed 

_Sets seed of this instance's random number generator. A seed of 0 selects a non-deterministic seed from std::random\_device. Each_ [_**LinearIncidentWave**_](classLinearIncidentWave.md) _owns its own generator, so instances do not affect each other._
```C++
void LinearIncidentWave::SetSeed (
    unsigned int seed
) 
```




<hr>



### function SetToBretschneiderSpectrum [1/2]

_Select PM-Spectrum (default num of phases)._ 
```C++
void LinearIncidentWave::SetToBretschneiderSpectrum (
    double Hs,
    double Tp,
    double beta
) 
```




<hr>



### function SetToBretschneiderSpectrum [2/2]

_Select Bretschneider Spectrum (set num of phases)._ 
```C++
void LinearIncidentWave::SetToBretschneiderSpectrum (
    double Hs,
    double Tp,
    double beta,
    int n_phases
) 
```




<hr>



### function SetToBretschneiderSpectrumWithCos2Spreading [1/2]

```C++
void LinearIncidentWave::SetToBretschneiderSpectrumWithCos2Spreading (
    double Hs,
    double Tp,
    double beta,
    int spreading_factor,
    int n_sectors
) 
```




<hr>



### function SetToBretschneiderSpectrumWithCos2Spreading [2/2]

```C++
void LinearIncidentWave::SetToBretschneiderSpectrumWithCos2Spreading (
    double Hs,
    double Tp,
    double beta,
    int n_phases,
    int spreading_factor,
    int n_sectors
) 
```




<hr>



### function SetToCustomSpectrum [1/2]

_Specify Custom Spectrum (default num of phases)._ 
```C++
void LinearIncidentWave::SetToCustomSpectrum (
    std::vector< double > freq,
    std::vector< double > S,
    double beta
) 
```




<hr>



### function SetToCustomSpectrum [2/2]

_Specify Custom Spectrum (set num of phases) freq[Hz], S[m^2/Hz]._ 
```C++
void LinearIncidentWave::SetToCustomSpectrum (
    std::vector< double > freq,
    std::vector< double > S,
    double beta,
    int n_phases
) 
```




<hr>



### function SetToMonoChromatic 

_Select single frequency wave._ 
```C++
void LinearIncidentWave::SetToMonoChromatic (
    double A,
    double T,
    double phase,
    double beta
) 
```




<hr>



### function SetToPiersonMoskowitzSpectrum [1/4]

_Select PM-Spectrum (default num of phases)._ 
```C++
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum (
    double Hs,
    double beta
) 
```




<hr>



### function SetToPiersonMoskowitzSpectrum [2/4]

_Select PM-Spectrum (set num of phases)._ 
```C++
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum (
    double Hs,
    double beta,
    int n_phases
) 
```




<hr>



### function SetToPiersonMoskowitzSpectrum [3/4]

_Select PM-Spectrum (default num of phases) [DEPRECATED - This version including the unused Tp specificatoin may be removed in the future]._ 
```C++
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum (
    double Hs,
    double UnusedTp,
    double beta
) 
```




<hr>



### function SetToPiersonMoskowitzSpectrum [4/4]

_Select PM-Spectrum (set num of phases) [DEPRECATED - This version including the unused Tp specificatoin may be removed in the future]._ 
```C++
void LinearIncidentWave::SetToPiersonMoskowitzSpectrum (
    double Hs,
    double UnusedTp,
    double beta,
    int n_phases
) 
```




<hr>



### function SetToPiersonMoskowitzSpectrumWithCos2Spreading [1/2]

```C++
void LinearIncidentWave::SetToPiersonMoskowitzSpectrumWithCos2Spreading (
    double Hs,
    double beta,
    int n_phases,
    int spreading_factor,
    int n_sectors
) 
```




<hr>



### function SetToPiersonMoskowitzSpectrumWithCos2Spreading [2/2]

```C++
void LinearIncidentWave::SetToPiersonMoskowitzSpectrumWithCos2Spreading (
    double Hs,
    double beta,
    int spreading_factor,
    int n_sectors
) 
```




<hr>



### function SetWaveDirConvention 

_Set Wave Direction Specification Convention._ 
```C++
void LinearIncidentWave::SetWaveDirConvention (
    WaveDirectionConvention Conv
) 
```




<hr>



### function Version 

_Returns Version String._ 
```C++
std::string LinearIncidentWave::Version () 
```




<hr>



### function eta [1/6]

```C++
virtual double LinearIncidentWave::eta (
    double x,
    double y,
    double t,
    int n
) const
```



Implements [*IncidentWave::eta*](classIncidentWave.md#function-eta-12)


<hr>



### function eta [2/6]

```C++
virtual double LinearIncidentWave::eta (
    double x,
    double y,
    double t
) const
```



Implements [*IncidentWave::eta*](classIncidentWave.md#function-eta-22)


<hr>



### function eta [3/6]

```C++
double LinearIncidentWave::eta (
    double x,
    double y,
    double t,
    double * deta_dx,
    double * deta_dy,
    int n
) const
```




<hr>



### function eta [4/6]

```C++
double LinearIncidentWave::eta (
    double x,
    double y,
    double t,
    double * deta_dx,
    double * deta_dy
) const
```




<hr>



### function eta [5/6]

```C++
double LinearIncidentWave::eta (
    double x,
    double y,
    double t,
    double * deta_dx,
    double * deta_dy,
    double * u,
    double * v,
    int n
) const
```




<hr>



### function eta [6/6]

```C++
double LinearIncidentWave::eta (
    double x,
    double y,
    double t,
    double * deta_dx,
    double * deta_dy,
    double * u,
    double * v
) const
```




<hr>



### function etadot [1/2]

```C++
double LinearIncidentWave::etadot (
    double x,
    double y,
    double t,
    int n
) const
```




<hr>



### function etadot [2/2]

```C++
double LinearIncidentWave::etadot (
    double x,
    double y,
    double t
) const
```




<hr>



### function vel [1/2]

```C++
void LinearIncidentWave::vel (
    double x,
    double y,
    double z,
    double t,
    double * vel_x,
    double * vel_y,
    double * vel_z,
    int n
) const
```




<hr>



### function vel [2/2]

```C++
void LinearIncidentWave::vel (
    double x,
    double y,
    double z,
    double t,
    double * vel_x,
    double * vel_y,
    double * vel_z
) const
```




<hr>## Friends Documentation





### friend operator&lt;&lt; 

```C++
std::ostream & LinearIncidentWave::operator<< (
    std::ostream & out,
    const LinearIncidentWave & IncWave
) 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `include/FreeSurfaceHydrodynamics/LinearIncidentWave.hpp`

