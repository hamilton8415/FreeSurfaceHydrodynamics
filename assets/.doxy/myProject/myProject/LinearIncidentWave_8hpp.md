

# File LinearIncidentWave.hpp



[**FileList**](files.md) **>** [**FreeSurfaceHydrodynamics**](dir_122706b2fe752b87fde9d63254d1af08.md) **>** [**LinearIncidentWave.hpp**](LinearIncidentWave_8hpp.md)

[Go to the source code of this file](LinearIncidentWave_8hpp_source.md)

_Defines_ [_**LinearIncidentWave**_](classLinearIncidentWave.md) _code and associated classes._

* `#include <Eigen/Dense>`
* `#include <vector>`
* `#include <random>`
* `#include <string>`
* `#include <ostream>`
* `#include "IncidentWave.hpp"`















## Classes

| Type | Name |
| ---: | :--- |
| class | [**LinearIncidentWave**](classLinearIncidentWave.md) <br>_The_ [_**IncidentWave**_](classIncidentWave.md) _class generates wave heights and fluid velocities at specified points and times. The waves are specfied as Monochromatic, Pierson-Moskowitz, or by a supplied spectrum. The wave direction (beta) is specified at the time of wave-type selection. At this time the resulting waves are from a single direction._ |


## Public Types

| Type | Name |
| ---: | :--- |
| enum  | [**CoordSysType**](#enum-coordsystype)  <br>_Specifies the coordinate system in which wave-measurements are reported in._  |
| enum  | [**WaveDirectionConvention**](#enum-wavedirectionconvention)  <br>_Describes the convention by which wave-direction is specified._  |
| enum  | [**WaveSpectrumType**](#enum-wavespectrumtype)  <br>_Describes a wave-spectrum type._  |















































## Macros

| Type | Name |
| ---: | :--- |
| define  | [**DEFAULT\_N\_PHASES**](LinearIncidentWave_8hpp.md#define-default_n_phases)  `750`<br> |
| define  | [**MAX\_FREQ**](LinearIncidentWave_8hpp.md#define-max_freq)  `0.5`<br> |

## Public Types Documentation




### enum CoordSysType 

_Specifies the coordinate system in which wave-measurements are reported in._ 
```C++
enum CoordSysType {
    ENU,
    NED
};
```




<hr>



### enum WaveDirectionConvention 

_Describes the convention by which wave-direction is specified._ 
```C++
enum WaveDirectionConvention {
    Meteorological,
    Cartessian
};
```




<hr>



### enum WaveSpectrumType 

_Describes a wave-spectrum type._ 
```C++
enum WaveSpectrumType {
    MonoChromatic,
    Bretschneider,
    PiersonMoskowitz,
    Custom
};
```




<hr>
## Macro Definition Documentation





### define DEFAULT\_N\_PHASES 

```C++
#define DEFAULT_N_PHASES `750`
```




<hr>



### define MAX\_FREQ 

```C++
#define MAX_FREQ `0.5`
```




<hr>

------------------------------
The documentation for this class was generated from the following file `include/FreeSurfaceHydrodynamics/LinearIncidentWave.hpp`

