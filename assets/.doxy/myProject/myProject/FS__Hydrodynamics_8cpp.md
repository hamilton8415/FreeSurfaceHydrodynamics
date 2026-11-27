

# File FS\_Hydrodynamics.cpp



[**FileList**](files.md) **>** [**src**](dir_68267d1309a1af8e8297ef4c3efbcdba.md) **>** [**FS\_Hydrodynamics.cpp**](FS__Hydrodynamics_8cpp.md)

[Go to the source code of this file](FS__Hydrodynamics_8cpp_source.md)



* `#include <gnuplot-iostream.h>`
* `#include <Eigen/Dense>`
* `#include <cmath>`
* `#include <fstream>`
* `#include <iostream>`
* `#include <vector>`
* `#include <string>`
* `#include <memory>`
* `#include <FreeSurfaceHydrodynamics/FS_Hydrodynamics.hpp>`
* `#include <FreeSurfaceHydrodynamics/config.h>`
* `#include <FreeSurfaceHydrodynamics/LinearIncidentWave.hpp>`
* `#include <FreeSurfaceHydrodynamics/interp1d.hpp>`
* `#include <FreeSurfaceHydrodynamics/mlinterp.hpp>`





















## Public Attributes

| Type | Name |
| ---: | :--- |
|  const char \* | [**modes**](#variable-modes)   = `{"Surge", "Sway", "Heave", "Roll", "Pitch", "Yaw"}`<br> |
















## Public Functions

| Type | Name |
| ---: | :--- |
|  int | [**CountLines**](#function-countlines) (std::string filenm) <br> |
|  std::ostream & | [**operator&lt;&lt;**](#function-operator) (std::ostream & out, const [**FS\_HydroDynamics**](classFS__HydroDynamics.md) & f) <br> |




























## Public Attributes Documentation




### variable modes 

```C++
const char* modes[6];
```




<hr>
## Public Functions Documentation




### function CountLines 

```C++
int CountLines (
    std::string filenm
) 
```




<hr>



### function operator&lt;&lt; 

```C++
std::ostream & operator<< (
    std::ostream & out,
    const FS_HydroDynamics & f
) 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `src/FS_Hydrodynamics.cpp`

