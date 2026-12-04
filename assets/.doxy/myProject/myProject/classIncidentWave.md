

# Class IncidentWave



[**ClassList**](annotated.md) **>** [**IncidentWave**](classIncidentWave.md)



_The_ [_**IncidentWave**_](classIncidentWave.md) _class is a base class for Incident Wave implementations, which must at least provide eta(x,y,t)._[More...](#detailed-description)

* `#include <IncidentWave.hpp>`





Inherited by the following classes: [LinearIncidentWave](classLinearIncidentWave.md)
































## Public Functions

| Type | Name |
| ---: | :--- |
| virtual double | [**eta**](#function-eta-12) (double x, double y, double t, int n) const = 0<br> |
| virtual double | [**eta**](#function-eta-22) (double x, double y, double t) const = 0<br> |
| virtual  | [**~IncidentWave**](#function-incidentwave) () = default<br> |




























## Detailed Description




**Author:**

Andrew Hamilton 





    
## Public Functions Documentation




### function eta [1/2]

```C++
virtual double IncidentWave::eta (
    double x,
    double y,
    double t,
    int n
) const = 0
```




<hr>



### function eta [2/2]

```C++
virtual double IncidentWave::eta (
    double x,
    double y,
    double t
) const = 0
```




<hr>



### function ~IncidentWave 

```C++
virtual IncidentWave::~IncidentWave () = default
```




<hr>

------------------------------
The documentation for this class was generated from the following file `include/FreeSurfaceHydrodynamics/IncidentWave.hpp`

