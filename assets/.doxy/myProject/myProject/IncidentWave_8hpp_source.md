

# File IncidentWave.hpp

[**File List**](files.md) **>** [**FreeSurfaceHydrodynamics**](dir_122706b2fe752b87fde9d63254d1af08.md) **>** [**IncidentWave.hpp**](IncidentWave_8hpp.md)

[Go to the documentation of this file](IncidentWave_8hpp.md)


```C++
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


#ifndef FREESURFACEHYDRODYNAMICS__LIB__INCIDENTWAVE_HPP_
#define  FREESURFACEHYDRODYNAMICS__LIB__INCIDENTWAVE_HPP_


class IncidentWave
{
public:
  virtual ~IncidentWave() = default;
  virtual double eta(double x, double y, double t, int n) const = 0;
  virtual double eta(double x, double y, double t) const = 0;
};

#endif  // FREESURFACEHYDRODYNAMICS__LIB__INCIDENTWAVE_HPP_
```


