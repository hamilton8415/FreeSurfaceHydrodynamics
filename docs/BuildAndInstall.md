## How to build
This library requires `Boost`, `Eigen3`, `gnuplot-iostream`, `pybind11` (if Python bindings are desired), and 'matlab' (if matlab bindings are desired). Please ensure those are installed first.

To build the library and examples from source, in the top-level directory of the repository do the following:

   ```
   $ mkdir build
   $ cd build
   $ cmake ..
   $ make
   ```

### Python bindings
By default, python bindings are built, but they can be turned on/off with the cmake flag
`-DBUILD_PYTHON_BINDINGS=<ON,OFF>`. If `pybind11` is missing, the bindings will not be built.

### Matlab bindings
Matlab bindings will be built if a matlab installation is found.  If cmake struggles to find the matlab installation on MacOS, adjust the following line in CMakeLists.txt to specify where to find the local matlab installaton (adjust to match the installed version of matlab, i.e. change 'R2025a' to match what is in /Applications/ on your computer):

```
set(Matlab_ROOT_DIR "/Applications/MATLAB_R2025a.app" CACHE PATH "Path to MATLAB installation" FORCE)
```
## How to install
The library can be installed locally after building from source by executing the following from the build directory:
  ```
   $ sudo make install
  ```

Alternatively, debians of the most recent release are maintained and can be installed after updating apt with the appropriate ppa

  ```
  $ curl -s --compressed "https://hamilton8415.github.io/ppa/KEY.gpg" | gpg --dearmor | sudo tee /etc/apt/trusted.gpg.d/ppa.gpg >/dev/null
  $ sudo curl -s --compressed -o /etc/apt/sources.list.d/my_list_file.list "https://hamilton8415.github.io/ppa/my_list_file.list"
  $ sudo apt update
  $ sudo apt install libfshydrodynamics
  ```

## How to use in another project using CMake

After installing by either of the above methods, include the following lines in the CMakeLists.txt file:
   ```
   find_package(FreeSurfaceHydrodynamics REQUIRED)
   add_executable(YourProgram YourProgram.cpp)
   target_link_libraries(YourProgram FreeSurfaceHydrodynamics)
   ```



