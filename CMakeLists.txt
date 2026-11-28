cmake_minimum_required(VERSION 3.28)
project(FreeSurfaceHydrodynamics VERSION 1.4.2 LANGUAGES CXX)

#Enable CTest
enable_testing()


configure_file(${PROJECT_SOURCE_DIR}/include/FreeSurfaceHydrodynamics/config.h.in
               ${PROJECT_BINARY_DIR}/include/FreeSurfaceHydrodynamics/config.h)

configure_file(${PROJECT_SOURCE_DIR}/fshd_py/pyproject.toml.in
               ${PROJECT_SOURCE_DIR}/fshd_py/pyproject.toml)

configure_file(${PROJECT_SOURCE_DIR}/fshd_py/cycle.sh.in
               ${PROJECT_BINARY_DIR}/cycle.sh)
file(COPY ${PROJECT_BINARY_DIR}/cycle.sh
  DESTINATION ${PROJECT_SOURCE_DIR}/fshd_py/
  FILE_PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE
                   GROUP_READ GROUP_EXECUTE
                   WORLD_READ WORLD_EXECUTE)

#------------------------------------------------------------------------
# Compile as C++17

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(DEFAULT_BUILD_TYPE "Release")

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to '${DEFAULT_BUILD_TYPE}' as none was specified.")
  set(CMAKE_BUILD_TYPE "${DEFAULT_BUILD_TYPE}" CACHE STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

add_compile_options(-g)
add_link_options(-g)

#------------------------------------------------------------------------
# Include cmake
include(${PROJECT_SOURCE_DIR}/cmake/URL.conf.cmake)
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)

#--------------------------------------
# Fetch gnuplot-iostream

# Set policy CMP0167 so we avoid warnings about deprecated FindBoost
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 OLD)
endif()
include(Add_gnuplot-iostream)

find_package(Eigen3 3.4 REQUIRED NO_MODULE)

set(BOOST_USE_STATIC_LIBS OFF)
set(BOOST_USE_MULTITHREADED ON)
set(BOOST_USE_STATIC_RUNTIME OFF)
#find_package(Boost 1.83.0 REQUIRED CONFIG COMPONENTS system iostreams filesystem)
find_package(Boost 1.83.0 REQUIRED CONFIG COMPONENTS iostreams filesystem)


if(APPLE)
    #Replace R2025a with your target MATLAB version
    set(Matlab_ROOT_DIR "/Applications/MATLAB_R2025a.app" CACHE PATH "Path to MATLAB installation" FORCE)
endif()
find_package(Matlab REQUIRED COMPONENTS MX_LIBRARY MEX_COMPILER)
message(STATUS "Found MATLAB root: ${Matlab_ROOT_DIR}")

set(CMAKE_INSTALL_PREFIX  /opt/${PROJECT_NAME}/)
include(GNUInstallDirs)

set(LIB_SOURCE_FILES src/FS_Hydrodynamics.cpp src/LinearIncidentWave.cpp src/interp1d.cpp)

add_library(${PROJECT_NAME} SHARED ${LIB_SOURCE_FILES})
target_link_libraries(FreeSurfaceHydrodynamics PUBLIC Eigen3::Eigen Boost::iostreams Boost::filesystem)

target_include_directories(${PROJECT_NAME}
    PUBLIC
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
      $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>
      $<INSTALL_INTERFACE:include>
    PRIVATE
      ${gnuplot-iostream_INCLUDE_DIRS}
)

set_target_properties(${PROJECT_NAME} PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION 1)

if(Matlab_FOUND)
  matlab_add_mex(
    NAME LinearIncidentWave_mex            # The command name you will call inside MATLAB
    SRC matlab/LinearIncidentWave_mex.cpp       # The gateway source file
    LINK_TO ${PROJECT_NAME})              # Links your custom C++ library and relevant dependencies

  file(COPY "${CMAKE_CURRENT_SOURCE_DIR}/matlab/LinearIncidentWave.m"
     DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/.")
endif()


#option(BUILD_PYTHON_BINDINGS "build FreeSurfaceHydrodynamics (fshd) python module" ON)
option(BUILD_PYTHON_BINDINGS "build FreeSurfaceHydrodynamics (fshd) python module" OFF)
if(BUILD_PYTHON_BINDINGS)
  find_package(Python REQUIRED COMPONENTS Interpreter Development)
  find_package(pybind11 CONFIG)

  if(Python_FOUND AND pybind11_FOUND)
    # generate python bindings
    pybind11_add_module(fshd src/pybind11/bindings.cpp)
    target_link_libraries(fshd PUBLIC FreeSurfaceHydrodynamics)
    target_include_directories(fshd
        PUBLIC
          $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
          $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>
    )

    add_custom_command(TARGET fshd POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:fshd> ${PROJECT_SOURCE_DIR}/fshd_py/fshd
    )
  ENDIF()
ENDIF()

option(BUILD_DOCS "Enable MkDoxy documentation targets" ON)

if(BUILD_DOCS)
    find_package(Doxygen REQUIRED)
    find_program(MKDOCS_EXECUTABLE mkdocs)

    if(MKDOCS_EXECUTABLE)
        add_custom_target(docs ALL
            COMMAND ${MKDOCS_EXECUTABLE} build
                    --config-file ${CMAKE_SOURCE_DIR}/mkdocs.yml
                    --site-dir ${CMAKE_BINARY_DIR}/site
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            COMMENT "Building documentation with MkDocs and MkDoxy"
            VERBATIM
        )

        add_custom_target(docs_serve
            COMMAND ${MKDOCS_EXECUTABLE} serve
                    --config-file ${CMAKE_SOURCE_DIR}/mkdocs.yml
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            COMMENT "Serving MkDoxy documentation locally"
            VERBATIM
        )
    else()
        message(WARNING "mkdocs not found; documentation targets will not be available.")
    endif()
endif()

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)  # In Root, include targets for developers
  add_executable(IncidentWaveExample examples/IncidentWaveExample.cpp)
  target_link_libraries(IncidentWaveExample FreeSurfaceHydrodynamics)
  target_include_directories(IncidentWaveExample PRIVATE ${PROJECT_BINARY_DIR}/include ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(IncidentWaveDirectionExample examples/IncidentWaveDirectionExample.cpp)
  target_link_libraries(IncidentWaveDirectionExample FreeSurfaceHydrodynamics)
  target_include_directories(IncidentWaveDirectionExample PRIVATE ${PROJECT_BINARY_DIR}/include ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(PlotCoeffsExample examples/PlotCoeffsExample.cpp)
  target_link_libraries(PlotCoeffsExample FreeSurfaceHydrodynamics)
  target_include_directories(PlotCoeffsExample PRIVATE ${PROJECT_BINARY_DIR}/include  ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(BuoyancyForceExample examples/BuoyancyForceExample.cpp)
  target_link_libraries(BuoyancyForceExample FreeSurfaceHydrodynamics)
  target_include_directories(BuoyancyForceExample PRIVATE ${PROJECT_BINARY_DIR}/include  ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(GravityForceExample examples/GravityForceExample.cpp)
  target_link_libraries(GravityForceExample FreeSurfaceHydrodynamics)
  target_include_directories(GravityForceExample PRIVATE ${PROJECT_BINARY_DIR}/include  ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(RadiationForceExample examples/RadiationForceExample.cpp)
  target_link_libraries(RadiationForceExample FreeSurfaceHydrodynamics)
  target_include_directories(RadiationForceExample PRIVATE ${PROJECT_BINARY_DIR}/include  ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(ExcitingForceExample examples/ExcitingForceExample.cpp)
  target_link_libraries(ExcitingForceExample FreeSurfaceHydrodynamics)
  target_include_directories(ExcitingForceExample PRIVATE ${PROJECT_BINARY_DIR}/include  ${gnuplot-iostream_INCLUDE_DIRS})

  add_executable(MotionExample examples/MotionExample.cpp)
  target_link_libraries(MotionExample FreeSurfaceHydrodynamics)
  target_include_directories(MotionExample PRIVATE ${PROJECT_BINARY_DIR}/include  ${gnuplot-iostream_INCLUDE_DIRS})

  file(COPY examples/example_hydrodynamic_coeffs DESTINATION .)

  include(CMakePackageConfigHelpers)
  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/FreeSurfaceHydrodynamicsConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
  )

  install(TARGETS ${PROJECT_NAME} EXPORT FreeSurfaceHydrodynamicsConfig
    ARCHIVE  DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY  DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME  DESTINATION ${CMAKE_INSTALL_BINDIR})

  install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING PATTERN "*.hpp")

  #install(DIRECTORY ${PROJECT_BINARY_DIR}/include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

  install(EXPORT FreeSurfaceHydrodynamicsConfig DESTINATION share/FreeSurfaceHydrodynamics/cmake)
  install(
    FILES
      "${CMAKE_CURRENT_BINARY_DIR}/FreeSurfaceHydrodynamicsConfigVersion.cmake"
    DESTINATION share/FreeSurfaceHydrodynamics/cmake
  )

  install(FILES cmake/etc/ld.so.conf.d/${PROJECT_NAME}.conf DESTINATION /etc/ld.so.conf.d/)
  

  export(TARGETS ${PROJECT_NAME} FILE FreeSurfaceHydrodynamicsConfig.cmake)


  set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

  add_subdirectory(tests)

  include(Packing)
endif()
