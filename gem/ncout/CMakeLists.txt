# canam_ncout: netCDF output and precomputed-regridding library for CanAM.
#
# Depends only on netCDF-Fortran (no librmn, ESMF or MPI), so it can be built and
# unit-tested on its own:
#
#   cmake -S CanAM/gem/ncout -B build-ncout -DNCOUT_BUILD_TESTS=ON
#   cmake --build build-ncout && ctest --test-dir build-ncout --output-on-failure
#
# Inside the CanAM build it is added from CanAM/gem/CMakeLists.txt and linked into
# canam_fst2nc. See docs/source/development_plans/inline_netcdf_output.md (Phase 2).

if (CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  cmake_minimum_required(VERSION 3.14)
  project(canam_ncout LANGUAGES Fortran)
  find_package(OpenMP COMPONENTS Fortran)
endif()

message(STATUS "Generating CanAM netCDF output library (canam_ncout) Makefile")

option(NCOUT_BUILD_TESTS "Build the canam_ncout unit tests" OFF)

# netCDF-Fortran: use nf-config when it is available; otherwise rely on the compiler
# environment (as the other CanAM utilities do) or on NETCDF_FORTRAN_INCLUDE_DIR.
set(NETCDF_FORTRAN_INCLUDE_DIR "" CACHE PATH "Directory holding netcdf.mod (empty: from nf-config or the environment)")
find_program(NCOUT_NF_CONFIG nf-config)
set(NCOUT_NF_VERSION "")
set(NCOUT_NF_FLIBS "")
if (NCOUT_NF_CONFIG)
  execute_process(COMMAND ${NCOUT_NF_CONFIG} --version
                  OUTPUT_VARIABLE _nf_version OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  string(REGEX MATCH "[0-9]+\\.[0-9]+(\\.[0-9]+)?" NCOUT_NF_VERSION "${_nf_version}")
  if (NOT NETCDF_FORTRAN_INCLUDE_DIR)
    execute_process(COMMAND ${NCOUT_NF_CONFIG} --includedir
                    OUTPUT_VARIABLE _nf_includedir OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    set(NETCDF_FORTRAN_INCLUDE_DIR "${_nf_includedir}")
  endif()
  execute_process(COMMAND ${NCOUT_NF_CONFIG} --flibs
                  OUTPUT_VARIABLE _nf_flibs OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  separate_arguments(NCOUT_NF_FLIBS UNIX_COMMAND "${_nf_flibs}")
endif()

# Quantization (nf90_def_var_quantize) needs netCDF-Fortran 4.6 or later
set(_quantize_default OFF)
if (NCOUT_NF_VERSION AND NOT NCOUT_NF_VERSION VERSION_LESS 4.6.0)
  set(_quantize_default ON)
endif()
option(NCOUT_HAVE_QUANTIZE "Compile in netCDF quantization (needs netCDF-Fortran >= 4.6)" ${_quantize_default})
message(STATUS "canam_ncout: netCDF-Fortran version '${NCOUT_NF_VERSION}', quantization ${NCOUT_HAVE_QUANTIZE}")

add_library(canam_ncout STATIC
  canam_ncout_util_mod.F90
  canam_regrid_weights_mod.F90
  canam_ncout_writer_mod.F90
)
set_target_properties(canam_ncout PROPERTIES
  Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules)
target_include_directories(canam_ncout PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/modules>)
if (NETCDF_FORTRAN_INCLUDE_DIR)
  target_include_directories(canam_ncout PUBLIC ${NETCDF_FORTRAN_INCLUDE_DIR})
endif()
if (NCOUT_HAVE_QUANTIZE)
  target_compile_definitions(canam_ncout PRIVATE NCOUT_HAVE_QUANTIZE)
endif()
if (NCOUT_NF_FLIBS)
  target_link_libraries(canam_ncout PUBLIC ${NCOUT_NF_FLIBS})
else()
  target_link_libraries(canam_ncout PUBLIC netcdff netcdf)
endif()
if (TARGET OpenMP::OpenMP_Fortran)
  target_link_libraries(canam_ncout PUBLIC OpenMP::OpenMP_Fortran)
endif()

if (NCOUT_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
