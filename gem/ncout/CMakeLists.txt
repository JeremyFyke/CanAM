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

# netCDF-Fortran. The library must use the same netCDF as the executables it is linked
# into, so the choice is made by compiling a small probe ("use netcdf"), in this order:
#   1. NETCDF_FORTRAN_INCLUDE_DIR, if given (libraries: NETCDF_FORTRAN_LIBRARIES, or
#      netcdff and netcdf found through the environment);
#   2. the compiler environment alone (as canam_fst2nc and the rest of CanAM use it on
#      ECCC systems, where the loaded hdf5-netcdf4 package provides netcdf.mod);
#   3. nf-config on PATH (e.g. a workstation install).
# A netcdf.mod made by another compiler (for instance from a conda nf-config that comes
# later on PATH) fails the probe and is not used.
include(CheckFortranSourceCompiles)
set(NETCDF_FORTRAN_INCLUDE_DIR "" CACHE PATH "Directory holding netcdf.mod (empty: environment, then nf-config)")
set(NETCDF_FORTRAN_LIBRARIES "" CACHE STRING "netCDF-Fortran link items (empty: netcdff netcdf, or nf-config --flibs)")

set(_ncout_probe_netcdf "
      subroutine ncout_probe_netcdf(ncid)
        use netcdf
        implicit none
        integer, intent(in) :: ncid
        integer :: status
        status = nf90_close(ncid)
      end subroutine ncout_probe_netcdf
")
set(_ncout_probe_quantize "
      subroutine ncout_probe_quantize(ncid, varid)
        use netcdf
        implicit none
        integer, intent(in) :: ncid, varid
        integer :: status
        status = nf90_def_var_quantize(ncid, varid, nf90_quantize_bitgroom, 3)
      end subroutine ncout_probe_quantize
")

# Compile (no link) a probe with an optional include directory; result cached in <var>.
function(ncout_probe var source incdir)
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  set(CMAKE_REQUIRED_QUIET ON)
  if (incdir)
    set(CMAKE_REQUIRED_INCLUDES "${incdir}")
  endif()
  check_fortran_source_compiles("${source}" ${var} SRC_EXT F90)
  set(${var} "${${var}}" PARENT_SCOPE)
endfunction()

set(NCOUT_NETCDF_FROM "")
set(_ncout_nc_incdir "")
set(_ncout_nc_libs "")
if (NETCDF_FORTRAN_INCLUDE_DIR)
  ncout_probe(NCOUT_NETCDF_EXPLICIT_OK "${_ncout_probe_netcdf}" "${NETCDF_FORTRAN_INCLUDE_DIR}")
  if (NOT NCOUT_NETCDF_EXPLICIT_OK)
    message(FATAL_ERROR "canam_ncout: 'use netcdf' does not compile with NETCDF_FORTRAN_INCLUDE_DIR="
                        "${NETCDF_FORTRAN_INCLUDE_DIR} (no netcdf.mod there, or one made by another compiler)")
  endif()
  set(NCOUT_NETCDF_FROM "NETCDF_FORTRAN_INCLUDE_DIR")
  set(_ncout_nc_incdir "${NETCDF_FORTRAN_INCLUDE_DIR}")
else()
  ncout_probe(NCOUT_NETCDF_ENV_OK "${_ncout_probe_netcdf}" "")
  if (NCOUT_NETCDF_ENV_OK)
    set(NCOUT_NETCDF_FROM "compiler environment")
  else()
    find_program(NCOUT_NF_CONFIG nf-config)
    if (NCOUT_NF_CONFIG)
      execute_process(COMMAND ${NCOUT_NF_CONFIG} --includedir
                      OUTPUT_VARIABLE _nf_includedir OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
      ncout_probe(NCOUT_NETCDF_NFCONFIG_OK "${_ncout_probe_netcdf}" "${_nf_includedir}")
      if (NCOUT_NETCDF_NFCONFIG_OK)
        set(NCOUT_NETCDF_FROM "${NCOUT_NF_CONFIG}")
        set(_ncout_nc_incdir "${_nf_includedir}")
        if (NOT NETCDF_FORTRAN_LIBRARIES)
          execute_process(COMMAND ${NCOUT_NF_CONFIG} --flibs
                          OUTPUT_VARIABLE _nf_flibs OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
          separate_arguments(_ncout_nc_libs UNIX_COMMAND "${_nf_flibs}")
        endif()
      endif()
    endif()
  endif()
endif()
if (NOT NCOUT_NETCDF_FROM)
  message(FATAL_ERROR "canam_ncout: no netCDF-Fortran module (netcdf.mod) usable by ${CMAKE_Fortran_COMPILER}. "
                      "Load the netCDF environment, or set NETCDF_FORTRAN_INCLUDE_DIR "
                      "(and NETCDF_FORTRAN_LIBRARIES if needed).")
endif()
if (NETCDF_FORTRAN_LIBRARIES)
  set(_ncout_nc_libs ${NETCDF_FORTRAN_LIBRARIES})
elseif (NOT _ncout_nc_libs)
  set(_ncout_nc_libs netcdff netcdf)
endif()

# Quantization (nf90_def_var_quantize) needs netCDF-Fortran 4.6 or later: detect it
# from the module that was chosen rather than from a version number.
ncout_probe(NCOUT_NETCDF_QUANTIZE_OK "${_ncout_probe_quantize}" "${_ncout_nc_incdir}")
option(NCOUT_HAVE_QUANTIZE "Compile in netCDF quantization (needs netCDF-Fortran >= 4.6)" ${NCOUT_NETCDF_QUANTIZE_OK})
if (NCOUT_HAVE_QUANTIZE AND NOT NCOUT_NETCDF_QUANTIZE_OK)
  message(FATAL_ERROR "canam_ncout: NCOUT_HAVE_QUANTIZE is ON, but this netCDF-Fortran has no nf90_def_var_quantize")
endif()
message(STATUS "canam_ncout: netCDF-Fortran from ${NCOUT_NETCDF_FROM}; link: ${_ncout_nc_libs}; "
               "quantization ${NCOUT_HAVE_QUANTIZE}")

add_library(canam_ncout STATIC
  canam_ncout_util_mod.F90
  canam_regrid_weights_mod.F90
  canam_ncout_writer_mod.F90
)
set_target_properties(canam_ncout PROPERTIES
  Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules)
target_include_directories(canam_ncout PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/modules>)
if (_ncout_nc_incdir)
  target_include_directories(canam_ncout PUBLIC ${_ncout_nc_incdir})
endif()
if (NCOUT_HAVE_QUANTIZE)
  target_compile_definitions(canam_ncout PRIVATE NCOUT_HAVE_QUANTIZE)
endif()
target_link_libraries(canam_ncout PUBLIC ${_ncout_nc_libs})
if (TARGET OpenMP::OpenMP_Fortran)
  target_link_libraries(canam_ncout PUBLIC OpenMP::OpenMP_Fortran)
endif()

if (NCOUT_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
