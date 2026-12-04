message(STATUS "(EC) Generating cccmaphy libraries Makefile")

find_package(MPI)
if (MPI_FOUND)
   set(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER})
endif()

file(GLOB_RECURSE CANAM_F_FILES glue/*.F90 physics/*.F90 gem/interface/*.F90 external/COSP/*.F external/PAM/*.F90)
file(GLOB_RECURSE CLASSIC_F_FILES external/CLASSIC/src/base/*.f90 external/CLASSIC/src/base/*.F90)

#set_source_files_properties(${CANAM_F_FILES} PROPERTIES COMPILE_FLAGS "-g -C -init=snan -init=arrays")
set_source_files_properties(${CLASSIC_F_FILES} PROPERTIES COMPILE_OPTIONS "-nostand")

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules )
set(PROJECT_INCLUDE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/gem/include)

add_library(cccmaphy STATIC ${CANAM_F_FILES} ${CLASSIC_F_FILES})

target_compile_definitions(cccmaphy PUBLIC ECCCGEM)

target_include_directories(cccmaphy PUBLIC $<BUILD_INTERFACE:${PROJECT_INCLUDE_DIRECTORY}>)
target_include_directories(cccmaphy PUBLIC $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)

target_include_directories(cccmaphy PRIVATE
  glue
  gem/include
  gem/interface/wrapper
  )

target_link_libraries(cccmaphy PUBLIC
  OpenMP::OpenMP_Fortran
  OpenMP::OpenMP_C
  vgrid::vgrid
  tdpack::tdpack
  modelutils
  cccmaphy_cpl
  )
# Inline netCDF output (gem/interface/io/canam_ncout_model_mod.F90): canam_ncout and
# netCDF-Fortran reach gemdyn's out_ncout through this link line only.
if (TARGET canam_ncout)
  target_link_libraries(cccmaphy PUBLIC canam_ncout)
endif()

set_target_properties(cccmaphy PROPERTIES VERSION ${PROJECT_VERSION} )
add_dependencies(cccmaphy cccmaphy_cpl ${PROJECT_NAME}_build_info)

# Coupler source codes
add_library(cccmaphy_cpl STATIC
   external/CanCPL/strings.F90
   external/CanCPL/com_cpl.F90
   external/CanCPL/mpi_types.F90
   external/CanCPL/cancpl_gem.F90
   external/CanCPL/clip_boundary_values.F90
   gem/interface/cpl/cpl_gem_vars.F90
   gem/interface/cpl/cpl_gem_mod.F90
   gem/interface/cpl/cpl_gem_init.F90
   gem/interface/cpl/cpl_itf.F90
  )
add_dependencies(cccmaphy_cpl ${PROJECT_NAME}_build_info)
target_include_directories(cccmaphy_cpl PUBLIC $<BUILD_INTERFACE:${PROJECT_INCLUDE_DIRECTORY}>)
target_include_directories(cccmaphy_cpl PUBLIC $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>)

target_link_libraries(cccmaphy_cpl PUBLIC modelutils)

install(TARGETS cccmaphy
    LIBRARY       DESTINATION lib
    ARCHIVE       DESTINATION lib)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/ DESTINATION include)
