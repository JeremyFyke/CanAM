message(STATUS "(EC) Generating cccmaphy libraries Makefile")

find_package(MPI)
if (MPI_FOUND)
   set(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER})
endif()

file(GLOB_RECURSE F_FILES glue/*.F90 physics/*.F90 gem/interface/*.F90 external/COSP/*.F external/PAM/*.F90 external/CanCPL_open/*.F90 physics/atmosphere/clouds/isccp_simulator/*.f)
list(FILTER F_FILES EXCLUDE REGEX "glue/physics_io/*" )

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules )

add_library(cccmaphy STATIC ${F_FILES})
target_include_directories(cccmaphy PRIVATE
  glue
  gem/include
  gem/interface/wrapper
  ${CMAKE_CURRENT_SOURCE_DIR}/../include
  ${modelutils_INCLUDE_DIRS}
  ${modelutils_MODULES_DIR}
  ${vgrid_INCLUDE_DIRS}
  ${tdpack_INCLUDE_DIRS}
  ${rmn_INCLUDE_DIRS}
  )

set_target_properties(cccmaphy PROPERTIES VERSION ${PROJECT_VERSION} )
add_dependencies(cccmaphy cccmaphy_cpl ${PROJECT_NAME}_build_info)

#file(GLOB F_CPL_ITF_FILES gem/interface/cpl/*.F90)
#add_library(cccmaphy_cpl STATIC ${F_CPL_ITF_FILES})
add_library(cccmaphy_cpl STATIC
   external/CanCPL/com_cpl.F90
   external/CanCPL/mpi_types.F90
   gem/interface/cpl/cpl_mod.F90
   gem/interface/cpl/cpl_gem_mod.F90
   gem/interface/cpl/cpl_gem_init.F90
   gem/interface/cpl/cpl_itf.F90
  )
add_dependencies(cccmaphy_cpl ${PROJECT_NAME}_build_info)
target_include_directories(cccmaphy_cpl PRIVATE
  ${modelutils_INCLUDE_DIRS}
  ${modelutils_MODULES_DIR}
  ${tdpack_INCLUDE_DIRS}
  )
