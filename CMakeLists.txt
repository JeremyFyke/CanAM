message(STATUS "(EC) Generating cccmaphy libraries Makefile")

find_package(MPI)
if (MPI_FOUND)
   set(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER})
endif()

# get sources files
file(GLOB_RECURSE F_FILES glue/*.F90 physics/*.F90 gem/interface/*.F90 external/COSP/*.F external/PAM/*.F90 external/CanCPL_open/*.F90 physics/atmosphere/clouds/isccp_simulator/*.f)

# A cancpl source files
if (WITH_CANCPL)
    # get coupler source files
    set(CANCPL_F_FILES
            external/CanCPL/com_cpl.F90
            external/CanCPL/mpi_types.F90
            external/CanCPL/cpl_gem.F90)
    file(GLOB CANCPL_INTERFACE_F_FILES gem/interface/cpl/*.F90)
    list(APPEND F_FILES ${CANCPL_F_FILES} ${CANCPL_INTERFACE_F_FILES})
else()
    # use interface stubs
    file(GLOB CANCPL_INTERFACE_F_FILES gem/interface/cpl/stubs/*.F90)
    list(APPEND F_FILES ${CANCPL_INTERFACE_F_FILES})
endif()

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
  ${VGRID_INCLUDE_DIR}
  ${tdpack_INCLUDE_DIRS}
  )

set_target_properties(cccmaphy PROPERTIES VERSION ${PROJECT_VERSION} )

install(TARGETS cccmaphy cccmaphy DESTINATION lib)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/ DESTINATION include)
