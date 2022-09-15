message(STATUS "(EC) Generating cccmaphy libraries Makefile")

find_package(MPI)
if (MPI_FOUND)
   set(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER})
endif()

# get sources files
file(GLOB_RECURSE F_FILES glue/*.F90 physics/*.F90 gem/interface/*.F90 external/COSP/*.F external/PAM/*.F90 external/CanCPL_open/*.F90 physics/atmosphere/clouds/isccp_simulator/*.f)

# A cancpl source files
if (WITH_CANCPL)
    file(GLOB CANCPL_F_FILES ${CANCPL_SRC_LOCATION}/*.F90)
    list(APPEND F_FILES ${CANCPL_F_FILES})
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
add_dependencies(cccmaphy cccmaphy_cpl ${PROJECT_NAME}_build_info)

file(GLOB CANCPL_INTERFACE_F_FILES gem/interface/cpl/*.F90)
add_library(cccmaphy_cpl STATIC ${CANCPL_INTERFACE_F_FILES})
if (WITH_CANCPL)
    target_sources(cccmaphy_cpl PRIVATE ${CANCPL_F_FILES})
endif()
add_dependencies(cccmaphy_cpl ${PROJECT_NAME}_build_info)

install(TARGETS cccmaphy cccmaphy DESTINATION lib)
install(TARGETS cccmaphy_cpl cccmaphy_cpl DESTINATION lib)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/ DESTINATION include)
