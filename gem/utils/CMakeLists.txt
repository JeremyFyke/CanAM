message(STATUS "Generating CanAMg post-prcoessing utility binary Makefile")

find_package(MPI)
if (MPI_FOUND)
   set(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER})
   set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${MPI_COMPILER_FLAGS}")
endif()

file(GLOB F_FILES *.F90)

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules )

# Set ESMF locations
set(ESMF_INCLUDE_DIRS
    /home/scrd102/canesm_libs/esmf/ESMF_8_1_1/include
    /home/scrd102/canesm_libs/esmf/ESMF_8_1_1/mod)
include_directories(${ESMF_INCLUDE_DIRS})
set(ESMF_LIBRARY_DIRS
    /home/scrd102/canesm_libs/esmf/ESMF_8_1_1/lib)
set(CANDIAG_LIBRARY_DIRS
    /home/scrd102/canesm_libs/cccma/v6.0.0-2d9dcd/CanESM/CanDIAG/build/lib32)
link_directories(${ESMF_LIBRARY_DIRS} ${CANDIAG_LIBRARY_DIRS})

#set_source_files_properties(${CANAM_F_FILES} PROPERTIES COMPILE_FLAGS "-g -C -init=snan -init=arrays")
#set_source_files_properties(${CLASSIC_F_FILES} PROPERTIES COMPILE_OPTIONS "-nostand")

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules )

add_executable(canam_fst2nc ${F_FILES})
target_link_libraries(canam_fst2nc PUBLIC
   vgrid::vgrid
   rmn::rmn
   OpenMP::OpenMP_Fortran
   MPI::MPI_Fortran
   esmf netcdff netcdf hdf5hl_fortran hdf5_hl hdf5_fortran hdf5 dl m z curl candiag
   ${NETCDF_LIBRARIES}
)

install(TARGETS canam_fst2nc RUNTIME DESTINATION bin)
