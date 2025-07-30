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
    /home/sts000/hall7/ESMF/esmf-8.8.0/mod/modO/Linux.intel.64.intelmpi.default)
include_directories(${ESMF_INCLUDE_DIRS})
set(ESMF_LIBRARY_DIRS
    /home/scrd102/canesm_libs/esmf/ESMF_8_1_1/lib)
set(CANDIAG_LIBRARY_DIRS
    /home/sts000/hall7/ESMF/esmf-8.8.0/lib/libO/Linux.intel.64.intelmpi.default)
link_directories(${ESMF_LIBRARY_DIRS})

#set_source_files_properties(${CANAM_F_FILES} PROPERTIES COMPILE_FLAGS "-g -C -init=snan -init=arrays")
#set_source_files_properties(${CLASSIC_F_FILES} PROPERTIES COMPILE_OPTIONS "-nostand")

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules )

add_library(candiag STATIC
    ../../../CanDIAG/lssub/comm/io/nc4to8.f
    ../../../CanDIAG/lssub/comm/io/recup2.f
    ../../../CanDIAG/lssub/comm/io/newunit.f
    ../../../CanDIAG/lssub/comm/io/setlab.f
    ../../../CanDIAG/lssub/comm/io/putfld2.f
    ../../../CanDIAG/lssub/comm/io/lendian.f
    ../../../CanDIAG/lssub/comm/io/inteflt.f
    ../../../CanDIAG/lssub/comm/io/recget.f
    ../../../CanDIAG/lssub/comm/io/me32o64.f
    ../../../CanDIAG/lssub/comm/io/recpk2.f
    ../../../CanDIAG/lssub/comm/io/lblchk.f
    ../../../CanDIAG/lssub/comm/io/decodr2.f
    ../../../CanDIAG/lssub/comm/io/paccrn.f
    ../../../CanDIAG/lssub/comm/io/ieeeup.f
    ../../../CanDIAG/lssub/comm/io/sbytesb.f
    ../../../CanDIAG/lssub/comm/io/gbytesb.f
    ../../../CanDIAG/lssub/comm/io/reverse.f
    ../../../CanDIAG/lssub/comm/io/rdskip.f
    ../../../CanDIAG/lssub/comm/io/bf1i64b.f
    ../../../CanDIAG/lssub/comm/io/bf1bi64.f
    ../../../CanDIAG/lssub/comm/io/bf2i64b.f
    ../../../CanDIAG/lssub/comm/io/bf2bi64.f
    ../../../CanDIAG/lssub/comm/io/cf1i64c.f
    ../../../CanDIAG/lssub/comm/io/cf1ci64.f
    ../../../CanDIAG/lssub/comm/io/encodr2.f
    ../../../CanDIAG/lssub/comm/io/ieeepk.f
    ../../../CanDIAG/lssub/comm/io/rdbuf.f
    ../../../CanDIAG/lssub/comm/io/recput.f
    ../../../CanDIAG/lssub/comm/io/prtlab.f
    ../../../CanDIAG/lssub/comm/io/wrtbuf.f
    ../../../CanDIAG/lssub/comm/gen/xit.f
)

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
