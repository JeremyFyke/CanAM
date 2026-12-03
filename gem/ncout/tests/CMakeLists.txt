# Unit tests of canam_ncout (synthetic grids; no ESMF, librmn or MPI needed)
add_executable(test_canam_ncout test_canam_ncout.F90)
target_link_libraries(test_canam_ncout PRIVATE canam_ncout)
add_test(NAME canam_ncout_unit_tests
         COMMAND test_canam_ncout
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
