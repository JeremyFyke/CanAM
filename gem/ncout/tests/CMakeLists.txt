# Unit tests of canam_ncout (synthetic grids; no ESMF, librmn or MPI needed)
add_executable(test_canam_ncout test_canam_ncout.F90)
target_link_libraries(test_canam_ncout PRIVATE canam_ncout)
add_test(NAME canam_ncout_unit_tests
         COMMAND test_canam_ncout
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(canam_ncout_unit_tests PROPERTIES ENVIRONMENT "NCOUT_TEST_VAR=xy z")

# Error paths: each case must stop through ncout_abort with the given message
add_executable(test_ncout_abort test_ncout_abort.F90)
target_link_libraries(test_ncout_abort PRIVATE canam_ncout)
foreach(case_and_message
        "plane_earlier|plane is earlier than the last record"
        "level_twice|level written twice in one record: 2"
        "level_range|level 4 outside 1..3"
        "bounds_differ|time bounds differ from those of the record"
        "record_earlier|records must be written in increasing time"
        "dlev_plev|cannot be on pressure levels and on the diagnostic level"
        "token_plev|level token cannot be combined with plev or dlev"
        "token_chars|level token must hold only letters and digits"
        "bad_vertices|corners must have shape"
        "weight_range|weights must be between 0 and 1"
        "height_axis|cannot have a level axis"
        "bad_date|day out of range for the month"
        "env_unset|environment variable NCOUT_TEST_UNSET_VARIABLE .* is not set or empty"
        "env_brace|no closing brace after")
  string(REPLACE "|" ";" parts "${case_and_message}")
  list(GET parts 0 case_name)
  list(GET parts 1 message)
  add_test(NAME canam_ncout_abort_${case_name}
           COMMAND test_ncout_abort ${case_name}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(canam_ncout_abort_${case_name} PROPERTIES
                       PASS_REGULAR_EXPRESSION "canam_ncout FATAL: .*${message}")
endforeach()
