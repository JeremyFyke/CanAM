message(STATUS "(EC) Generating r.date Makefile")

add_executable(r.date r.date.c)
target_link_libraries(r.date PRIVATE rmn::rmn)

install(TARGETS r.date RUNTIME DESTINATION bin)
