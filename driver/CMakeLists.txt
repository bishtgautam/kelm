# Driver executables

# --- C++ driver ---
add_executable(elmxx_driver driver.cpp)
target_link_libraries(elmxx_driver
    PRIVATE
    elmxx
    Kokkos::kokkos
    MPI::MPI_C
    MPI::MPI_CXX
)
target_include_directories(elmxx_driver
    PRIVATE
    ${CMAKE_SOURCE_DIR}/include
)
set_source_files_properties(driver.cpp PROPERTIES LANGUAGE CXX)
install(TARGETS elmxx_driver DESTINATION bin)

# --- Fortran driver ---
add_executable(elmxx_driver_f driver_f.F90)
target_link_libraries(elmxx_driver_f
    PRIVATE
    elmxx_fortran
    elmxx
    Kokkos::kokkos
    MPI::MPI_Fortran
    MPI::MPI_CXX
)
target_include_directories(elmxx_driver_f
    PRIVATE
    ${CMAKE_BINARY_DIR}/mod
    ${CMAKE_SOURCE_DIR}/include/finclude
)
install(TARGETS elmxx_driver_f DESTINATION bin)
