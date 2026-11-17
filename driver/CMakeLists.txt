# Driver executables

# --- C++ driver ---
add_executable(kelm_driver driver.cpp)
target_link_libraries(kelm_driver
    PRIVATE
    kelm
    Kokkos::kokkos
    MPI::MPI_C
    MPI::MPI_CXX
)
target_include_directories(kelm_driver
    PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/src
)
set_source_files_properties(driver.cpp PROPERTIES LANGUAGE CXX)
install(TARGETS kelm_driver DESTINATION bin)

# --- C wrapper for DiagnosticReader (used by Fortran driver) ---
add_library(kelm_diagreader_c STATIC DiagReaderC.cpp)
target_include_directories(kelm_diagreader_c
    PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}   # DiagReaderC.h
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/src     # utils/DiagnosticReader.h, main/Topology.h
)
target_link_libraries(kelm_diagreader_c
    PRIVATE
    Kokkos::kokkos
)
set_source_files_properties(DiagReaderC.cpp PROPERTIES LANGUAGE CXX)

# --- Fortran driver ---
add_executable(kelm_driver_f driver_f.F90)
# Some macro-expanded lines exceed gfortran's 132-column free-form limit.
target_compile_options(kelm_driver_f PRIVATE
    $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-none>)
target_link_libraries(kelm_driver_f
    PRIVATE
    kelm_diagreader_c
    kelm_fortran
    kelm
    Kokkos::kokkos
    MPI::MPI_Fortran
    MPI::MPI_CXX
)
target_include_directories(kelm_driver_f
    PRIVATE
    ${PROJECT_BINARY_DIR}/mod
    ${PROJECT_SOURCE_DIR}/include/finclude
)
install(TARGETS kelm_driver_f DESTINATION bin)
