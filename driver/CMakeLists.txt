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

# --- C wrapper for DiagnosticReader (used by Fortran driver) ---
add_library(elmxx_diagreader_c STATIC DiagReaderC.cpp)
target_include_directories(elmxx_diagreader_c
    PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}   # DiagnosticReader.h, DiagReaderC.h
    ${CMAKE_SOURCE_DIR}/include
)
target_link_libraries(elmxx_diagreader_c
    PRIVATE
    Kokkos::kokkos
)
set_source_files_properties(DiagReaderC.cpp PROPERTIES LANGUAGE CXX)

# --- Fortran driver ---
add_executable(elmxx_driver_f driver_f.F90)
target_link_libraries(elmxx_driver_f
    PRIVATE
    elmxx_diagreader_c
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
# ELMxxCallA expands onto a single line that can exceed gfortran's default
# 132-column free-form limit; lift the limit for GNU Fortran.
target_compile_options(elmxx_driver_f
    PRIVATE
    $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-ffree-line-length-none>
)
install(TARGETS elmxx_driver_f DESTINATION bin)
