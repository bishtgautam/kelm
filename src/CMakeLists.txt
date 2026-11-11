set(ELMXX_SOURCES
    main/ELMxx.cpp
    main/ELMxxSharedKernels.cpp
    main/ELMxxSetters.cpp
    utils/KokkosWrappers.cpp
    utils/Timers.cpp
    biogeophys/SurfaceRadiation.cpp
    biogeophys/UrbanRadiation.cpp
    biogeophys/UrbanAlbedo.cpp
    biogeophys/CanopyHydrology.cpp
    biogeophys/SnowHydrology.cpp
    biogeophys/CanopySunShadeFractions.cpp
    biogeophys/CanopyTemperature.cpp
    biogeophys/BareGroundFluxes.cpp
    biogeophys/CanopyFluxes.cpp
    biogeophys/UrbanFluxes.cpp
    main/History.cpp
    main/Restart.cpp
    main/ELMxxLake.cpp
    main/ELMxxUrban.cpp
)

set(ELMXX_FORTRAN_SOURCES
    ${PROJECT_SOURCE_DIR}/include/elmxx_mod.F90
    f90-mod/ELMxxKokkos.F90
)

# --- C++ library ---
add_library(elmxx STATIC ${ELMXX_SOURCES})
target_link_libraries(elmxx PUBLIC Kokkos::kokkos)
target_include_directories(elmxx
    PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
    PRIVATE
    ${PROJECT_SOURCE_DIR}/src
)
target_compile_features(elmxx PUBLIC cxx_std_17)

# Timers (utils/Timers.h). A host model that has Pacer and GPTL passes their
# locations; E3SM does (components/cmake/build_model.cmake). Without them the
# timers compile to no-ops, which is what the standalone build gets.
#   ELMXX_PACER_DIR         directory holding Pacer.h and Pacer.cpp
#   ELMXX_GPTL_INCLUDE_DIRS directories holding gptl.h
if (ELMXX_PACER_DIR)
    if (NOT EXISTS "${ELMXX_PACER_DIR}/Pacer.cpp")
        message(FATAL_ERROR "ELMXX_PACER_DIR=${ELMXX_PACER_DIR} holds no Pacer.cpp")
    endif()
    message(STATUS "ELMxx: timers through Pacer at ${ELMXX_PACER_DIR}")
    target_sources(elmxx PRIVATE "${ELMXX_PACER_DIR}/Pacer.cpp")
    # HAVE_MPI makes gptl.h declare its MPI_Comm prototypes, matching how
    # E3SM builds GPTL. Without it they take int, which compiles with MPICH
    # (MPI_Comm is an int) but not with OpenMPI (MPI_Comm is a pointer).
    target_compile_definitions(elmxx PRIVATE ELMXX_HAVE_PACER PACER_HAVE_KOKKOS HAVE_MPI)
    target_include_directories(elmxx PRIVATE "${ELMXX_PACER_DIR}" ${ELMXX_GPTL_INCLUDE_DIRS})
    target_link_libraries(elmxx PRIVATE MPI::MPI_CXX)
else()
    message(STATUS "ELMxx: no ELMXX_PACER_DIR, the C++ timers are no-ops")
endif()

# --- Fortran interface library ---
add_library(elmxx_fortran STATIC ${ELMXX_FORTRAN_SOURCES})
set_target_properties(elmxx_fortran PROPERTIES
    Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/mod
)

# --- Install rules ---
install(TARGETS elmxx elmxx_fortran
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
)
install(FILES ${PROJECT_SOURCE_DIR}/include/ELMxx.h DESTINATION include)
install(FILES ${PROJECT_SOURCE_DIR}/include/ELMxxMacros.h DESTINATION include)
install(DIRECTORY ${PROJECT_BINARY_DIR}/mod/ DESTINATION include/mod)
