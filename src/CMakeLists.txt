set(KELM_SOURCES
    main/kELM.cpp
    main/kELMSharedKernels.cpp
    main/kELMSetters.cpp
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
    main/BgcHistory.cpp
    main/Lnd2Atm.cpp
    main/kELMDriver.cpp
    main/kELMBgc.cpp
    main/Restart.cpp
    main/kELMLake.cpp
    main/kELMUrban.cpp
    main/kELMGlacier.cpp
    biogeochem/BgcInputsGather.cpp
    biogeochem/BgcParamsByName.cpp
    biogeochem/DUST.cpp
    biogeochem/EcosystemDyn.cpp
)

set(KELM_FORTRAN_SOURCES
    ${PROJECT_SOURCE_DIR}/include/kelm_mod.F90
    f90-mod/kELMKokkos.F90
)

# --- C++ library ---
add_library(kelm STATIC ${KELM_SOURCES})
# utils/Timers.h includes <mpi.h>, so every consumer of kELM's headers needs
# MPI's include path -- not only builds that pass MPI compiler wrappers.
target_link_libraries(kelm PUBLIC Kokkos::kokkos MPI::MPI_CXX)
target_include_directories(kelm
    PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
    PRIVATE
    ${PROJECT_SOURCE_DIR}/src
)
target_compile_features(kelm PUBLIC cxx_std_17)

# Timers (utils/Timers.h). A host model that has Pacer and GPTL passes their
# locations; E3SM does (components/cmake/build_model.cmake). Without them the
# timers compile to no-ops, which is what the standalone build gets.
#   KELM_PACER_DIR         directory holding Pacer.h and Pacer.cpp
#   KELM_GPTL_INCLUDE_DIRS directories holding gptl.h
if (KELM_PACER_DIR)
    if (NOT EXISTS "${KELM_PACER_DIR}/Pacer.cpp")
        message(FATAL_ERROR "KELM_PACER_DIR=${KELM_PACER_DIR} holds no Pacer.cpp")
    endif()
    message(STATUS "kELM: timers through Pacer at ${KELM_PACER_DIR}")
    target_sources(kelm PRIVATE "${KELM_PACER_DIR}/Pacer.cpp")
    # HAVE_MPI makes gptl.h declare its MPI_Comm prototypes, matching how
    # E3SM builds GPTL. Without it they take int, which compiles with MPICH
    # (MPI_Comm is an int) but not with OpenMPI (MPI_Comm is a pointer).
    target_compile_definitions(kelm PRIVATE KELM_HAVE_PACER PACER_HAVE_KOKKOS HAVE_MPI)
    target_include_directories(kelm PRIVATE "${KELM_PACER_DIR}" ${KELM_GPTL_INCLUDE_DIRS})
else()
    message(STATUS "kELM: no KELM_PACER_DIR, the C++ timers are no-ops")
endif()

# --- Fortran interface library ---
add_library(kelm_fortran STATIC ${KELM_FORTRAN_SOURCES})
set_target_properties(kelm_fortran PROPERTIES
    Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/mod
)

# --- Install rules ---
install(TARGETS kelm kelm_fortran
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
)
install(FILES ${PROJECT_SOURCE_DIR}/include/kELM.h DESTINATION include)
install(FILES ${PROJECT_SOURCE_DIR}/include/kELMMacros.h DESTINATION include)
install(DIRECTORY ${PROJECT_BINARY_DIR}/mod/ DESTINATION include/mod)
