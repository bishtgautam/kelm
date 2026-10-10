set(ELMXX_SOURCES
    main/ELMxx.cpp
    main/ELMxxSharedKernels.cpp
    main/ELMxxSetters.cpp
    utils/KokkosWrappers.cpp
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
