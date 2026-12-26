# Unit tests
include_directories(${PROJECT_SOURCE_DIR}/include)
include_directories(${PROJECT_SOURCE_DIR}/src)
include_directories(${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest)

# Find threading library for gtest
find_package(Threads REQUIRED)

# Build gtest from source (included with Kokkos)
add_library(gtest STATIC
    ${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest/gtest-all.cc
)
target_include_directories(gtest PUBLIC
    ${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest
)
target_link_libraries(gtest PUBLIC
    Threads::Threads
)

# Test executable for basic create/destroy
add_executable(test_kelm_basic
    test_create_destroy.cpp
)

target_link_libraries(test_kelm_basic
    kelm
    kokkoscore
    gtest
)

# Register the test with CTest
add_test(NAME kELMBasicTests COMMAND test_kelm_basic)

# Test executable for SurfaceRadiation kernel
add_executable(test_surface_radiation
    test_surface_radiation.cpp
)

target_link_libraries(test_surface_radiation
    kelm
    kokkoscore
    gtest
)

add_test(NAME SurfaceRadiationTests COMMAND test_surface_radiation)

# Test executable for the photosynthesis forcing terms (t10 running mean)
add_executable(test_photosyn_forcing
    test_photosyn_forcing.cpp
)

target_link_libraries(test_photosyn_forcing
    kelm
    kokkoscore
    gtest
)

add_test(NAME PhotosynForcingTests COMMAND test_photosyn_forcing)

# Test executable for transient land use (patch weights in time)
add_executable(test_dyn_subgrid
    test_dyn_subgrid.cpp
)

target_link_libraries(test_dyn_subgrid
    kelm
    kokkoscore
    gtest
)

add_test(NAME DynSubgridTests COMMAND test_dyn_subgrid)

# Test executable for the frozen-soil pieces of the Richards solve
add_executable(test_soil_water_movement
    test_soil_water_movement.cpp
)

target_link_libraries(test_soil_water_movement
    kelm
    kokkoscore
    gtest
)

add_test(NAME SoilWaterMovementTests COMMAND test_soil_water_movement)

# Test executable for UrbanRadiation kernel
add_executable(test_urban_radiation
    test_urban_radiation.cpp
)

target_link_libraries(test_urban_radiation
    kelm
    kokkoscore
    gtest
)

add_test(NAME UrbanRadiationTests COMMAND test_urban_radiation)

# Test executable for CanopyHydrology kernel
add_executable(test_canopy_hydrology
    test_canopy_hydrology.cpp
)

target_link_libraries(test_canopy_hydrology
    kelm
    kokkoscore
    gtest
)

add_test(NAME CanopyHydrologyTests COMMAND test_canopy_hydrology)

# Test executable for CanopySunShadeFractions kernel
add_executable(test_canopy_sun_shade_fractions
    test_canopy_sun_shade_fractions.cpp
)

target_link_libraries(test_canopy_sun_shade_fractions
    kelm
    kokkoscore
    gtest
)

add_test(NAME CanopySunShadeFractionsTests COMMAND test_canopy_sun_shade_fractions)

# Test executable for CanopyTemperature kernel
add_executable(test_canopy_temperature
    test_canopy_temperature.cpp
)

target_link_libraries(test_canopy_temperature
    kelm
    kokkoscore
    gtest
)

add_test(NAME CanopyTemperatureTests COMMAND test_canopy_temperature)

# Test executable for MoninObukhov shared header
add_executable(test_monin_obukhov
    test_monin_obukhov.cpp
)

target_link_libraries(test_monin_obukhov
    kelm
    kokkoscore
    gtest
)

add_test(NAME MoninObukhovTests COMMAND test_monin_obukhov)

# Test executable for BareGroundFluxes kernel
add_executable(test_bare_ground_fluxes
    test_bare_ground_fluxes.cpp
)

target_link_libraries(test_bare_ground_fluxes
    kelm
    kokkoscore
    gtest
)

add_test(NAME BareGroundFluxesTests COMMAND test_bare_ground_fluxes)

# Test executable for CanopyFluxes kernel
add_executable(test_canopy_fluxes
    test_canopy_fluxes.cpp
)

target_link_libraries(test_canopy_fluxes
    kelm
    kokkoscore
    gtest
)

add_test(NAME CanopyFluxesTests COMMAND test_canopy_fluxes)

# Test executable for UrbanFluxes kernel
add_executable(test_urban_fluxes
    test_urban_fluxes.cpp
)

target_link_libraries(test_urban_fluxes
    kelm
    kokkoscore
    gtest
)

add_test(NAME UrbanFluxesTests COMMAND test_urban_fluxes)

# Multi-layer snowpack through the public entry point (G8)
add_executable(test_snow_multilayer
    test_snow_multilayer.cpp
)

target_link_libraries(test_snow_multilayer
    kelm
    kokkoscore
    gtest
)

add_test(NAME SnowMultilayerTests COMMAND test_snow_multilayer)

# Snow index conventions (H7 <-> ELM order). No ELM binary needed.
add_executable(test_snow_conventions
    test_snow_conventions.cpp
)

target_link_libraries(test_snow_conventions
    kelm
    kokkoscore
    gtest
)

add_test(NAME SnowConventionTests COMMAND test_snow_conventions)

# ELM's MODAL_AER treatment of carbon in snow (kelm_modal_aer), on and off
add_executable(test_modal_aer
    test_modal_aer.cpp
)

target_link_libraries(test_modal_aer
    kelm
    kokkoscore
    gtest
)

add_test(NAME ModalAerTests COMMAND test_modal_aer)

# TOP sub-grid topographic solar radiation: factors vs ELM, energy
# conservation, identity when off
add_executable(test_surface_albedo_top
    test_surface_albedo_top.cpp
)

target_link_libraries(test_surface_albedo_top
    kelm
    kokkoscore
    gtest
)

add_test(NAME SurfaceAlbedoTopTests COMMAND test_surface_albedo_top)

# fineTOP forcing adjustment, cosinc and solar azimuth vs ELM
add_executable(test_topographic_radiation
    test_topographic_radiation.cpp
)

target_link_libraries(test_topographic_radiation
    kelm
    kokkoscore
    gtest
)

add_test(NAME TopographicRadiationTests COMMAND test_topographic_radiation)

# Test executable for the history-output registry
add_executable(test_history
    test_history.cpp
)

target_link_libraries(test_history
    kelm
    kokkoscore
    gtest
)

add_test(NAME HistoryTests COMMAND test_history)

# Restart field registry (Stage 6): round-trip of every persistent view
add_executable(test_restart_registry
    test_restart_registry.cpp
)

target_link_libraries(test_restart_registry
    kelm
    kokkoscore
    gtest
)

add_test(NAME RestartRegistryTests COMMAND test_restart_registry)

# The registry's field list is generated from the container headers; fail if
# a view was added or removed without regenerating it.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
    add_test(NAME RestartRegistrySync
             COMMAND ${Python3_EXECUTABLE}
                     ${PROJECT_SOURCE_DIR}/tools/gen_restart_registry.py --check)
    # CNZero's list is generated from ELM's *_SetValues: fail if ELM or the
    # BGC containers changed without regenerating it. Needs the E3SM tree.
    set(KELM_ELM_SRC ${PROJECT_SOURCE_DIR}/../../../elm/src)
    if(EXISTS ${KELM_ELM_SRC}/data_types/ColumnDataType.F90)
        add_test(NAME BgcCNZeroSync
                 COMMAND ${Python3_EXECUTABLE}
                         ${PROJECT_SOURCE_DIR}/tools/gen_bgc_cnzero.py --elm ${KELM_ELM_SRC} --check)
        # The BGC history list is generated from ELM's hist_addfld calls
        # through CNZero.inc's labels: fail if either changed without it.
        add_test(NAME BgcHistorySync
                 COMMAND ${Python3_EXECUTABLE}
                         ${PROJECT_SOURCE_DIR}/tools/gen_bgc_history.py --elm ${KELM_ELM_SRC} --check)
    endif()
endif()

# Test executable for the BalanceCheck prerequisites (BeginColWaterBalance)
add_executable(test_balance_prereq
    test_balance_prereq.cpp
)

target_link_libraries(test_balance_prereq
    kelm
    kokkoscore
    gtest
)

add_test(NAME BalancePrereqTests COMMAND test_balance_prereq)

add_executable(test_snow_balance
    test_snow_balance.cpp
)

target_link_libraries(test_snow_balance
    kelm
    kokkoscore
    gtest
)

add_test(NAME SnowBalanceTests COMMAND test_snow_balance)

# Lake surface on the coupled path (Stage 6.5): the lake kernels stepped on
# persistent lakeCol state, seeded through the registry
add_executable(test_lake_surface
    test_lake_surface.cpp
)

target_link_libraries(test_lake_surface
    kelm
    kokkoscore
    gtest
)

add_test(NAME LakeSurfaceTests COMMAND test_lake_surface)

# Glacier surface on the coupled path (glacier plan, G1/G3): the glacier
# stages stepped on persistent glacier state, seeded through the registry
add_executable(test_glacier_surface
    test_glacier_surface.cpp
)

target_link_libraries(test_glacier_surface
    kelm
    kokkoscore
    gtest
)

add_test(NAME GlacierSurfaceTests COMMAND test_glacier_surface)

# BGC history (B10): registration after kELMAllocateBgc, SP unchanged,
# sliced pool/transition sources, and the ELM h0 reference list.
add_executable(test_bgc_history
    test_bgc_history.cpp
)

target_link_libraries(test_bgc_history
    kelm
    kokkoscore
    gtest
)
target_compile_definitions(test_bgc_history PRIVATE
    KELM_BGC_H0_FIELDS="${PROJECT_SOURCE_DIR}/tools/bgc_h0_fields.txt"
    KELM_BGC_HISTORY_INC="${PROJECT_SOURCE_DIR}/src/main/BgcHistory.inc")

add_test(NAME BgcHistoryTests COMMAND test_bgc_history)

# Balance errors against ELM's warning and stop limits
add_executable(test_balance_stop
    test_balance_stop.cpp
)

target_link_libraries(test_balance_stop
    kelm
    kokkoscore
    gtest
)

add_test(NAME BalanceStopTests COMMAND test_balance_stop)
