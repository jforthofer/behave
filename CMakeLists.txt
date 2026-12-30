
# ****************************************************************************/
# This is set to 2.8.11 to use the target_link_libraries command. In CMake 
# 2.8.11 and later versions, this command automatically adds appropriate 
# include directories, compile definitions, the position-independent-code flag, 
# and links to the qtmain.lib library on Windows.
# *****************************************************************************

CMAKE_MINIMUM_REQUIRED(VERSION 3.5.0)

# Make use of c++14
SET(CMAKE_CXX_STANDARD 14)

PROJECT(behave)

# optional test executable
OPTION(TEST_BEHAVE "Enable Testing" ON)
OPTION(TEST_MORTALITY "Enable Mortality Testing" ON)

# optional stand-alone executables
OPTION(EXAMPLE_APP "Example client application" ON)
OPTION(RAWS_BATCH "Enable Behave RAWS Data Batch Reader" OFF)
OPTION(COMPUTE_SPOT_PILE "Build pile spot fire distance calculator" OFF)
OPTION(COMPUTE_SPOT_SURFACE "Build surface spot fire distance calculator" OFF)
OPTION(COMPUTE_SPOT_TORCHING_TREES "Build torching tree spot fire distance calculator" OFF)

IF(TEST_BEHAVE)
    ADD_DEFINITIONS(-DTEST_BEHAVE)
ENDIF()

IF(TEST_MORTALITY)
    ADD_DEFINITIONS(-DTEST_MORTALITY)
ENDIF()

IF(EXAMPLE_APP)
    ADD_DEFINITIONS(-DEXAMPLE_APP)
ENDIF()

IF(RAWS_BATCH)
    ADD_DEFINITIONS(-DRAWS_BATCH)
ENDIF()

IF(COMPUTE_SPOT_PILE)
    ADD_DEFINITIONS(-DCOMPUTE_SPOT_PILE)
ENDIF()

IF(COMPUTE_SPOT_SURFACE)
    ADD_DEFINITIONS(-DCOMPUTE_SPOT_SURFACE)
ENDIF()

IF(COMPUTE_SPOT_TORCHING_TREES)
    ADD_DEFINITIONS(-DCOMPUTE_SPOT_TORCHING_TREES)
ENDIF()

SET(SOURCE
    src/behave/behaveGrid.cpp
    src/behave/gridSpread.cpp
    src/behave/gridFuelMoisture.cpp
    src/behave/behaveRun.cpp
    src/behave/behaveUnits.cpp
    src/behave/canopy_coefficient_table.cpp
    src/behave/chaparralFuel.cpp
    src/behave/Contain.cpp
    src/behave/ContainAdapter.cpp
    src/behave/ContainForce.cpp
    src/behave/ContainForceAdapter.cpp
    src/behave/ContainResource.cpp
    src/behave/ContainSim.cpp
    src/behave/crown.cpp
    src/behave/crownInputs.cpp
    src/behave/fineDeadFuelMoistureTool.cpp
    src/behave/fireSize.cpp
    src/behave/fuelModels.cpp
    src/behave/ignite.cpp
    src/behave/igniteInputs.cpp
    src/behave/moistureScenarios.cpp
    src/behave/mortality.cpp
    src/behave/mortality_equation_table.cpp
    src/behave/mortality_inputs.cpp
    src/behave/newext.cpp
    src/behave/palmettoGallberry.cpp
    src/behave/randfuel.cpp
    src/behave/randthread.cpp
    src/behave/relativeHumidity.cpp
    src/behave/safety.cpp
    src/behave/safeSeparationDistanceCalculator.cpp
    src/behave/slopeTool.cpp
    src/behave/species_master_table.cpp
    src/behave/spot.cpp
    src/behave/spotInputs.cpp
    src/behave/surface.cpp
    src/behave/surfaceFireReactionIntensity.cpp
    src/behave/surfaceFuelbedIntermediates.cpp
    src/behave/surfaceInputs.cpp
    src/behave/surfaceFire.cpp
    src/behave/surfaceTwoFuelModels.cpp
    src/behave/westernAspen.cpp
    src/behave/windAdjustmentFactor.cpp
    src/behave/windSpeedUtility.cpp
    src/behave/vaporPressureDeficitCalculator.cpp
    src/behave/CrownFirebrandProcessor.cpp)

SET(HEADERS
    src/behave/behaveGrid.h
    src/behave/gridExecution.h
    src/behave/behaveRun.h
    src/behave/behaveUnits.h
    src/behave/canopy_coefficient_table.h
    src/behave/chaparralFuel.h
    src/behave/Contain.h
    src/behave/containEnums.h
    src/behave/ContainAdapter.h
    src/behave/ContainForce.h
    src/behave/ContainForceAdapter.h
    src/behave/ContainResource.h
    src/behave/ContainSim.h
    src/behave/crown.h
    src/behave/crownCompute.h
    src/behave/crownInputs.h
    src/behave/fireSize.h
    src/behave/fuelModels.h
    src/behave/ignite.h
    src/behave/igniteInputs.h
    src/behave/mortality.h
    src/behave/mortality_equation_table.h
    src/behave/mortality_inputs.h
    src/behave/newext.h
    src/behave/palmettoGallberry.h
    src/behave/randfuel.h
    src/behave/randthread.h
    src/behave/relativeHumidity.h
    src/behave/safety.h
    src/behave/safeSeparationDistanceCalculator.h
    src/behave/slopeTool.h
    src/behave/species_master_table.h
    src/behave/spot.h
    src/behave/spotInputs.h
    src/behave/surface.h
    src/behave/surfaceCompute.h
    src/behave/surfaceFireReactionIntensity.h
    src/behave/surfaceFuelbedIntermediates.h
    src/behave/surfaceInputEnums.h
    src/behave/surfaceInputs.h
    src/behave/surfaceFire.h
    src/behave/surfaceTwoFuelModels.h
    src/behave/westernAspen.h
    src/behave/windAdjustmentFactor.h
    src/behave/windSpeedUtility.h
    src/behave/vaporPressureDeficitCalculator.h
    src/behave/CrownFirebrandProcessor.h)

SOURCE_GROUP("Behave Core Source Files" FILES ${SOURCE})
SOURCE_GROUP("Behave Core Header Files" FILES ${HEADERS})

ADD_LIBRARY(behave_core STATIC ${SOURCE} ${HEADERS})
TARGET_INCLUDE_DIRECTORIES(behave_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/behave)

OPTION(BEHAVE_ENABLE_OPENMP "Enable OpenMP grid execution when available" ON)
IF(BEHAVE_ENABLE_OPENMP)
    FIND_PACKAGE(OpenMP QUIET)
    IF(TARGET OpenMP::OpenMP_CXX)
        TARGET_LINK_LIBRARIES(behave_core PRIVATE OpenMP::OpenMP_CXX)
        TARGET_COMPILE_DEFINITIONS(behave_core PRIVATE BEHAVE_HAS_OPENMP)
    ELSE()
        MESSAGE(STATUS "OpenMP C++ target unavailable. Building serial grid only.")
    ENDIF()
ENDIF()

OPTION(BEHAVE_ENABLE_OPENMP_TARGET "Compile OpenMP target kernels for surface and crown" OFF)
IF(BEHAVE_ENABLE_OPENMP_TARGET)
    IF(NOT BEHAVE_ENABLE_OPENMP OR NOT TARGET OpenMP::OpenMP_CXX OR OpenMP_CXX_VERSION VERSION_LESS 4.5)
        MESSAGE(FATAL_ERROR "OpenMP target requires OpenMP C++ 4.5 or newer and BEHAVE_ENABLE_OPENMP=ON")
    ENDIF()
    TARGET_COMPILE_DEFINITIONS(behave_core PRIVATE BEHAVE_OPENMP_TARGET)
ENDIF()

OPTION(BEHAVE_BUILD_GRID_TESTS "Build grid regression tests" ON)
OPTION(BEHAVE_BUILD_BENCHMARKS "Build grid benchmarks" OFF)

FUNCTION(behave_executable name source)
    ADD_EXECUTABLE(${name} ${source})
    TARGET_LINK_LIBRARIES(${name} PRIVATE behave_core)
ENDFUNCTION()

IF(TEST_BEHAVE)
    behave_executable(testBehave src/testBehave/testBehave.cpp)
ENDIF()

IF(TEST_MORTALITY)
    behave_executable(testMortality src/testMortality/mortality_client.cpp)
ENDIF()

IF(EXAMPLE_APP)
    behave_executable(behave src/behave/client.cpp)
ENDIF()

IF(RAWS_BATCH)
    behave_executable(behave-raws-batch src/rawsBatch/behaveRawsBatch.cpp)
ENDIF()

IF(COMPUTE_SPOT_PILE)
    behave_executable(compute_spot_distance_pile src/spotDistancePile/computePileSpottingDistance.cpp)
ENDIF()

IF(COMPUTE_SPOT_SURFACE)
    behave_executable(compute_spot_distance_surface src/spotDistanceSurface/computeSurfaceSpottingDistance.cpp)
ENDIF()

IF(COMPUTE_SPOT_TORCHING_TREES)
    behave_executable(compute_spot_distance_trees src/spotDistanceTorchingTrees/computeTorchingTreesSpottingDistance.cpp)
ENDIF()

IF(BEHAVE_BUILD_GRID_TESTS)
    behave_executable(testGrid src/testGrid/testGrid.cpp)
ENDIF()

IF(BEHAVE_BUILD_BENCHMARKS)
    behave_executable(benchmarkGrid src/benchmarkGrid/benchmarkGrid.cpp)
ENDIF()
