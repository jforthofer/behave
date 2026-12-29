#include "behaveGrid.h"
#include "fuelModels.h"
#include "surface.h"
#include "fineDeadFuelMoistureTool.h"
#include "ignite.h"
#include "ContainAdapter.h"
#include "mortality.h"
#include "spot.h"
#include "safety.h"
#include "slopeTool.h"
#include "vaporPressureDeficitCalculator.h"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

void check(bool pass, const char* message)
{
    if (!pass) throw std::runtime_error(message);
}

void checkNear(double actual, double expected, const char* message)
{
    check(std::abs(actual - expected) < 1e-6, message);
}

void testExtendedSurface(const FuelModels& fuels, const BehaveGrid& grid, ExecutionOptions options)
{
    using Fuel = SurfaceFuelType;
    using Mode = ChaparralFuelLoadInputMode;
    const Fuel types[] = {Fuel::Standard, Fuel::WesternAspen, Fuel::PalmettoGallberry, Fuel::Chaparral,
        Fuel::Chaparral, Fuel::TwoFuel, Fuel::WesternAspen, Fuel::Standard};
    const Mode::ChaparralFuelInputLoadModeEnum modes[] = { {}, {}, {}, Mode::DirectFuelLoad,
        Mode::FuelLoadFromDepthAndChaparralType, {}, {}, {} };
    const int models[] = {3, 3, 3, 3, 3, 3, 6, 3};
    const unsigned char mask[] = {1, 1, 1, 1, 1, 1, 1, 0};
    const double bearings[] = {90, 450, -90, 180, 60, 90, 90, 90};
    SurfaceGridInputs in;
    in.activeMask = mask;
    in.fuelType = types;
    in.fuelModelNumber = 124;
    in.moistureUnits = FractionUnits::Percent;
    in.moistureOneHour = 6;
    in.moistureTenHour = 7;
    in.moistureHundredHour = 8;
    in.moistureLiveHerbaceous = 60;
    in.moistureLiveWoody = 90;
    in.windSpeed = 5;
    in.orientation = WindAndSpreadOrientationMode::RelativeToUpslope;
    in.slope = 30;
    in.slopeUnits = SlopeUnits::Percent;
    in.canopyCover = 0.5;
    in.canopyHeight = 30;
    in.crownRatio = 0.5;
    in.directionOfInterest = bearings;
    in.aspen = {models, 0.5, 10, AspenFireSeverity::Low};
    in.palmetto = {10, 4, 0.5, 50};
    in.chaparral = {modes, ChaparralFuelType::Chamise, 2, 0.25, 0.333};
    in.twoFuel = {1, 0.5};
    double rate[8], vector[8], intensity[8], flame[8], mortality[8];
    CellStatus status[8];
    SurfaceGridOutputs out;
    out.status = status;
    out.spreadRate = rate;
    out.directionalSpreadRate = vector;
    out.directionalFirelineIntensity = intensity;
    out.directionalFlameLength = flame;
    out.aspenMortality = mortality;
    const auto ft = LengthUnits::Feet;
    const auto fraction = FractionUnits::Fraction;
    for (auto mode : {SurfaceFireSpreadDirectionMode::FromPerimeter, SurfaceFireSpreadDirectionMode::FromIgnitionPoint})
    {
        in.directionMode = mode;
        grid.runSurface({2, 4}, in, out, options);
        check(status[6] == CellStatus::InvalidInput && std::isnan(vector[6]), "invalid aspen model");
        check(status[7] == CellStatus::Masked && std::isnan(rate[7]), "masked directional cell");
        for (int i = 0; i < 5; ++i)
        {
            Surface point(fuels);
            point.updateSurfaceInputs(i == 0 ? 124 : 0, 6, 7, 8, 60, 90, in.moistureUnits, 5,
                in.windSpeedUnits, in.windHeight, 0, in.orientation, 30, in.slopeUnits, 0, 0.5, fraction,
                30, ft, 0.5, fraction);
            if (i == 1)
            {
                point.setIsUsingWesternAspen(true);
                point.setAspenFuelModelNumber(3);
                point.setAspenCuringLevel(0.5, fraction);
                point.setAspenDBH(10, LengthUnits::Inches);
                point.setAspenFireSeverity(AspenFireSeverity::Low);
            }
            if (i == 2)
            {
                point.setIsUsingPalmettoGallberry(true);
                point.setAgeOfRough(10);
                point.setHeightOfUnderstory(4, ft);
                point.setPalmettoCoverage(0.5, fraction);
                point.setOverstoryBasalArea(50, in.palmetto.basalAreaUnits);
            }
            if (i >= 3)
            {
                point.setIsUsingChaparral(true);
                point.setChaparralFuelBedDepth(2, ft);
                point.setChaparralFuelDeadLoadFraction(0.25);
                point.setChaparralFuelLoadInputMode(modes[i]);
                point.setChaparralFuelType(i == 3 ? ChaparralFuelType::NotSet : ChaparralFuelType::Chamise);
                if (i == 3) point.setChaparralTotalFuelLoad(0.333, in.chaparral.loadUnits);
            }
            point.doSurfaceRunInDirectionOfInterest(bearings[i], mode);
            check(status[i] == CellStatus::Success && rate[i] > 0, "specialized fuel status");
            checkNear(rate[i], point.getSpreadRate(out.spreadRateUnits), "mixed maximum");
            checkNear(vector[i], point.getSpreadRateInDirectionOfInterest(out.spreadRateUnits), "mixed direction");
            checkNear(intensity[i], point.getFirelineIntensityInDirectionOfInterest(out.intensityUnits), "mixed intensity");
            checkNear(flame[i], point.getFlameLengthInDirectionOfInterest(ft), "mixed flame");
            if (i == 1) checkNear(mortality[i], point.getAspenMortality(fraction), "aspen mortality");
            else check(std::isnan(mortality[i]), "non-aspen mortality");
        }
        for (auto method : {TwoFuelModelsMethod::Arithmetic, TwoFuelModelsMethod::Harmonic, TwoFuelModelsMethod::TwoDimensional})
        {
            in.twoFuel.method = method;
            grid.runSurface({2, 4}, in, out, options);
            Surface point(fuels);
            point.updateSurfaceInputsForTwoFuelModels(124, 1, 6, 7, 8, 60, 90, in.moistureUnits, 5,
                in.windSpeedUnits, in.windHeight, 0, in.orientation, 0.5, fraction, method,
                30, in.slopeUnits, 0, 0.5, fraction, 30, ft, 0.5, fraction);
            point.doSurfaceRunInDirectionOfMaxSpread();
            checkNear(rate[5], point.getSpreadRate(out.spreadRateUnits), "two fuel maximum");
            point.doSurfaceRunInDirectionOfInterest(90, mode);
            checkNear(vector[5], point.getSpreadRate(out.spreadRateUnits), "two fuel direction");
        }
    }
    in.canopyCover = 0;
    in.windSpeed = 0;
    SurfaceGridOutputs maximum;
    maximum.spreadRate = rate;
    grid.runSurface({2, 4}, in, maximum, options);
    const double calm = rate[1];
    in.windSpeed = 15;
    grid.runSurface({2, 4}, in, maximum, options);
    check(rate[1] > calm, "unsheltered aspen wind adjustment");
    in.twoFuel.firstFuelCoverage = 1.0;
    grid.runSurface({2, 4}, in, out, options);
    checkNear(rate[5], rate[0], "full first fuel coverage");
    checkNear(vector[5], vector[0], "full coverage directional spread");
}

void testCrown(const FuelModels& fuels, const BehaveGrid& grid, ExecutionOptions options)
{
    // First cell mirrors the Scott and Reinhardt regression in testBehave.
    const int models[] = {10, 124, 99, 10, 1, 10, 10, 10};
    const double wind[] = {2187.226624, 200, 100, 10, 0, 550, 2187.226624, 5};
    const double density[] = {.01311, .006, 0, 0, .004, .01, .01311, .01};
    const unsigned char mask[] = {1, 1, 1, 1, 1, 1, 1, 0};
    CrownGridInputs in;
    in.activeMask = mask;
    in.fuelModelNumber = models;
    in.moistureOneHour = 8;
    in.moistureTenHour = 9;
    in.moistureHundredHour = 10;
    in.moistureLiveWoody = 117;
    in.moistureFoliar = 100;
    in.moistureUnits = FractionUnits::Percent;
    in.windSpeed = wind;
    in.windSpeedUnits = SpeedUnits::FeetPerMinute;
    in.orientation = WindAndSpreadOrientationMode::RelativeToUpslope;
    in.slope = 20;
    in.slopeUnits = SlopeUnits::Percent;
    in.canopyCover = .5;
    in.canopyHeight = 38.104626;
    in.canopyBaseHeight = 2.952756;
    in.crownRatio = .5;
    in.canopyBulkDensity = density;
    in.densityUnits = DensityUnits::PoundsPerCubicFoot;
    in.windAdjustment = WindAdjustmentFactorCalculationMethod::UserInput;
    in.windAdjustmentFactor = .4;

    double rates[8]{}, flame[8]{}, intensity[8]{}, surface[8]{}, crown[8]{};
    FireType::FireTypeEnum types[8]{};
    CellStatus status[8]{};
    CrownGridOutputs out{rates, flame, intensity, surface, crown, types, status};
    out.spreadRateUnits = SpeedUnits::FeetPerMinute;
    for (auto method : {CrownMethod::Rothermel, CrownMethod::ScottAndReinhardt})
    {
        in.method = method;
        grid.runCrown({2, 4}, in, out, options);
        check(status[2] == CellStatus::Nonburnable && rates[2] == 0, "crown bare ground");
        check(status[3] == CellStatus::InvalidInput && std::isnan(flame[3]), "zero density");
        check(status[7] == CellStatus::Masked && std::isnan(crown[7]), "crown mask");
        if (method == CrownMethod::ScottAndReinhardt)
            checkNear(rates[0], 65.221842, "Scott and Reinhardt regression");
        for (int i : {0, 1, 4, 5, 6})
        {
            Crown point(fuels);
            point.setWindAdjustmentFactorCalculationMethod(in.windAdjustment);
            point.setUserProvidedWindAdjustmentFactor(.4);
            point.updateCrownInputs(models[i], 8, 9, 10, 0, 117, 100, in.moistureUnits,
                wind[i], in.windSpeedUnits, in.windHeight, 0, in.orientation, 20, in.slopeUnits,
                0, .5, in.coverUnits, 38.104626, 2.952756, in.canopyHeightUnits, .5,
                in.crownRatioUnits, density[i], in.densityUnits);
            if (method == CrownMethod::Rothermel) point.doCrownRunRothermel();
            else point.doCrownRunScottAndReinhardt();
            check(status[i] == CellStatus::Success && types[i] == point.getFireType(), "fire type");
            checkNear(rates[i], point.getFinalSpreadRate(out.spreadRateUnits), "final spread");
            checkNear(flame[i], point.getFinalFlameLength(out.flameLengthUnits), "final flame");
            checkNear(intensity[i], point.getFinalFirelineIntesity(out.intensityUnits), "final intensity");
            checkNear(surface[i], point.getSurfaceFireSpreadRate(out.spreadRateUnits), "surface spread");
            checkNear(crown[i], point.getCrownFireSpreadRate(out.spreadRateUnits), "crown spread");
        }
    }

    // A fresh worker has no previous fuel bed to compute a midflame factor from.
    // The supplied above-canopy wind must still drive the first cell.
    in.method = CrownMethod::ScottAndReinhardt;
    in.windAdjustment = WindAdjustmentFactorCalculationMethod::UseCrownRatio;
    in.crownRatio = 0;
    in.canopyCover = 0;
    in.fuelModelNumber = 10;
    in.canopyBulkDensity = .01311;
    in.activeMask = nullptr;
    const double alternating[] = {1500, 0, 1500, 0, 1500, 0, 1500, 0};
    in.windSpeed = alternating;
    grid.runCrown({2, 4}, in, out, options);
    check(crown[0] > crown[1], "first crown cell retains measured wind");
    for (int i = 2; i < 8; ++i) checkNear(crown[i], crown[i % 2], "independent crown wind");
    const double expected = crown[0];
    in.windHeight = WindHeightInputMode::TenMeter;
    in.windSpeed = 1500 * 1.15;
    grid.runCrown({2, 4}, in, out, options);
    for (double rate : crown) checkNear(rate, expected, "equivalent ten-meter wind");
}

void testTools(const BehaveGrid& grid, ExecutionOptions options)
{
    const unsigned char mask[] = {1, 1, 0, 1};
    const double values[] = {.2, .8, 0, -1};
    const int indexes[] = {0, 1, 0, 100};
    double a[4]{}, b[4]{}, c[4]{};
    CellStatus status[4]{};
    auto checkStatus = [&] {
        check(status[0] == CellStatus::Success && status[1] == CellStatus::Success, "tool success");
        check(status[2] == CellStatus::Masked && std::isnan(a[2]), "tool mask");
        check(status[3] == CellStatus::InvalidInput && std::isnan(a[3]), "tool invalid");
    };

    IgniteGridInputs ignite;
    ignite.activeMask = mask;
    ignite.airTemperature = 30;
    ignite.sunShade = values;
    ignite.moistureOneHour = .05;
    grid.runIgnite({2, 2}, ignite, {a, b, status}, options);
    checkStatus();
    for (int i : {0, 1})
    {
        Ignite point;
        point.setAirTemperature(30, TemperatureUnits::Celsius);
        point.setSunShade(values[i], FractionUnits::Fraction);
        point.setMoistureOneHour(.05, FractionUnits::Fraction);
        checkNear(a[i], point.calculateFirebrandIgnitionProbability(FractionUnits::Fraction), "firebrand");
        checkNear(b[i], point.getFuelTemperature(TemperatureUnits::Celsius), "fuel temperature");
    }

    SafetyGridInputs safety;
    safety.activeMask = mask;
    safety.flameHeight = values;
    safety.numberOfPersonnel = 5;
    safety.areaPerPerson = 40;
    safety.numberOfEquipment = 2;
    safety.areaPerEquipment = 100;
    grid.runSafety({2, 2}, safety, {a, b, c, status}, options);
    checkStatus();
    for (int i : {0, 1})
    {
        Safety point;
        point.updateSafetyInputs(values[i], LengthUnits::Feet, 5, 2, 40, 100, AreaUnits::SquareFeet);
        point.calculateSafetyZone();
        checkNear(a[i], point.getSeparationDistance(LengthUnits::Feet), "separation");
        checkNear(b[i], point.getSafetyZoneRadius(LengthUnits::Feet), "radius");
        checkNear(c[i], point.getSafetyZoneArea(AreaUnits::SquareFeet), "area");
    }

    VaporPressureGridInputs vpd;
    vpd.activeMask = mask;
    vpd.temperature = 20;
    vpd.relativeHumidity = values;
    grid.runVaporPressure({2, 2}, vpd, {a, b, c, status}, options);
    checkStatus();
    for (int i : {0, 1})
    {
        VaporPressureDeficitCalculator point;
        point.setTemperature(20, TemperatureUnits::Celsius);
        point.setRelativeHumidity(values[i], FractionUnits::Fraction);
        point.runCalculation();
        checkNear(a[i], point.getVaporPressureDeficit(PressureUnits::KiloPascal), "deficit");
        checkNear(b[i], point.getActualVaporPressure(PressureUnits::KiloPascal), "actual");
        checkNear(c[i], point.getSaturatedVaporPressure(PressureUnits::KiloPascal), "saturated");
    }

    FineDeadFuelMoistureGridInputs moisture;
    moisture.activeMask = mask;
    moisture.month = indexes;
    moisture.relativeHumidity = indexes;
    grid.runFineDeadFuelMoisture({2, 2}, moisture, {a, b, c, status}, options);
    checkStatus();
    for (int i : {0, 1})
    {
        FineDeadFuelMoistureTool point;
        point.calculateByIndex(0, 0, 0, i, i, 0, 0, 0);
        checkNear(a[i], point.getFineDeadFuelMoisture(FractionUnits::Fraction), "moisture");
        checkNear(b[i], point.getReferenceMoisture(FractionUnits::Fraction), "reference");
        checkNear(c[i], point.getCorrectionMoisture(FractionUnits::Fraction), "correction");
    }

    SlopeGridInputs slope;
    slope.activeMask = mask;
    slope.mapDistance = values;
    slope.mapRepresentativeFraction = 24000;
    slope.contourInterval = 40;
    slope.numberOfContours = 5;
    grid.runSlope({2, 2}, slope, {a, b, c, status}, options);
    checkStatus();
    for (int i : {0, 1})
    {
        SlopeTool point;
        point.calculateSlopeFromMapMeasurements(24000, values[i], LengthUnits::Inches, 40, 5, LengthUnits::Feet);
        checkNear(a[i], point.getSlopeFromMapMeasurementsInDegrees(), "map slope");
        checkNear(b[i], point.getSlopeHorizontalDistanceFromMapMeasurements(LengthUnits::Feet), "distance");
        checkNear(c[i], point.getSlopeElevationChangeFromMapMeasurements(LengthUnits::Feet), "elevation");
    }
}

void testSpot(const BehaveGrid& grid, ExecutionOptions options)
{
    const double winds[] = {15, 0, 5, -1};
    SpotGridInputs in;
    in.ridgeToValleyDistance = 1;
    in.ridgeToValleyElevation = 500;
    in.windSpeedAtTwentyFeet = winds;
    in.downwindCoverHeight = 30;
    in.flameLength = 20;
    in.pileFlameHeight = 12;
    in.treeHeight = 60;
    in.dbh = 10;
    in.torchingTrees = 3;
    in.species = SpotTreeSpecies::PONDEROSA_PINE;
    double flat[4]{}, mountain[4]{};
    CellStatus status[4]{};
    for (auto source : {SpotSource::SurfaceFire, SpotSource::BurningPile,
                        SpotSource::TorchingTrees, SpotSource::ActiveCrown})
    {
        in.source = source;
        grid.runSpot({2, 2}, in, {flat, mountain, status}, options);
        check(status[3] == CellStatus::InvalidInput && std::isnan(flat[3]), "invalid spot wind");
        for (int i = 0; i < 3; ++i)
        {
            Spot point;
            const auto location = SpotFireLocation::MIDSLOPE_WINDWARD;
            const auto mode = SpotDownWindCanopyMode::CLOSED;
            const auto ft = LengthUnits::Feet;
            const auto mi = LengthUnits::Miles;
            const auto mph = SpeedUnits::MilesPerHour;
            double expectedFlat = 0, expectedMountain = 0;
            switch (source)
            {
            case SpotSource::SurfaceFire:
                point.updateSpotInputsForSurfaceFire(location, 1, mi, 500, ft, 30, ft, mode, winds[i], mph, 20, ft);
                point.calculateSpottingDistanceFromSurfaceFire();
                expectedFlat = point.getMaxFlatTerrainSpottingDistanceFromSurfaceFire(mi);
                expectedMountain = point.getMaxMountainousTerrainSpottingDistanceFromSurfaceFire(mi);
                break;
            case SpotSource::BurningPile:
                point.updateSpotInputsForBurningPile(location, 1, mi, 500, ft, 30, ft, mode, 12, ft, winds[i], mph);
                point.calculateSpottingDistanceFromBurningPile();
                expectedFlat = point.getMaxFlatTerrainSpottingDistanceFromBurningPile(mi);
                expectedMountain = point.getMaxMountainousTerrainSpottingDistanceFromBurningPile(mi);
                break;
            case SpotSource::TorchingTrees:
                point.updateSpotInputsForTorchingTrees(location, 1, mi, 500, ft, 30, ft, mode, 3, 10,
                    LengthUnits::Inches, 60, ft, SpotTreeSpecies::PONDEROSA_PINE, winds[i], mph);
                point.calculateSpottingDistanceFromTorchingTrees();
                expectedFlat = point.getMaxFlatTerrainSpottingDistanceFromTorchingTrees(mi);
                expectedMountain = point.getMaxMountainousTerrainSpottingDistanceFromTorchingTrees(mi);
                break;
            case SpotSource::ActiveCrown:
                point.updateSpotInputsForActiveCrownFire(location, 1, mi, 500, ft, 60, ft, mode, winds[i], mph, 20, ft);
                point.calculateSpottingDistanceFromActiveCrown();
                expectedFlat = point.getMaxFlatTerrainSpottingDistanceFromActiveCrown(mi);
                expectedMountain = point.getMaxMountainousTerrainSpottingDistanceFromActiveCrown(mi);
                break;
            }
            check(status[i] == CellStatus::Success, "spot status");
            checkNear(flat[i], expectedFlat, "flat spotting");
            checkNear(mountain[i], expectedMountain, "mountain spotting");
        }
    }
    const double elevations[] = {100, 500, 500, 800};
    const double heights[] = {60, 60, 75, 75};
    in.treeHeight = heights;
    in.windSpeedAtTwentyFeet = 15;
    in.ridgeToValleyElevation = elevations;
    grid.runSpot({2, 2}, in, {flat, mountain, status}, options);
    for (int i = 0; i < 4; ++i)
    {
        Spot point;
        point.updateSpotInputsForActiveCrownFire(in.location[i], 1, LengthUnits::Miles, elevations[i],
            LengthUnits::Feet, heights[i], LengthUnits::Feet, in.canopyMode[i], 15, SpeedUnits::MilesPerHour,
            20, LengthUnits::Feet);
        point.calculateSpottingDistanceFromActiveCrown();
        checkNear(mountain[i], point.getMaxMountainousTerrainSpottingDistanceFromActiveCrown(LengthUnits::Miles),
            "spotting terrain correction");
    }
}

void testMortalityGrid(const BehaveGrid& grid, ExecutionOptions options)
{
    std::string codes[] = {"ABAM", "ACRU", "ABAM", "UNKNOWN"};
    EquationType equations[] = {EquationType::crown_scorch, EquationType::bole_char,
        EquationType::crown_scorch, EquationType::crown_scorch};
    MortalityGridInputs in;
    in.speciesCode = codes;
    in.equation = equations;
    in.dbh = 10;
    in.treeHeight = 50;
    in.crownRatio = .5;
    in.boleCharHeight = 3;
    in.flameLengthOrScorchHeight = 8;
    double probability[4]{};
    CellStatus status[4]{};
    for (auto mode : {FlameLengthOrScorchHeightSwitch::scorch_height, FlameLengthOrScorchHeightSwitch::flame_length})
    {
        in.mode = mode;
        grid.runMortality({2, 2}, in, {probability, status}, options);
        check(status[3] == CellStatus::InvalidInput && std::isnan(probability[3]), "unknown species");
        for (int i = 0; i < 3; ++i)
        {
            SpeciesMasterTable species;
            Mortality point(species);
            point.setEquationType(equations[i]);
            point.setSpeciesCode(codes[i]);
            point.setDBH(10, LengthUnits::Inches);
            point.setTreeHeight(50, LengthUnits::Feet);
            point.setCrownRatio(.5, FractionUnits::Fraction);
            point.setBoleCharHeight(3, LengthUnits::Feet);
            point.setFireSeverity(FireSeverity::empty);
            point.setFlameLengthOrScorchHeightSwitch(mode);
            if (mode == FlameLengthOrScorchHeightSwitch::scorch_height) point.setScorchHeight(8, LengthUnits::Feet);
            else point.setFlameLength(8, LengthUnits::Feet);
            check(status[i] == CellStatus::Success, "mortality status");
            checkNear(probability[i], point.calculateMortality(FractionUnits::Fraction), "mortality probability");
        }
    }
}

void testContainGrid(const BehaveGrid& grid, ExecutionOptions options)
{
    const double arrivals[] = {2, 1, 2, -1};
    ContainGridResource resources[] = {{arrivals, 8, 20, 30, 10}, {3, 5, 15, 10, 5}};
    ContainGridInputs in;
    in.resources = resources;
    in.resourceTimeUnits = TimeUnits::Hours;
    in.reportSize = 1;
    in.reportRate = 5;
    in.lengthToWidthRatio = 3;
    double cost[4]{}, line[4]{}, size[4]{}, time[4]{};
    ContainStatus::ContainStatusEnum result[4]{};
    CellStatus status[4]{};
    for (int count : {1, 2})
    {
        in.resourceCount = count;
        grid.runContain({2, 2}, in, {cost, line, size, time, result, status}, options);
        check(status[3] == CellStatus::InvalidInput && std::isnan(time[3]), "invalid arrival");
        if (count == 1) checkNear(line[0], 39.539849615, "containment regression");
        for (int i = 0; i < 3; ++i)
        {
            ContainAdapter point;
            point.setReportSize(1, AreaUnits::Acres);
            point.setReportRate(5, SpeedUnits::ChainsPerHour);
            point.setLwRatio(3);
            point.addResource(arrivals[i], 8, TimeUnits::Hours, 20, SpeedUnits::ChainsPerHour, "crew", 30, 10);
            if (count == 2) point.addResource(3, 5, TimeUnits::Hours, 15, SpeedUnits::ChainsPerHour, "second", 10, 5);
            point.doContainRun();
            check(status[i] == CellStatus::Success && result[i] == point.getContainmentStatus(), "contain status");
            checkNear(line[i], point.getFinalFireLineLength(LengthUnits::Chains), "line length");
            checkNear(cost[i], point.getFinalCost(), "contain cost");
            checkNear(size[i], point.getFinalFireSize(AreaUnits::Acres), "contain size");
            checkNear(time[i], point.getFinalTimeSinceReport(TimeUnits::Minutes), "contain time");
        }
    }
    resources[0].arrival = 2;
    in.resourceCount = 1;
    const unsigned char mask[] = {0, 1, 0, 1};
    in.activeMask = mask;
    grid.runContain({2, 2}, in, {cost, line, size, time, result, status}, options);
    check(std::isnan(cost[0]) && status[2] == CellStatus::Masked, "uniform containment mask");
    check(status[3] == CellStatus::Success && result[1] == result[3], "broadcast containment");
    checkNear(line[3], 39.539849615, "broadcast line length");
    const unsigned char none[] = {0, 0, 0, 0};
    in.activeMask = none;
    grid.runContain({2, 2}, in, {cost, line, size, time, result, status}, options);
    check(status[1] == CellStatus::Masked && std::isnan(line[3]), "fully masked containment");
    in.activeMask = nullptr;
    const double rates[] = {5, 8, 5, 8};
    in.reportRate = rates;
    grid.runContain({2, 2}, in, {cost, line, size, time, result, status}, options);
    for (int i = 0; i < 4; ++i)
    {
        ContainAdapter point;
        point.setReportSize(1, AreaUnits::Acres);
        point.setReportRate(rates[i], SpeedUnits::ChainsPerHour);
        point.setLwRatio(3);
        point.addResource(2, 8, TimeUnits::Hours, 20, SpeedUnits::ChainsPerHour, "crew", 30, 10);
        point.doContainRun();
        checkNear(line[i], point.getFinalFireLineLength(LengthUnits::Chains), "fixed crew varying rate");
        check(result[i] == point.getContainmentStatus(), "fixed crew status");
    }
}

void testFireSize(const BehaveGrid& grid, ExecutionOptions options)
{
    FireSizeGridInputs in;
    const double rates[] = {12, 5, 0, -1};
    in.effectiveWindSpeed = 6;
    in.forwardSpreadRate = rates;
    in.elapsedTime = 30;
    double length[4]{}, width[4]{}, perimeter[4]{}, area[4]{}, ratio[4]{};
    CellStatus status[4]{};
    for (bool crown : {false, true})
    {
        in.isCrown = crown;
        grid.runFireSize({2, 2}, in, {length, width, perimeter, area, ratio, status}, options);
        check(status[3] == CellStatus::InvalidInput && std::isnan(area[3]), "invalid spread rate");
        for (int i = 0; i < 3; ++i)
        {
            FireSize point;
            point.calculateFireBasicDimensions(crown, 6, in.windUnits, rates[i], in.rateUnits);
            checkNear(length[i], point.getFireLength(LengthUnits::Feet, 30, in.timeUnits), "length");
            checkNear(width[i], point.getMaxFireWidth(LengthUnits::Feet, 30, in.timeUnits), "width");
            checkNear(perimeter[i], point.getFirePerimeter(crown, LengthUnits::Feet, 30, in.timeUnits), "perimeter");
            checkNear(area[i], point.getFireArea(crown, AreaUnits::Acres, 30, in.timeUnits), "fire area");
            checkNear(ratio[i], point.getFireLengthToWidthRatio(), "length to width");
        }
    }
}

void testPreparedFuel(ExecutionOptions options)
{
    FuelModels fuels;
    BehaveGrid grid(fuels);
    // Change each moisture class separately, including the dynamic curing
    // thresholds. The last cell repeats the initial inputs after several misses.
    const double one[] = {6, 9, 9, 9, 9, 9, 9, 9, 6, 6};
    const double ten[] = {7, 7, 8, 8, 8, 8, 8, 8, 7, 7};
    const double hundred[] = {8, 8, 8, 12, 12, 12, 12, 12, 8, 8};
    const double herb[] = {60, 60, 60, 60, 30, 120, 90, 90, 60, 60};
    const double woody[] = {90, 90, 90, 90, 90, 90, 90, 65, 90, 90};
    SurfaceGridInputs in;
    in.fuelModelNumber = 124;
    in.moistureUnits = FractionUnits::Percent;
    in.moistureOneHour = one;
    in.moistureTenHour = ten;
    in.moistureHundredHour = hundred;
    in.moistureLiveHerbaceous = herb;
    in.moistureLiveWoody = woody;
    in.windHeight = WindHeightInputMode::TenMeter;
    in.windSpeed = 13;
    in.windDirection = 360;
    in.slopeUnits = SlopeUnits::Percent;
    in.slope = 30;
    in.aspect = 80;
    double rates[10]{}, flames[10]{}, intensities[10]{}, directions[10]{};
    SurfaceGridOutputs out{rates, flames, intensities, directions};
    out.spreadRateUnits = SpeedUnits::MetersPerMinute;
    out.flameLengthUnits = LengthUnits::Meters;
    out.intensityUnits = FirelineIntensityUnits::KilowattsPerMeter;

    auto compare = [&] {
        grid.runSurface({2, 5}, in, out, options);
        for (int i = 0; i < 10; ++i)
        {
            Surface point(fuels);
            point.updateSurfaceInputs(in.fuelModelNumber[i], one[i], ten[i], hundred[i], herb[i], woody[i],
                in.moistureUnits, 13, in.windSpeedUnits, in.windHeight, 360, in.orientation, 30,
                in.slopeUnits, 80, 0, in.coverUnits, 0, in.canopyHeightUnits, 0, in.crownRatioUnits);
            point.doSurfaceRunInDirectionOfMaxSpread();
            checkNear(rates[i], point.getSpreadRate(out.spreadRateUnits), "prepared spread");
            checkNear(flames[i], point.getFlameLength(out.flameLengthUnits), "prepared flame");
            checkNear(intensities[i], point.getFirelineIntensity(out.intensityUnits), "prepared intensity");
            checkNear(directions[i], point.getDirectionOfMaxSpread(), "prepared direction");
        }
    };
    compare();
    in.fuelModelNumber = 220;
    for (double depth : {1.0, 3.0})
    {
        check(fuels.setCustomFuelModel(220, "TST", "Dynamic test model", depth, LengthUnits::Feet,
            30, FractionUnits::Percent, 8000, 8000, HeatOfCombustionUnits::BtusPerPound,
            .03, .02, .01, .03, .01, LoadingUnits::PoundsPerSquareFoot,
            1600, 1800, 1500, SurfaceAreaToVolumeUnits::SquareFeetOverCubicFeet, true), "custom fuel");
        compare();
    }
}

int main()
{
    FuelModels fuels;
    BehaveGrid grid(fuels);
    SurfaceGridInputs in;
    const int models[] = {124, 99, 256, -1, 101, 1, 124, 124};
    const double winds[] = {5, 5, 5, 5, 0, 7, 5, NAN};
    const unsigned char mask[] = {1, 1, 1, 0, 1, 1, 1, 1};
    in.activeMask = mask;
    in.fuelModelNumber = models;
    in.windSpeed = winds;
    in.moistureOneHour = 0.06;
    in.moistureTenHour = 0.07;
    in.moistureHundredHour = 0.08;
    in.moistureLiveHerbaceous = 0.60;
    in.moistureLiveWoody = 0.90;
    in.windDirection = 45.0;
    in.aspect = 95.0;
    in.slope = 30.0;
    in.canopyCover = 0.5;
    in.canopyHeight = 30.0;
    in.crownRatio = 0.5;

    double rates[8]{}, lengths[8]{}, intensities[8]{}, directions[8]{};
    CellStatus status[8]{};
    SurfaceGridOutputs out{rates, lengths, intensities, directions, status};
    grid.runSurface({2, 4}, in, out);
    check(std::abs(rates[0] - 19.677584) < 1e-6, "GS4 reference");
    check(status[1] == CellStatus::Nonburnable && rates[1] == 0 && lengths[1] == 0
        && intensities[1] == 0 && directions[1] == 0, "bare ground");
    check(status[2] == CellStatus::InvalidInput && status[7] == CellStatus::InvalidInput,
        "invalid model or weather");
    check(status[3] == CellStatus::Masked, "mask precedence");
    for (int i : {2, 3, 7})
    {
        check(std::isnan(rates[i]) && std::isnan(lengths[i]) && std::isnan(intensities[i])
            && std::isnan(directions[i]), "missing outputs");
    }
    for (int i : {0, 4, 5, 6})
    {
        Surface point(fuels);
        point.updateSurfaceInputs(models[i], 6, 7, 8, 60, 90, FractionUnits::Percent,
            winds[i], SpeedUnits::MilesPerHour, WindHeightInputMode::TwentyFoot, 45,
            WindAndSpreadOrientationMode::RelativeToNorth, 30, SlopeUnits::Degrees, 95,
            50, FractionUnits::Percent, 30, LengthUnits::Feet, 50, FractionUnits::Percent);
        point.doSurfaceRunInDirectionOfMaxSpread();
        check(status[i] == CellStatus::Success, "burnable cell");
        check(std::abs(rates[i] - point.getSpreadRate(out.spreadRateUnits)) < 1e-6, "rate");
        check(std::abs(lengths[i] - point.getFlameLength(out.flameLengthUnits)) < 1e-6, "length");
        check(std::abs(intensities[i] - point.getFirelineIntensity(out.intensityUnits)) < 1e-6, "intensity");
        check(std::abs(directions[i] - point.getDirectionOfMaxSpread()) < 1e-6, "direction");
    }

    if (BehaveGrid::hasOpenMP())
    {
        for (int threads : {1, 2, 4})
        {
            double r[8]{}, l[8]{}, f[8]{}, d[8]{};
            CellStatus st[8]{};
            grid.runSurface({2, 4}, in, {r, l, f, d, st}, {ExecutionBackend::OpenMP, threads});
            auto equal = [](double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); };
            for (int i = 0; i < 8; ++i)
            {
                check(st[i] == status[i] && equal(r[i], rates[i]) && equal(l[i], lengths[i])
                    && equal(f[i], intensities[i]) && equal(d[i], directions[i]), "OpenMP parity");
            }
        }
    }
    else
    {
        bool rejected = false;
        try { grid.runSurface({2, 4}, in, out, {ExecutionBackend::OpenMP, 2}); }
        catch (const std::runtime_error&) { rejected = true; }
        check(rejected, "OpenMP unavailable");
    }

    if (BehaveGrid::hasOpenMPTarget())
    {
        const ExecutionOptions target{ExecutionBackend::OpenMPTarget, 2};
        double result[8]{};
        grid.runSurface({2, 4}, in, {result}, target);
        for (int i : {0, 1, 4, 5, 6}) checkNear(result[i], rates[i], "target surface");
        for (int i : {2, 3, 7}) check(std::isnan(result[i]), "target skipped cell");
        testPreparedFuel(target);
        testCrown(fuels, grid, target);
        bool rejected = false;
        try { grid.runSafety({1, 1}, {}, {}, target); }
        catch (const std::invalid_argument&) { rejected = true; }
        check(rejected, "unsupported target module");
    }
    else
    {
        bool rejected = false;
        try { grid.runSurface({2, 4}, in, out, {ExecutionBackend::OpenMPTarget, 2}); }
        catch (const std::runtime_error&) { rejected = true; }
        check(rejected, "target unavailable");
    }

    in.fuelModelNumber = 124;
    in.activeMask = nullptr;
    in.windSpeed = 5.0;
    in.canopyCover = 50.0;
    in.coverUnits = FractionUnits::Percent;
    SurfaceGridOutputs onlyRate;
    onlyRate.spreadRate = rates;
    onlyRate.spreadRateUnits = SpeedUnits::FeetPerMinute;
    grid.runSurface({1, 8}, in, onlyRate);
    for (double rate : rates) check(std::abs(rate - 19.677584 * 1.1) < 1e-6, "broadcast and units");
    // Exercise transitions between all defined fuel models with a reused worker.
    const int count = FuelConstants::MaxFuelModels;
    int ids[count];
    double spread[count];
    CellStatus fuelStatus[count];
    for (int i = 0; i < count; ++i) ids[i] = i;
    in.fuelModelNumber = ids;
    in.slope = 0;
    in.windSpeed = 0;
    onlyRate.spreadRate = spread;
    onlyRate.status = fuelStatus;
    grid.runSurface({1, count}, in, onlyRate);
    for (int i = 0; i < count; ++i)
    {
        if (!fuels.isFuelModelDefined(i))
        {
            check(fuelStatus[i] == CellStatus::InvalidInput && std::isnan(spread[i]), "undefined fuel");
            continue;
        }
        Surface point(fuels);
        point.updateSurfaceInputs(i, 6, 7, 8, 60, 90, FractionUnits::Percent,
            0, SpeedUnits::MilesPerHour, WindHeightInputMode::TwentyFoot, 45,
            WindAndSpreadOrientationMode::RelativeToNorth, 0, SlopeUnits::Degrees, 95,
            50, FractionUnits::Percent, 30, LengthUnits::Feet, 50, FractionUnits::Percent);
        point.doSurfaceRunInDirectionOfMaxSpread();
        check(std::abs(spread[i] - point.getSpreadRate(onlyRate.spreadRateUnits)) < 1e-6,
            "fuel table spread");
    }
    grid.runSurface({0, 8}, in, {});
    try
    {
        grid.runSurface({std::numeric_limits<std::size_t>::max(), 2}, in, {});
        check(false, "expected dimension overflow");
    }
    catch (const std::overflow_error&) {}
    auto testModules = [&](ExecutionOptions options) {
        testExtendedSurface(fuels, grid, options);
        testPreparedFuel(options);
        testCrown(fuels, grid, options);
        testTools(grid, options);
        testSpot(grid, options);
        testMortalityGrid(grid, options);
        testContainGrid(grid, options);
        testFireSize(grid, options);
    };
    testModules({});
    if (BehaveGrid::hasOpenMP())
    {
        for (int threads : {1, 2, 4}) testModules({ExecutionBackend::OpenMP, threads});
    }
    std::cout << "Grid checks passed\n";
}
