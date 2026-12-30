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
    FireBehaviorGridInputs land;
    land.fuelType = types;
    land.fuelModelNumber = 124;
    land.aspen = in.aspen;
    land.palmetto = in.palmetto;
    land.chaparral = in.chaparral;
    land.slope = in.slope;
    land.slopeUnits = in.slopeUnits;
    land.orientation = in.orientation;
    land.canopyHeight = 30;
    land.canopyBaseHeight = 15;
    land.canopyCover = .5;
    land.canopyBulkDensity = .2;
    auto simulation = grid.prepareFireBehavior({1, 5}, land, options);
    FireWeatherGridInputs weather;
    weather.windSpeed = in.windSpeed;
    weather.moistureUnits = in.moistureUnits;
    weather.moistureOneHour = in.moistureOneHour;
    weather.moistureTenHour = in.moistureTenHour;
    weather.moistureHundredHour = in.moistureHundredHour;
    weather.moistureLiveHerbaceous = in.moistureLiveHerbaceous;
    weather.moistureLiveWoody = in.moistureLiveWoody;
    weather.moistureFoliar = 100;
    FireBehaviorGridOutputs combined;
    double combinedRate[5], combinedVector[5], combinedMortality[5];
    combined.surface.spreadRate = combinedRate;
    combined.surface.directionalSpreadRate = combinedVector;
    combined.surface.directionOfInterest = bearings;
    combined.surface.aspenMortality = combinedMortality;
    const auto ft = LengthUnits::Feet;
    const auto fraction = FractionUnits::Fraction;
    for (auto mode : {SurfaceFireSpreadDirectionMode::FromPerimeter, SurfaceFireSpreadDirectionMode::FromIgnitionPoint})
    {
        in.directionMode = mode;
        grid.runSurface({2, 4}, in, out, options);
        combined.surface.directionMode = mode;
        simulation.run(weather, combined);
        for (int i = 0; i < 5; ++i)
        {
            checkNear(combinedRate[i], rate[i], "unified specialized spread");
            checkNear(combinedVector[i], vector[i], "unified specialized vector");
        }
        checkNear(combinedMortality[1], mortality[1], "unified aspen mortality");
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
        double crownLine[8], crownFlame[8], fraction[8], criticalWind[8];
        FireBehaviorGridOutputs diagnostics;
        if (options.backend != ExecutionBackend::OpenMPTarget)
        {
            FireBehaviorGridInputs land;
            land.method = method;
            land.activeMask = mask;
            land.fuelModelNumber = models;
            land.slope = in.slope;
            land.slopeUnits = in.slopeUnits;
            land.orientation = in.orientation;
            land.canopyHeight = in.canopyHeight;
            land.canopyBaseHeight = in.canopyBaseHeight;
            land.canopyCover = in.canopyCover;
            land.canopyBulkDensity = density;
            land.densityUnits = in.densityUnits;
            land.windAdjustment = in.windAdjustment;
            land.windAdjustmentFactor = .4;
            FireWeatherGridInputs weather;
            weather.windSpeed = wind;
            weather.windSpeedUnits = in.windSpeedUnits;
            weather.moistureUnits = in.moistureUnits;
            weather.moistureOneHour = 8;
            weather.moistureTenHour = 9;
            weather.moistureHundredHour = 10;
            weather.moistureLiveWoody = 117;
            weather.moistureFoliar = 100;
            diagnostics.crown.firelineIntensity = crownLine;
            diagnostics.crown.flameLength = crownFlame;
            diagnostics.crown.fractionBurned = fraction;
            diagnostics.crown.criticalOpenWindSpeed = criticalWind;
            diagnostics.windSpeedUnits = SpeedUnits::MetersPerSecond;
            diagnostics.flameLengthUnits = LengthUnits::Meters;
            diagnostics.intensityUnits = FirelineIntensityUnits::KilowattsPerMeter;
            grid.prepareFireBehavior({2, 4}, land, options).run(weather, diagnostics);
        }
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
            if (options.backend != ExecutionBackend::OpenMPTarget)
            {
                checkNear(crownLine[i], point.getCrownFirelineIntensity(diagnostics.intensityUnits), "crown intensity");
                checkNear(crownFlame[i], point.getCrownFlameLength(diagnostics.flameLengthUnits), "crown flame");
                checkNear(fraction[i], point.getCrownFractionBurned(), "crown fraction");
                checkNear(criticalWind[i], point.getCriticalOpenWindSpeed(diagnostics.windSpeedUnits), "critical wind");
            }
            check(status[i] == CellStatus::Success && types[i] == point.getFireType(), "fire type");
            checkNear(rates[i], point.getFinalSpreadRate(out.spreadRateUnits), "final spread");
            checkNear(flame[i], point.getFinalFlameLength(out.flameLengthUnits), "final flame");
            checkNear(intensity[i], point.getFinalFirelineIntesity(out.intensityUnits), "final intensity");
            checkNear(surface[i], point.getSurfaceFireSpreadRate(out.spreadRateUnits), "surface spread");
            checkNear(crown[i], point.getCrownFireSpreadRate(out.spreadRateUnits), "crown spread");
        }
    }

    if (options.backend != ExecutionBackend::OpenMPTarget)
    {
        const double directions[] = {360, 90, 0, 0, 45, 361, 270, 0};
        double values[5][8];
        FireType::FireTypeEnum actualTypes[8];
        CellStatus actualStatus[8];
        CrownGridOutputs actual{values[0], values[1], values[2], values[3], values[4], actualTypes, actualStatus};
        actual.spreadRateUnits = out.spreadRateUnits;
        const double* expected[] = {rates, flame, intensity, surface, crown};
        for (auto method : {CrownMethod::Rothermel, CrownMethod::ScottAndReinhardt})
        for (auto height : {WindHeightInputMode::TwentyFoot, WindHeightInputMode::TenMeter})
        {
            auto scenario = in;
            scenario.method = method;
            scenario.windHeight = height;
            if (height == WindHeightInputMode::TenMeter)
                scenario.windAdjustment = WindAdjustmentFactorCalculationMethod::UseCrownRatio;
            scenario.windSpeed = -1;
            const auto prepared = grid.prepareCrown({2, 4}, scenario, options);
            for (int step = 0; step < 3; ++step)
            {
                scenario.windSpeed = step == 1 ? GridField<double>(0.0) : GridField<double>(wind);
                scenario.windDirection = step == 0 ? GridField<double>(directions) : GridField<double>(0.0);
                grid.runCrown({2, 4}, scenario, out);
                prepared.run(scenario.windSpeed, scenario.windDirection, actual, options);
                for (int i = 0; i < 8; ++i)
                {
                    check(actualStatus[i] == status[i], "prepared crown status");
                    if (status[i] == CellStatus::Success)
                        check(actualTypes[i] == types[i], "prepared crown fire type");
                    for (int j = 0; j < 5; ++j)
                    {
                        if (std::isnan(expected[j][i])) check(std::isnan(values[j][i]), "missing crown output");
                        else checkNear(values[j][i], expected[j][i], "prepared crown output");
                    }
                }
            }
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

void testDeadMoisture(const BehaveGrid& grid, ExecutionOptions execution)
{
    const GridShape shape{2, 3};
    const unsigned char mask[] = {1, 1, 1, 1, 1, 0};
    const double humidity[] = {.3, .3, .3, .3, 1.1, .3};
    const double rain[] = {0, 0, 8.05, 0, 0, 0};
    const double shade[] = {1, 0, 0, 1, 1, 1};
    const double initial[] = {20, 20, 20, 1, 20, 20};
    FuelMoistureOptions config;
    config.activeMask = mask;
    config.initialUnits = FractionUnits::Percent;
    config.initialOneHour = config.initialTenHour = config.initialHundredHour = initial;
    auto model = grid.prepareFuelMoisture(shape, config, execution);
    AtmosphericGridInputs air;
    air.airTemperature = 21.1;
    air.relativeHumidity = humidity;
    air.precipitation = rain;
    air.solarRadiation = 500;
    air.shade = shade;
    air.fuelLevelWindSpeed = 2;
    double one[6], ten[6], hundred[6];
    CellStatus status[6];
    FuelMoistureGridOutputs out{one, ten, hundred, status};
    model.advance(air, 3600, out);
    // At 21.1 C the temperature term in both equilibrium equations vanishes.
    const double dry = (.924 * std::pow(30., .679) + .000499 * std::exp(3.)) / 100;
    const double wet = (.618 * std::pow(30., .753) + .000454 * std::exp(3.)) / 100;
    checkNear(one[0], dry + (.2 - dry) * std::exp(-1.), "1h drying");
    checkNear(ten[0], dry + (.2 - dry) * std::exp(-.1), "10h drying");
    checkNear(hundred[0], dry + (.2 - dry) * std::exp(-.01), "100h drying");
    checkNear(one[3], wet + (.01 - wet) * std::exp(-1.), "vapor wetting");
    check(one[1] < one[0], "sun warms and dries fuel");
    checkNear(ten[2], 2.5 - 2.3 * std::exp(-(1 - std::exp(-1.)) / 14), "rain response");
    check(status[4] == CellStatus::InvalidInput && std::isnan(one[4]), "invalid humidity");
    check(status[5] == CellStatus::Masked && std::isnan(ten[5]), "masked weather");
    const auto checkpoint = model.save();
    checkNear(checkpoint.oneHour[4], .2, "invalid weather preserves state");
    auto restarted = grid.prepareFuelMoisture(shape, config, execution);
    restarted.restore(checkpoint);
    air.relativeHumidity = .3;
    air.precipitation = 2.54;
    model.advance(air, 3600, out);
    air.airTemperature = 69.98;
    air.temperatureUnits = TemperatureUnits::Fahrenheit;
    air.relativeHumidity = 30;
    air.humidityUnits = FractionUnits::Percent;
    air.precipitation = .05;
    air.precipitationUnits = LengthUnits::Inches;
    restarted.advance(air, 1800);
    double percent[6];
    FuelMoistureGridOutputs half;
    half.moistureTenHour = percent;
    half.units = FractionUnits::Percent;
    restarted.advance(air, 1800, half);
    for (int i = 0; i < 5; ++i) checkNear(percent[i], 100 * ten[i], "restart and split rain step");
    check(status[4] == CellStatus::Success, "valid weather recovery");
    air.precipitation = 0;
    restarted.advance(air, 900, out);
    air.airTemperature = 21.1;
    air.temperatureUnits = TemperatureUnits::Celsius;
    model.advance(air, 900, half);
    for (int i = 0; i < 5; ++i) checkNear(percent[i], 100 * ten[i], "temperature units after restart");
    FuelMoistureOptions custom;
    custom.initialOneHour = (wet + dry) / 2;
    custom.initialTenHour = custom.initialOneHour;
    custom.initialHundredHour = custom.initialOneHour;
    custom.solarCorrection = false;
    custom.oneHourRain.lagHours = 1;
    custom.hundredHourRain.thresholdMmPerHour = 10;
    auto tuned = grid.prepareFuelMoisture({1, 1}, custom, execution);
    AtmosphericGridInputs sample;
    sample.airTemperature = 21.1;
    sample.relativeHumidity = .3;
    sample.solarRadiation = 800;
    sample.precipitation = .05;
    double values[3];
    FuelMoistureGridOutputs tunedOut{values, values + 1, values + 2};
    tuned.advance(sample, 3600, tunedOut);
    for (double v : values) checkNear(v, (wet + dry) / 2, "equilibrium band and rain threshold");
    sample.precipitation = 2;
    tuned.advance(sample, 3600, tunedOut);
    check(values[0] > values[1] && values[1] > values[2], "class-specific rain response");
    checkNear(values[2], (wet + dry) / 2, "class-specific rain threshold");
    auto broken = checkpoint;
    broken.tenHour.pop_back();
    try { model.restore(broken); check(false, "checkpoint length"); }
    catch (const std::invalid_argument&) {}
    try { model.advance(air, 0); check(false, "zero time step"); }
    catch (const std::invalid_argument&) {}

    FireBehaviorGridInputs land;
    land.fuelModelNumber = 101;
    land.activeMask = mask;
    auto fire = grid.prepareFireBehavior(shape, land, execution);
    FireWeatherGridInputs weather;
    weather.windSpeed = 10;
    weather.moistureOneHour = one;
    weather.moistureTenHour = ten;
    weather.moistureHundredHour = hundred;
    weather.moistureLiveHerbaceous = .6;
    weather.moistureLiveWoody = .9;
    FireBehaviorGridOutputs results;
    double rate[6];
    results.finalSpreadRate = rate;
    results.status = status;
    fire.run(weather, results);
    check(status[0] == CellStatus::Success && std::isfinite(rate[0]), "dead moisture to fire");
    check(status[5] == CellStatus::Masked, "shared weather and fire mask");
}

void testUnified(const BehaveGrid& grid, ExecutionOptions options)
{
    const GridShape shape{2, 4};
    const int models[] = {101, 10, 124, 1, 99, 0, 10, 10};
    const double density[] = {.2, .15, .25, 0, 0, .1, -.1, .2};
    const double heights[] = {50, 50, 50, 0, 0, 50, 50, 50};
    const double bases[] = {10, 10, 10, 0, 0, 10, 10, 10};
    const double covers[] = {.5, .5, .5, 0, 0, .5, .5, .5};
    const unsigned char mask[] = {1, 1, 1, 1, 1, 1, 1, 0};
    FireBehaviorGridInputs land;
    CrownGridInputs direct;
    land.fuelModelNumber = direct.fuelModelNumber = models;
    land.canopyHeight = direct.canopyHeight = heights;
    land.canopyBaseHeight = direct.canopyBaseHeight = bases;
    land.canopyCover = direct.canopyCover = covers;
    land.canopyBulkDensity = direct.canopyBulkDensity = density;
    land.activeMask = direct.activeMask = mask;
    land.slope = direct.slope = 15;
    land.aspect = direct.aspect = 95;
    direct.crownRatio = .8;
    FireWeatherGridInputs weather;
    weather.moistureOneHour = direct.moistureOneHour = .06;
    weather.moistureTenHour = direct.moistureTenHour = .07;
    weather.moistureHundredHour = direct.moistureHundredHour = .08;
    weather.moistureLiveWoody = direct.moistureLiveWoody = .9;
    double actual[11][8], expected[11][8], transition[8], active[8], critical[8], threshold[8], mid[8], factor[8];
    CellStatus status[8];
    FireType::FireTypeEnum types[8], expectedTypes[8];
    FireBehaviorGridOutputs out;
    out.surface.spreadRate = actual[0];
    out.surface.flameLength = actual[1];
    out.surface.firelineIntensity = actual[2];
    out.surface.directionOfMaxSpread = actual[3];
    out.surface.directionOfInterest = direct.directionOfInterest = 110;
    out.surface.directionalSpreadRate = actual[4];
    out.surface.directionalFirelineIntensity = actual[5];
    out.surface.directionalFlameLength = actual[6];
    out.surface.midflameWindSpeed = mid;
    out.surface.windAdjustmentFactor = factor;
    out.finalSpreadRate = actual[7];
    out.finalFlameLength = actual[8];
    out.finalFirelineIntensity = actual[9];
    out.crown.spreadRate = actual[10];
    out.crown.transitionRatio = transition;
    out.crown.activeRatio = active;
    out.crown.criticalSurfaceIntensity = critical;
    out.crown.criticalSpreadRate = threshold;
    out.status = status;
    out.fireType = types;
    SurfaceGridOutputs s{expected[0], expected[1], expected[2], expected[3]};
    s.directionalSpreadRate = expected[4];
    s.directionalFirelineIntensity = expected[5];
    s.directionalFlameLength = expected[6];
    CrownGridOutputs c{expected[7], expected[8], expected[9], nullptr, expected[10], expectedTypes};
    for (auto method : {CrownMethod::Rothermel, CrownMethod::ScottAndReinhardt})
    {
        land.method = direct.method = method;
        auto simulation = grid.prepareFireBehavior(shape, land, options);
        double foliar[] = {1, 1, 1, -1, 0, 0, 0, 0};
        weather.moistureFoliar = direct.moistureFoliar = foliar;
        for (int step = 0; step < 4; ++step)
        {
            foliar[1] = step == 1 ? -1 : .8 + .1 * step;
            weather.windSpeed = direct.windSpeed = 10.0 * step;
            weather.windDirection = direct.windDirection = 120.0 * step;
            weather.moistureLiveHerbaceous = direct.moistureLiveHerbaceous = step < 2 ? .5 : .95;
            simulation.run(weather, out);
            grid.runSurface(shape, direct, s);
            grid.runCrown(shape, direct, c);
            check(status[4] == CellStatus::Nonburnable && actual[7][4] == 0, "combined nonburnable");
            check(status[5] == CellStatus::InvalidInput && status[6] == CellStatus::InvalidInput, "combined invalid landscape");
            check(status[7] == CellStatus::Masked && std::isnan(transition[7]), "combined mask");
            for (int i = 0; i < 4; ++i)
            {
                if (i == 1 && step == 1)
                {
                    check(status[i] == CellStatus::InvalidInput && std::isnan(actual[0][i]), "combined invalid foliar");
                    continue;
                }
                check(status[i] == CellStatus::Success, "combined weather recovery");
                for (int j = 0; j < (i == 3 ? 7 : 11); ++j)
                    checkNear(actual[j][i], expected[j][i], "combined vs separate");
                checkNear(mid[i], weather.windSpeed[i] * factor[i], "combined wind adjustment");
                if (i == 3)
                {
                    check(types[i] == FireType::Surface && actual[10][i] == 0, "surface-only cell");
                    for (int j = 0; j < 3; ++j) checkNear(actual[7+j][i], actual[j][i], "surface-only final");
                }
                else
                {
                    check(types[i] == expectedTypes[i], "combined fire type");
                    checkNear(transition[i], actual[2][i] / critical[i], "combined transition ratio");
                    checkNear(active[i], actual[10][i] / threshold[i], "combined active ratio");
                }
            }
        }
    }
}

void testWeatherUpdates(const BehaveGrid& grid, ExecutionOptions options)
{
    const GridShape shape{2, 4};
    const int models[] = {101, 124, 10, 99, 0, 1, 145, 101};
    const unsigned char mask[] = {1, 1, 1, 1, 1, 1, 1, 0};
    for (auto method : {CrownMethod::Rothermel, CrownMethod::ScottAndReinhardt})
    {
        double one[] = {.06, .06, .06, .06, .06, -1, .06, .06};
        double live[] = {.5, .5, .5, .5, .5, .5, .5, .5};
        double foliar[] = {1, 1, 1, 1, 1, 1, -1, 1};
        CrownGridInputs in;
        in.method = method;
        in.activeMask = mask;
        in.fuelModelNumber = models;
        in.moistureOneHour = one;
        in.moistureTenHour = .07;
        in.moistureHundredHour = .08;
        in.moistureLiveHerbaceous = live;
        in.moistureLiveWoody = .90;
        in.moistureFoliar = foliar;
        in.windSpeed = 18;
        in.canopyHeight = 50;
        in.canopyCover = .5;
        in.canopyBaseHeight = 5;
        in.canopyBulkDensity = .2;
        auto surface = grid.prepareSurface(shape, in, options);
        auto crown = grid.prepareCrown(shape, in, options);
        const auto original = surface;
        double expected[5][8], actual[5][8];
        CellStatus status[8], reference[8];
        FireType::FireTypeEnum types[8], expectedTypes[8];
        SurfaceGridOutputs s{actual[0], actual[1], actual[2], actual[3], status};
        SurfaceGridOutputs sr{expected[0], expected[1], expected[2], expected[3], reference};
        CrownGridOutputs c{actual[0], actual[1], actual[2], actual[3], actual[4], types, status};
        CrownGridOutputs cr{expected[0], expected[1], expected[2], expected[3], expected[4], expectedTypes, reference};
        auto compare = [&](int count) {
            for (int i = 0; i < 8; ++i)
            {
                check(status[i] == reference[i], "weather cell status");
                if (count == 5 && status[i] == CellStatus::Success)
                    check(types[i] == expectedTypes[i], "weather fire type");
                for (int j = 0; j < count; ++j)
                {
                    if (std::isnan(expected[j][i])) check(std::isnan(actual[j][i]), "missing weather result");
                    else checkNear(actual[j][i], expected[j][i], "weather update result");
                }
            }
        };
        grid.runSurface(shape, in, sr);
        const double initial = expected[0][0];
        for (int step = 0; step < 9; ++step)
        {
            switch (step)
            {
            case 1: one[5] = .05; foliar[6] = .9; break;
            case 2: live[0] = .95; one[1] = .03; break;
            case 3: foliar[2] = 2.5; break;
            case 4: in.moistureTenHour = .12; break;
            case 5: in.moistureHundredHour = .18; break;
            case 6: in.moistureLiveWoody = .45; in.windSpeed = 9; break;
            case 7: one[3] = -1; one[1] = std::numeric_limits<double>::quiet_NaN(); break;
            case 8:
                in.moistureUnits = FractionUnits::Percent;
                in.moistureOneHour = 6;
                in.moistureTenHour = 7;
                in.moistureHundredHour = 8;
                in.moistureLiveHerbaceous = 50;
                in.moistureLiveWoody = 90;
                in.moistureFoliar = 100;
                break;
            }
            grid.runSurface(shape, in, sr);
            surface.runWeather(in, s, options);
            compare(4);
            grid.runCrown(shape, in, cr);
            crown.runWeather(in, c, options);
            compare(5);
            crown.run(in.windSpeed, in.windDirection, c, options);
            compare(5);
        }
        original.run(18, 0, s, options);
        checkNear(actual[0][0], initial, "independent weather snapshot");
        check(status[5] == CellStatus::InvalidInput, "original moisture preserved");
    }
}

void testWindUpdates(const BehaveGrid& grid, ExecutionOptions options)
{
    const GridShape shape{2, 4};
    const int models[] = {124, 101, 99, 0, 1, 145, 124, 124};
    const unsigned char mask[] = {1, 1, 1, 1, 0, 1, 1, 1};
    const double moisture[] = {.04, .07, .08, .09, .1, .11, .12, .13};
    const double speeds[] = {5, 10, 0, 2, -1, -1, 7, 3};
    const double bearings[] = {360, 90, 45, 0, 0, 0, 361, 250};
    SurfaceGridInputs in;
    in.fuelModelNumber = models;
    in.activeMask = mask;
    in.moistureOneHour = moisture;
    in.moistureTenHour = .07;
    in.moistureHundredHour = .08;
    in.moistureLiveHerbaceous = .6;
    in.moistureLiveWoody = .9;
    in.slope = 20;
    in.aspect = 95;
    in.canopyHeight = 50;
    in.canopyCover = .5;
    in.crownRatio = .4;
    in.windSpeedUnits = SpeedUnits::KilometersPerHour;
    double actual[4][8], expected[4][8];
    CellStatus status[8], reference[8];
    SurfaceGridOutputs out{actual[0], actual[1], actual[2], actual[3], status};
    SurfaceGridOutputs direct{expected[0], expected[1], expected[2], expected[3], reference};
    for (auto height : {WindHeightInputMode::TenMeter, WindHeightInputMode::TwentyFoot,
                        WindHeightInputMode::DirectMidflame})
    {
        in.windHeight = height;
        in.windSpeed = -1;
        auto prepared = [&] {
            int temporary[8];
            for (int i = 0; i < 8; ++i) temporary[i] = models[i];
            auto snapshot = in;
            snapshot.fuelModelNumber = temporary;
            return grid.prepareSurface(shape, snapshot, options);
        }();
        for (int step = 0; step < 2; ++step)
        {
            in.windSpeed = step ? GridField<double>(12) : GridField<double>(speeds);
            in.windDirection = step ? GridField<double>(135) : GridField<double>(bearings);
            grid.runSurface(shape, in, direct);
            prepared.run(in.windSpeed, in.windDirection, out, options);
            for (int i = 0; i < 8; ++i)
            {
                check(status[i] == reference[i], "wind update status");
                for (int j = 0; j < 4; ++j)
                {
                    if (std::isnan(expected[j][i])) check(std::isnan(actual[j][i]), "missing wind result");
                    else checkNear(actual[j][i], expected[j][i], "wind update output");
                }
            }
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
        testDeadMoisture(grid, options);
        testUnified(grid, options);
        testWeatherUpdates(grid, options);
        testWindUpdates(grid, options);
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
