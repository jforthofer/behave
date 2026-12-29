#include "behaveGrid.h"
#include "fuelModels.h"
#include "surface.h"
#include "ContainAdapter.h"
#include "mortality.h"
#include "spot.h"
#include "fineDeadFuelMoistureTool.h"
#include "ignite.h"
#include "safety.h"
#include "slopeTool.h"
#include "vaporPressureDeficitCalculator.h"
#include <initializer_list>
#include <cmath>
#include <limits>
#include <stdexcept>
#ifdef BEHAVE_HAS_OPENMP
#include <omp.h>
#endif

std::size_t GridShape::cellCount() const
{
    if (rows && columns > std::numeric_limits<std::size_t>::max() / rows)
    {
        throw std::overflow_error("Grid dimensions overflow size_t");
    }
    return rows * columns;
}

namespace
{
bool nonnegative(double x)
{
    return std::isfinite(x) && x >= 0;
}

bool validInputs(const SurfaceGridInputs& in, std::size_t i)
{
    return nonnegative(in.moistureOneHour[i]) && nonnegative(in.moistureTenHour[i])
        && nonnegative(in.moistureHundredHour[i]) && nonnegative(in.moistureLiveHerbaceous[i])
        && nonnegative(in.moistureLiveWoody[i]) && nonnegative(in.windSpeed[i])
        && nonnegative(in.windDirection[i]) && in.windDirection[i] <= 360
        && nonnegative(in.aspect[i]) && in.aspect[i] <= 360
        && nonnegative(in.slope[i]) && (in.slopeUnits != SlopeUnits::Degrees || in.slope[i] < 90)
        && nonnegative(in.canopyHeight[i]) && nonnegative(in.canopyCover[i])
        && FractionUnits::toBaseUnits(in.canopyCover[i], in.coverUnits) <= 1
        && nonnegative(in.crownRatio[i])
        && FractionUnits::toBaseUnits(in.crownRatio[i], in.crownRatioUnits) <= 1;
}

CellStatus checkFuel(const FuelModels& fuels, const SurfaceGridInputs& in, std::size_t i)
{
    const int fuel = in.fuelModelNumber[i];
    if (fuel < 1 || fuel >= FuelConstants::MaxFuelModels ||
        !fuels.isFuelModelDefined(fuel) || !validInputs(in, i))
    {
        return CellStatus::InvalidInput;
    }
    return fuels.isAllFuelLoadZero(fuel) ? CellStatus::Nonburnable : CellStatus::Success;
}

// Construct the module in place once per worker. Several point classes keep
// pointers to their own members and cannot be safely copied between threads.
template<class Worker, bool variableWork = false, class Calculate, class... Args>
void runGrid(GridShape shape, ExecutionOptions options, const unsigned char* mask,
    CellStatus* statuses, std::initializer_list<double*> outputs,
    Calculate calculate, const Args&... args)
{
    auto runCell = [&](Worker& worker, std::size_t i) {
        const auto status = mask && !mask[i] ? CellStatus::Masked : calculate(worker, i);
        if (statuses) statuses[i] = status;
        if (status != CellStatus::Success)
        {
            const double value = status == CellStatus::Nonburnable ? 0.0 :
                std::numeric_limits<double>::quiet_NaN();
            for (auto output : outputs)
            {
                if (output) output[i] = value;
            }
        }
    };
    const auto count = shape.cellCount();
    if (options.numThreads < 0) throw std::invalid_argument("Negative thread count");
    if (options.backend == ExecutionBackend::OpenMP)
    {
#ifdef BEHAVE_HAS_OPENMP
        if (!count) return;
        int threads = options.numThreads ? options.numThreads : omp_get_max_threads();
        if (count < static_cast<std::size_t>(threads)) threads = static_cast<int>(count);
#pragma omp parallel num_threads(threads)
        {
            Worker worker{args...};
            if (variableWork)
            {
#pragma omp for schedule(guided)
                for (std::size_t i = 0; i < count; ++i) runCell(worker, i);
            }
            else
            {
#pragma omp for schedule(static)
                for (std::size_t i = 0; i < count; ++i) runCell(worker, i);
            }
        }
        return;
#else
        throw std::runtime_error("Behave was built without OpenMP support");
#endif
    }
    Worker worker{args...};
    for (std::size_t i = 0; i < count; ++i)
    {
        runCell(worker, i);
    }
}
}

bool BehaveGrid::hasOpenMP()
{
#ifdef BEHAVE_HAS_OPENMP
    return true;
#else
    return false;
#endif
}

void BehaveGrid::runSurface(GridShape shape, const SurfaceGridInputs& in,
    const SurfaceGridOutputs& out, ExecutionOptions options) const
{
    runGrid<Surface>(shape, options, in.activeMask, out.status,
        {out.spreadRate, out.flameLength, out.firelineIntensity, out.directionOfMaxSpread},
        [&](Surface& surface, std::size_t i) {
            const auto status = checkFuel(fuels_, in, i);
            if (status != CellStatus::Success) return status;
            surface.initializeMembers();
            surface.updateSurfaceInputs(in.fuelModelNumber[i], in.moistureOneHour[i], in.moistureTenHour[i],
                in.moistureHundredHour[i], in.moistureLiveHerbaceous[i], in.moistureLiveWoody[i],
                in.moistureUnits, in.windSpeed[i], in.windSpeedUnits, in.windHeight,
                in.windDirection[i], in.orientation, in.slope[i], in.slopeUnits, in.aspect[i],
                in.canopyCover[i], in.coverUnits, in.canopyHeight[i], in.canopyHeightUnits,
                in.crownRatio[i], in.crownRatioUnits);
            surface.doSurfaceRunInDirectionOfMaxSpread();
            if (out.spreadRate) out.spreadRate[i] = surface.getSpreadRate(out.spreadRateUnits);
            if (out.flameLength) out.flameLength[i] = surface.getFlameLength(out.flameLengthUnits);
            if (out.firelineIntensity) out.firelineIntensity[i] = surface.getFirelineIntensity(out.intensityUnits);
            if (out.directionOfMaxSpread) out.directionOfMaxSpread[i] = surface.getDirectionOfMaxSpread();
            return CellStatus::Success;
        }, fuels_);
}

void BehaveGrid::runCrown(GridShape shape, const CrownGridInputs& in,
    const CrownGridOutputs& out, ExecutionOptions options) const
{
    if (in.windHeight == WindHeightInputMode::DirectMidflame)
    {
        throw std::invalid_argument("Crown requires 20-foot or 10-meter wind");
    }
    runGrid<Crown>(shape, options, in.activeMask, out.status,
        {out.finalSpreadRate, out.finalFlameLength, out.finalFirelineIntensity,
         out.surfaceSpreadRate, out.crownSpreadRate},
        [&](Crown& crown, std::size_t i) {
            const auto status = checkFuel(fuels_, in, i);
            if (status != CellStatus::Success) return status;
            if (!nonnegative(in.moistureFoliar[i]) || !nonnegative(in.canopyBaseHeight[i])
                || in.canopyBaseHeight[i] > in.canopyHeight[i]
                || !std::isfinite(in.canopyBulkDensity[i]) || in.canopyBulkDensity[i] <= 0)
            {
                return CellStatus::InvalidInput;
            }
            crown.initializeMembers();
            crown.setWindAdjustmentFactorCalculationMethod(in.windAdjustment);
            if (in.windAdjustment == WindAdjustmentFactorCalculationMethod::UserInput)
            {
                if (!nonnegative(in.windAdjustmentFactor[i]) || in.windAdjustmentFactor[i] > 1)
                    return CellStatus::InvalidInput;
                crown.setUserProvidedWindAdjustmentFactor(in.windAdjustmentFactor[i]);
            }
            crown.updateCrownInputs(in.fuelModelNumber[i], in.moistureOneHour[i], in.moistureTenHour[i],
                in.moistureHundredHour[i], in.moistureLiveHerbaceous[i], in.moistureLiveWoody[i],
                in.moistureFoliar[i], in.moistureUnits, in.windSpeed[i], in.windSpeedUnits, in.windHeight,
                in.windDirection[i], in.orientation, in.slope[i], in.slopeUnits, in.aspect[i],
                in.canopyCover[i], in.coverUnits, in.canopyHeight[i], in.canopyBaseHeight[i],
                in.canopyHeightUnits, in.crownRatio[i], in.crownRatioUnits, in.canopyBulkDensity[i],
                in.densityUnits);
            if (in.method == CrownMethod::Rothermel) crown.doCrownRunRothermel();
            else crown.doCrownRunScottAndReinhardt();

            if (out.finalSpreadRate) out.finalSpreadRate[i] = crown.getFinalSpreadRate(out.spreadRateUnits);
            if (out.finalFlameLength) out.finalFlameLength[i] = crown.getFinalFlameLength(out.flameLengthUnits);
            if (out.finalFirelineIntensity)
                out.finalFirelineIntensity[i] = crown.getFinalFirelineIntesity(out.intensityUnits);
            if (out.surfaceSpreadRate) out.surfaceSpreadRate[i] = crown.getSurfaceFireSpreadRate(out.spreadRateUnits);
            if (out.crownSpreadRate) out.crownSpreadRate[i] = crown.getCrownFireSpreadRate(out.spreadRateUnits);
            if (out.fireType) out.fireType[i] = crown.getFireType();
            return CellStatus::Success;
        }, fuels_);
}

void BehaveGrid::runIgnite(GridShape shape, const IgniteGridInputs& in,
    const IgniteGridOutputs& out, ExecutionOptions options) const
{
    runGrid<Ignite>(shape, options, in.activeMask, out.status,
        {out.firebrandProbability, out.fuelTemperature}, [&](Ignite& ignite, std::size_t i) {
            if (!nonnegative(in.moistureOneHour[i]) || !std::isfinite(in.airTemperature[i])
                || !nonnegative(in.sunShade[i]) || FractionUnits::toBaseUnits(in.sunShade[i], in.shadeUnits) > 1)
                return CellStatus::InvalidInput;
            ignite.setMoistureOneHour(in.moistureOneHour[i], in.moistureUnits);
            ignite.setAirTemperature(in.airTemperature[i], in.temperatureUnits);
            ignite.setSunShade(in.sunShade[i], in.shadeUnits);
            const double probability = ignite.calculateFirebrandIgnitionProbability(out.probabilityUnits);
            if (out.firebrandProbability) out.firebrandProbability[i] = probability;
            if (out.fuelTemperature) out.fuelTemperature[i] = ignite.getFuelTemperature(out.temperatureUnits);
            return CellStatus::Success;
        });
}

void BehaveGrid::runSafety(GridShape shape, const SafetyGridInputs& in,
    const SafetyGridOutputs& out, ExecutionOptions options) const
{
    runGrid<Safety>(shape, options, in.activeMask, out.status,
        {out.separationDistance, out.zoneRadius, out.zoneArea}, [&](Safety& safety, std::size_t i) {
            if (!nonnegative(in.flameHeight[i]) || !nonnegative(in.areaPerPerson[i])
                || !nonnegative(in.areaPerEquipment[i]) || in.numberOfPersonnel[i] < 0
                || in.numberOfEquipment[i] < 0) return CellStatus::InvalidInput;
            safety.updateSafetyInputs(in.flameHeight[i], in.lengthUnits, in.numberOfPersonnel[i],
                in.numberOfEquipment[i], in.areaPerPerson[i], in.areaPerEquipment[i], in.areaUnits);
            safety.calculateSafetyZone();
            if (out.separationDistance) out.separationDistance[i] = safety.getSeparationDistance(out.lengthUnits);
            if (out.zoneRadius) out.zoneRadius[i] = safety.getSafetyZoneRadius(out.lengthUnits);
            if (out.zoneArea) out.zoneArea[i] = safety.getSafetyZoneArea(out.areaUnits);
            return CellStatus::Success;
        });
}

void BehaveGrid::runVaporPressure(GridShape shape, const VaporPressureGridInputs& in,
    const VaporPressureGridOutputs& out, ExecutionOptions options) const
{
    runGrid<VaporPressureDeficitCalculator>(shape, options, in.activeMask, out.status,
        {out.deficit, out.actual, out.saturated}, [&](VaporPressureDeficitCalculator& vpd, std::size_t i) {
            if (!std::isfinite(in.temperature[i]) || !nonnegative(in.relativeHumidity[i])
                || FractionUnits::toBaseUnits(in.relativeHumidity[i], in.humidityUnits) > 1)
                return CellStatus::InvalidInput;
            vpd.setTemperature(in.temperature[i], in.temperatureUnits);
            vpd.setRelativeHumidity(in.relativeHumidity[i], in.humidityUnits);
            vpd.runCalculation();
            if (out.deficit) out.deficit[i] = vpd.getVaporPressureDeficit(out.units);
            if (out.actual) out.actual[i] = vpd.getActualVaporPressure(out.units);
            if (out.saturated) out.saturated[i] = vpd.getSaturatedVaporPressure(out.units);
            return CellStatus::Success;
        });
}

void BehaveGrid::runFineDeadFuelMoisture(GridShape shape, const FineDeadFuelMoistureGridInputs& in,
    const FineDeadFuelMoistureGridOutputs& out, ExecutionOptions options) const
{
    runGrid<FineDeadFuelMoistureTool>(shape, options, in.activeMask, out.status,
        {out.moisture, out.reference, out.correction}, [&](FineDeadFuelMoistureTool& tool, std::size_t i) {
            auto valid = [](int index, int size) { return index >= 0 && index < size; };
            if (!valid(in.aspect[i], tool.getAspectIndexSize())
                || !valid(in.dryBulb[i], tool.getDryBulbTemperatureIndexSize())
                || !valid(in.elevation[i], tool.getElevationIndexSize())
                || !valid(in.month[i], tool.getMonthIndexSize())
                || !valid(in.relativeHumidity[i], tool.getRelativeHumidityIndexSize())
                || !valid(in.shading[i], tool.getShadingIndexSize())
                || !valid(in.slope[i], tool.getSlopeIndexSize())
                || !valid(in.timeOfDay[i], tool.getTimeOfDayIndexSize())) return CellStatus::InvalidInput;
            tool.calculateByIndex(in.aspect[i], in.dryBulb[i], in.elevation[i], in.month[i],
                in.relativeHumidity[i], in.shading[i], in.slope[i], in.timeOfDay[i]);
            if (out.moisture) out.moisture[i] = tool.getFineDeadFuelMoisture(out.units);
            if (out.reference) out.reference[i] = tool.getReferenceMoisture(out.units);
            if (out.correction) out.correction[i] = tool.getCorrectionMoisture(out.units);
            return CellStatus::Success;
        });
}

void BehaveGrid::runSlope(GridShape shape, const SlopeGridInputs& in,
    const SlopeGridOutputs& out, ExecutionOptions options) const
{
    runGrid<SlopeTool>(shape, options, in.activeMask, out.status,
        {out.slope, out.horizontalDistance, out.elevationChange}, [&](SlopeTool& tool, std::size_t i) {
            if (in.mapRepresentativeFraction[i] <= 0 || !std::isfinite(in.mapDistance[i])
                || in.mapDistance[i] <= 0 || !nonnegative(in.contourInterval[i])
                || !nonnegative(in.numberOfContours[i])) return CellStatus::InvalidInput;
            tool.calculateSlopeFromMapMeasurements(in.mapRepresentativeFraction[i], in.mapDistance[i],
                in.mapUnits, in.contourInterval[i], in.numberOfContours[i], in.contourUnits);
            if (out.slope) out.slope[i] = tool.getSlopeFromMapMeasurements(out.slopeUnits);
            if (out.horizontalDistance)
                out.horizontalDistance[i] = tool.getSlopeHorizontalDistanceFromMapMeasurements(out.lengthUnits);
            if (out.elevationChange)
                out.elevationChange[i] = tool.getSlopeElevationChangeFromMapMeasurements(out.lengthUnits);
            return CellStatus::Success;
        });
}

void BehaveGrid::runSpot(GridShape shape, const SpotGridInputs& in,
    const SpotGridOutputs& out, ExecutionOptions options) const
{
    runGrid<Spot, true>(shape, options, in.activeMask, out.status, {out.flatDistance, out.mountainDistance},
        [&](Spot& spot, std::size_t i) {
            const auto location = in.location[i];
            const auto mode = in.canopyMode[i];
            const auto lengths = in.lengthUnits;
            const auto wind = in.windSpeedAtTwentyFeet[i];
            const auto distance = in.ridgeToValleyDistance[i];
            const auto elevation = in.ridgeToValleyElevation[i];
            if (!nonnegative(distance) || !nonnegative(elevation) || !nonnegative(wind)
                || (in.source != SpotSource::ActiveCrown && !nonnegative(in.downwindCoverHeight[i])))
                return CellStatus::InvalidInput;

            double flat, mountain;
            switch (in.source)
            {
            case SpotSource::BurningPile:
                if (!nonnegative(in.pileFlameHeight[i])) return CellStatus::InvalidInput;
                spot.updateSpotInputsForBurningPile(location, distance, in.ridgeDistanceUnits, elevation,
                    lengths, in.downwindCoverHeight[i], lengths, mode, in.pileFlameHeight[i], lengths,
                    wind, in.windSpeedUnits);
                spot.calculateSpottingDistanceFromBurningPile();
                flat = spot.getMaxFlatTerrainSpottingDistanceFromBurningPile(out.units);
                mountain = spot.getMaxMountainousTerrainSpottingDistanceFromBurningPile(out.units);
                break;
            case SpotSource::SurfaceFire:
                if (!nonnegative(in.flameLength[i])) return CellStatus::InvalidInput;
                spot.updateSpotInputsForSurfaceFire(location, distance, in.ridgeDistanceUnits, elevation,
                    lengths, in.downwindCoverHeight[i], lengths, mode, wind, in.windSpeedUnits,
                    in.flameLength[i], lengths);
                spot.calculateSpottingDistanceFromSurfaceFire();
                flat = spot.getMaxFlatTerrainSpottingDistanceFromSurfaceFire(out.units);
                mountain = spot.getMaxMountainousTerrainSpottingDistanceFromSurfaceFire(out.units);
                break;
            case SpotSource::TorchingTrees:
                if (!nonnegative(in.dbh[i]) || !nonnegative(in.treeHeight[i]) || in.torchingTrees[i] < 0
                    || in.species[i] > SpotTreeSpecies::LOBLOLLY_PINE) return CellStatus::InvalidInput;
                spot.updateSpotInputsForTorchingTrees(location, distance, in.ridgeDistanceUnits, elevation,
                    lengths, in.downwindCoverHeight[i], lengths, mode, in.torchingTrees[i], in.dbh[i],
                    in.dbhUnits, in.treeHeight[i], lengths, in.species[i], wind, in.windSpeedUnits);
                spot.calculateSpottingDistanceFromTorchingTrees();
                flat = spot.getMaxFlatTerrainSpottingDistanceFromTorchingTrees(out.units);
                mountain = spot.getMaxMountainousTerrainSpottingDistanceFromTorchingTrees(out.units);
                break;
            case SpotSource::ActiveCrown:
                if (!nonnegative(in.treeHeight[i]) || !nonnegative(in.flameLength[i]))
                    return CellStatus::InvalidInput;
                spot.updateSpotInputsForActiveCrownFire(location, distance, in.ridgeDistanceUnits, elevation,
                    lengths, in.treeHeight[i], lengths, mode, wind, in.windSpeedUnits, in.flameLength[i], lengths);
                spot.calculateSpottingDistanceFromActiveCrown();
                flat = spot.getMaxFlatTerrainSpottingDistanceFromActiveCrown(out.units);
                mountain = spot.getMaxMountainousTerrainSpottingDistanceFromActiveCrown(out.units);
                break;
            default:
                return CellStatus::InvalidInput;
            }
            if (!std::isfinite(flat) || !std::isfinite(mountain)) return CellStatus::InvalidInput;
            if (out.flatDistance) out.flatDistance[i] = flat;
            if (out.mountainDistance) out.mountainDistance[i] = mountain;
            return CellStatus::Success;
        });
}

void BehaveGrid::runMortality(GridShape shape, const MortalityGridInputs& in,
    const MortalityGridOutputs& out, ExecutionOptions options) const
{
    // Mortality populates the species table in its constructor.
    struct Worker
    {
        SpeciesMasterTable species;
        Mortality model{species};
    };
    runGrid<Worker>(shape, options, in.activeMask, out.status, {out.probability},
        [&](Worker& worker, std::size_t i) {
            const auto equation = in.equation[i];
            const auto code = in.speciesCode[i];
            if (code.empty() || !nonnegative(in.dbh[i]) || in.dbh[i] == 0 ||
                (equation != EquationType::crown_scorch && equation != EquationType::bole_char))
                return CellStatus::InvalidInput;
            auto& model = worker.model;
            if (!model.updateInputsForSpeciesCodeAndEquationType(code, equation))
                return CellStatus::InvalidInput;
            model.setSpeciesCode(code);
            model.setDBH(in.dbh[i], in.dbhUnits);
            if (equation == EquationType::crown_scorch)
            {
                if (!nonnegative(in.treeHeight[i]) || in.treeHeight[i] == 0
                    || !nonnegative(in.crownRatio[i]) || !nonnegative(in.flameLengthOrScorchHeight[i])
                    || FractionUnits::toBaseUnits(in.crownRatio[i], in.crownRatioUnits) > 1)
                    return CellStatus::InvalidInput;
                model.setTreeHeight(in.treeHeight[i], in.lengthUnits);
                model.setCrownRatio(in.crownRatio[i], in.crownRatioUnits);
                model.setFireSeverity(in.severity[i]);
                model.setFlameLengthOrScorchHeightSwitch(in.mode);
                if (in.mode == FlameLengthOrScorchHeightSwitch::scorch_height)
                    model.setScorchHeight(in.flameLengthOrScorchHeight[i], in.lengthUnits);
                else
                    model.setFlameLength(in.flameLengthOrScorchHeight[i], in.lengthUnits);
            }
            else
            {
                if (!nonnegative(in.boleCharHeight[i])) return CellStatus::InvalidInput;
                model.setBoleCharHeight(in.boleCharHeight[i], in.lengthUnits);
            }
            const double probability = model.calculateMortality(out.units);
            if (!nonnegative(probability)) return CellStatus::InvalidInput;
            if (out.probability) out.probability[i] = probability;
            return CellStatus::Success;
        });
}

void BehaveGrid::runContain(GridShape shape, const ContainGridInputs& in,
    const ContainGridOutputs& out, ExecutionOptions options) const
{
    if (!in.resources || !in.resourceCount)
        throw std::invalid_argument("Containment requires at least one resource");
    runGrid<ContainAdapter, true>(shape, options, in.activeMask, out.status,
        {out.finalCost, out.fireLineLength, out.fireSize, out.timeSinceReport},
        [&](ContainAdapter& model, std::size_t i) {
            if (!nonnegative(in.reportSize[i]) || in.reportSize[i] == 0 || !nonnegative(in.reportRate[i])
                || !nonnegative(in.attackDistance[i]) || !std::isfinite(in.lengthToWidthRatio[i])
                || in.lengthToWidthRatio[i] < 1 || in.fireStartMinutes[i] < 0 || in.fireStartMinutes[i] >= 1440)
                return CellStatus::InvalidInput;
            model.removeAllResources();
            for (std::size_t j = 0; j < in.resourceCount; ++j)
            {
                const auto& r = in.resources[j];
                if (!nonnegative(r.arrival[i]) || !nonnegative(r.duration[i]) || r.duration[i] == 0
                    || !nonnegative(r.productionRate[i]) || r.productionRate[i] == 0
                    || !nonnegative(r.baseCost[i]) || !nonnegative(r.hourlyCost[i]))
                    return CellStatus::InvalidInput;
                model.addResource(r.arrival[i], r.duration[i], in.resourceTimeUnits, r.productionRate[i],
                    in.speedUnits, "", r.baseCost[i], r.hourlyCost[i]);
            }
            model.setReportRate(in.reportRate[i], in.speedUnits);
            model.setReportSize(in.reportSize[i], in.areaUnits);
            model.setLwRatio(in.lengthToWidthRatio[i]);
            model.setAttackDistance(in.attackDistance[i], in.lengthUnits);
            model.setFireStartTime(in.fireStartMinutes[i]);
            model.setTactic(in.tactic);
            model.doContainRun();
            if (out.finalCost) out.finalCost[i] = model.getFinalCost();
            if (out.fireLineLength) out.fireLineLength[i] = model.getFinalFireLineLength(out.lengthUnits);
            if (out.fireSize) out.fireSize[i] = model.getFinalFireSize(out.areaUnits);
            if (out.timeSinceReport) out.timeSinceReport[i] = model.getFinalTimeSinceReport(out.timeUnits);
            if (out.containmentStatus) out.containmentStatus[i] = model.getContainmentStatus();
            return CellStatus::Success;
        });
}

void BehaveGrid::runFireSize(GridShape shape, const FireSizeGridInputs& in,
    const FireSizeGridOutputs& out, ExecutionOptions options) const
{
    runGrid<FireSize>(shape, options, in.activeMask, out.status,
        {out.length, out.width, out.perimeter, out.area, out.lengthToWidthRatio},
        [&](FireSize& size, std::size_t i) {
            const auto time = in.elapsedTime[i];
            if (!nonnegative(in.effectiveWindSpeed[i]) || !nonnegative(in.forwardSpreadRate[i])
                || !nonnegative(time)) return CellStatus::InvalidInput;
            size.calculateFireBasicDimensions(in.isCrown, in.effectiveWindSpeed[i], in.windUnits,
                in.forwardSpreadRate[i], in.rateUnits);
            if (out.length) out.length[i] = size.getFireLength(out.lengthUnits, time, in.timeUnits);
            if (out.width) out.width[i] = size.getMaxFireWidth(out.lengthUnits, time, in.timeUnits);
            if (out.perimeter) out.perimeter[i] = size.getFirePerimeter(in.isCrown, out.lengthUnits, time, in.timeUnits);
            if (out.area) out.area[i] = size.getFireArea(in.isCrown, out.areaUnits, time, in.timeUnits);
            if (out.lengthToWidthRatio) out.lengthToWidthRatio[i] = size.getFireLengthToWidthRatio();
            return CellStatus::Success;
        });
}
