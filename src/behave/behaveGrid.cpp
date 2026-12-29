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
#include "gridExecution.h"
#include <unordered_map>

using behave::nonnegative;
using behave::runGrid;

namespace
{
template<class... Fields>
bool constantFields(const Fields&... fields)
{
    for (bool constant : {fields.isConstant()...})
        if (!constant) return false;
    return true;
}

// Scalar-only inputs have one result. Calculate the first active cell and
// broadcast its outputs, preserving masked cells and categorical status.
template<class Worker, bool variableWork = false, class Calculate>
void runModule(GridShape shape, ExecutionOptions options, const unsigned char* mask,
    CellStatus* statuses, std::initializer_list<double*> outputs, bool uniform,
    Calculate calculate, ContainAdapterEnums::ContainStatus::ContainStatusEnum* containment = nullptr)
{
    const auto count = shape.cellCount();
    if (!uniform || count <= 1)
    {
        runGrid<Worker, variableWork>(shape, options, mask, statuses, outputs, calculate);
        return;
    }
    std::size_t first = 0;
    while (mask && first < count && !mask[first]) ++first;
    CellStatus status = CellStatus::Masked;
    runGrid<Worker>({1, first < count ? 1u : 0u}, options, nullptr, &status, {},
        [&](Worker& worker, std::size_t) { return calculate(worker, first); });
    const double missing = std::numeric_limits<double>::quiet_NaN();
    for (auto output : outputs)
    {
        if (!output) continue;
        const double value = status == CellStatus::Success ? output[first] : missing;
        for (std::size_t i = 0; i < count; ++i) output[i] = mask && !mask[i] ? missing : value;
    }
    if (statuses)
        for (std::size_t i = 0; i < count; ++i) statuses[i] = mask && !mask[i] ? CellStatus::Masked : status;
    if (containment && status == CellStatus::Success)
        for (std::size_t i = first + 1; i < count; ++i)
            if (!mask || mask[i]) containment[i] = containment[first];
}
}

std::size_t GridShape::cellCount() const
{
    if (rows && columns > std::numeric_limits<std::size_t>::max() / rows)
    {
        throw std::overflow_error("Grid dimensions overflow size_t");
    }
    return rows * columns;
}

bool BehaveGrid::hasOpenMP()
{
#ifdef BEHAVE_HAS_OPENMP
    return true;
#else
    return false;
#endif
}

bool BehaveGrid::hasOpenMPTarget()
{
#ifdef BEHAVE_OPENMP_TARGET
    return true;
#else
    return false;
#endif
}

int BehaveGrid::targetDeviceCount()
{
#ifdef BEHAVE_OPENMP_TARGET
    return omp_get_num_devices();
#else
    return 0;
#endif
}

void BehaveGrid::runIgnite(GridShape shape, const IgniteGridInputs& in,
    const IgniteGridOutputs& out, ExecutionOptions options) const
{
    runModule<Ignite>(shape, options, in.activeMask, out.status,
        {out.firebrandProbability, out.fuelTemperature},
        constantFields(in.moistureOneHour, in.airTemperature, in.sunShade),
        [&](Ignite& ignite, std::size_t i) {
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
    runModule<Safety>(shape, options, in.activeMask, out.status,
        {out.separationDistance, out.zoneRadius, out.zoneArea},
        constantFields(in.flameHeight, in.areaPerPerson, in.areaPerEquipment, in.numberOfPersonnel,
            in.numberOfEquipment),
        [&](Safety& safety, std::size_t i) {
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
    runModule<VaporPressureDeficitCalculator>(shape, options, in.activeMask, out.status,
        {out.deficit, out.actual, out.saturated},
        constantFields(in.temperature, in.relativeHumidity),
        [&](VaporPressureDeficitCalculator& vpd, std::size_t i) {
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
    runModule<FineDeadFuelMoistureTool>(shape, options, in.activeMask, out.status,
        {out.moisture, out.reference, out.correction},
        constantFields(in.aspect, in.dryBulb, in.elevation, in.month,
            in.relativeHumidity, in.shading, in.slope, in.timeOfDay),
        [&](FineDeadFuelMoistureTool& tool, std::size_t i) {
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
    runModule<SlopeTool>(shape, options, in.activeMask, out.status,
        {out.slope, out.horizontalDistance, out.elevationChange},
        constantFields(in.mapRepresentativeFraction, in.mapDistance, in.contourInterval, in.numberOfContours),
        [&](SlopeTool& tool, std::size_t i) {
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
    runModule<Spot, true>(shape, options, in.activeMask, out.status, {out.flatDistance, out.mountainDistance},
        constantFields(in.location, in.canopyMode, in.ridgeToValleyDistance, in.ridgeToValleyElevation,
            in.downwindCoverHeight, in.windSpeedAtTwentyFeet, in.flameLength, in.pileFlameHeight,
            in.treeHeight, in.dbh, in.torchingTrees, in.species),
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
    runModule<Worker>(shape, options, in.activeMask, out.status, {out.probability},
        constantFields(in.speciesCode, in.equation, in.dbh, in.treeHeight,
            in.crownRatio, in.boleCharHeight, in.flameLengthOrScorchHeight, in.severity),
        [&](Worker& worker, std::size_t i) {
            const auto equation = in.equation[i];
            const auto code = in.speciesCode[i];
            if (code.empty() || !nonnegative(in.dbh[i]) || in.dbh[i] == 0 ||
                (equation != EquationType::crown_scorch && equation != EquationType::bole_char))
                return CellStatus::InvalidInput;
            auto& model = worker.model;
            if (model.getSpeciesCode() != code || model.getEquationType() != equation)
            {
                if (!model.updateInputsForSpeciesCodeAndEquationType(code, equation))
                    return CellStatus::InvalidInput;
                model.setSpeciesCode(code);
            }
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
    bool fixedResources = true;
    for (std::size_t j = 0; j < in.resourceCount; ++j)
    {
        const auto& r = in.resources[j];
        if (!constantFields(r.arrival, r.duration, r.productionRate, r.baseCost, r.hourlyCost))
        {
            fixedResources = false;
            break;
        }
    }
    const bool fixedExceptRate = fixedResources && constantFields(in.reportSize, in.attackDistance,
        in.lengthToWidthRatio, in.fireStartMinutes);
    struct Crew : ContainAdapter
    {
        bool loaded = false;
        std::unordered_map<double, std::size_t> completedRates;
    };
    runModule<Crew, true>(shape, options, in.activeMask, out.status,
        {out.finalCost, out.fireLineLength, out.fireSize, out.timeSinceReport},
        fixedExceptRate && in.reportRate.isConstant(),
        [&](Crew& model, std::size_t i) {
            if (!nonnegative(in.reportSize[i]) || in.reportSize[i] == 0 || !nonnegative(in.reportRate[i])
                || !nonnegative(in.attackDistance[i]) || !std::isfinite(in.lengthToWidthRatio[i])
                || in.lengthToWidthRatio[i] < 1 || in.fireStartMinutes[i] < 0 || in.fireStartMinutes[i] >= 1440)
                return CellStatus::InvalidInput;
            // Reuse only exact rates computed by this worker in the current call.
            if (fixedExceptRate)
            {
                const auto found = model.completedRates.find(in.reportRate[i]);
                if (found != model.completedRates.end())
                {
                    const auto previous = found->second;
                    for (auto buffer : {out.finalCost, out.fireLineLength, out.fireSize, out.timeSinceReport})
                        if (buffer) buffer[i] = buffer[previous];
                    if (out.containmentStatus) out.containmentStatus[i] = out.containmentStatus[previous];
                    return CellStatus::Success;
                }
            }
            if (!fixedResources || !model.loaded)
            {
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
                model.loaded = true;
            }
            model.setReportRate(in.reportRate[i], in.speedUnits);
            model.setReportSize(in.reportSize[i], in.areaUnits);
            model.setLwRatio(in.lengthToWidthRatio[i]);
            model.setAttackDistance(in.attackDistance[i], in.lengthUnits);
            model.setFireStartTime(in.fireStartMinutes[i]);
            model.setTactic(in.tactic);
            model.doContainRun();
            if (fixedExceptRate && model.completedRates.size() < 256)
                model.completedRates.emplace(in.reportRate[i], i);
            if (out.finalCost) out.finalCost[i] = model.getFinalCost();
            if (out.fireLineLength) out.fireLineLength[i] = model.getFinalFireLineLength(out.lengthUnits);
            if (out.fireSize) out.fireSize[i] = model.getFinalFireSize(out.areaUnits);
            if (out.timeSinceReport) out.timeSinceReport[i] = model.getFinalTimeSinceReport(out.timeUnits);
            if (out.containmentStatus) out.containmentStatus[i] = model.getContainmentStatus();
            return CellStatus::Success;
        }, out.containmentStatus);
}

void BehaveGrid::runFireSize(GridShape shape, const FireSizeGridInputs& in,
    const FireSizeGridOutputs& out, ExecutionOptions options) const
{
    runModule<FireSize>(shape, options, in.activeMask, out.status,
        {out.length, out.width, out.perimeter, out.area, out.lengthToWidthRatio},
        constantFields(in.effectiveWindSpeed, in.forwardSpreadRate, in.elapsedTime),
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
