#include "gridExecution.h"
#include "crownCompute.h"
#include "surfaceFireReactionIntensity.h"
#include "windAdjustmentFactor.h"
#include "windSpeedUtility.h"
#include "surfaceTwoFuelModels.h"
#include <algorithm>
#include <array>
#include <vector>

namespace
{
using namespace behave;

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

// Only populated for landscapes with specialized vegetation. Keep scalar
// values in base units so no user arrays survive preparation.
struct Vegetation
{
    SurfaceFuelType type = SurfaceFuelType::Standard;
    double depth = 0;
    int aspenModel = 0;
    double curing = 0, dbh = 0;
    AspenFireSeverity::AspenFireSeverityEnum severity = AspenFireSeverity::Low;
    double age = 0, understory = 0, coverage = 0, basalArea = 0;
    ChaparralFuelLoadInputMode::ChaparralFuelInputLoadModeEnum mode = ChaparralFuelLoadInputMode::DirectFuelLoad;
    ChaparralFuelType::ChaparralFuelTypeEnum brush = ChaparralFuelType::NotSet;
    double dead = 0, load = 0;

    template<class Landscape>
    CellStatus read(const Landscape& land, std::size_t i)
    {
        type = land.fuelType[i];
        if (type == SurfaceFuelType::WesternAspen)
        {
            const auto& a = land.aspen;
            aspenModel = a.model[i];
            curing = FractionUnits::toBaseUnits(a.curing[i], a.curingUnits);
            dbh = LengthUnits::fromBaseUnits(LengthUnits::toBaseUnits(a.dbh[i], a.dbhUnits), LengthUnits::Inches);
            severity = a.severity[i];
            if (aspenModel < 1 || aspenModel > 5 || !nonnegative(curing) || curing > 1 || !nonnegative(dbh))
                return CellStatus::InvalidInput;
            depth = WesternAspen().getAspenFuelBedDepth(aspenModel);
        }
        else if (type == SurfaceFuelType::PalmettoGallberry)
        {
            const auto& p = land.palmetto;
            age = p.ageOfRough[i];
            understory = LengthUnits::toBaseUnits(p.understoryHeight[i], p.heightUnits);
            coverage = FractionUnits::toBaseUnits(p.coverage[i], p.coverageUnits);
            basalArea = BasalAreaUnits::toBaseUnits(p.overstoryBasalArea[i], p.basalAreaUnits);
            if (!nonnegative(age) || age == 0 || !nonnegative(understory) || understory == 0 ||
                !nonnegative(coverage) || coverage > 1 || !nonnegative(basalArea)) return CellStatus::InvalidInput;
            depth = PalmettoGallberry().calculatePalmettoGallberyFuelBedDepth(understory);
        }
        else if (type == SurfaceFuelType::Chaparral)
        {
            const auto& c = land.chaparral;
            mode = c.mode[i];
            depth = LengthUnits::toBaseUnits(c.depth[i], c.depthUnits);
            dead = c.deadFraction[i];
            if (!nonnegative(depth) || depth == 0 || !nonnegative(dead) || dead > 1) return CellStatus::InvalidInput;
            if (mode == ChaparralFuelLoadInputMode::DirectFuelLoad)
            {
                load = LoadingUnits::toBaseUnits(c.totalLoad[i], c.loadUnits);
                if (!nonnegative(load)) return CellStatus::InvalidInput;
                if (load == 0) return CellStatus::Nonburnable;
            }
            else
            {
                brush = c.type[i];
                if (mode != ChaparralFuelLoadInputMode::FuelLoadFromDepthAndChaparralType ||
                    (brush != ChaparralFuelType::Chamise && brush != ChaparralFuelType::MixedBrush))
                    return CellStatus::InvalidInput;
            }
        }
        else return CellStatus::InvalidInput;
        return CellStatus::Success;
    }

    void configurePalmetto(SurfaceInputs& inputs) const
    {
        inputs.setIsUsingPalmettoGallberry(true);
        inputs.setPalmettoGallberryAgeOfRough(age);
        inputs.setPalmettoGallberryHeightOfUnderstory(understory, LengthUnits::Feet);
        inputs.setPalmettoGallberryPalmettoCoverage(coverage, FractionUnits::Fraction);
        inputs.setPalmettoGallberryOverstoryBasalArea(basalArea, BasalAreaUnits::SquareFeetPerAcre);
    }

    void configurePalmetto(Surface& surface) const
    {
        surface.setIsUsingPalmettoGallberry(true);
        surface.setAgeOfRough(age);
        surface.setHeightOfUnderstory(understory, LengthUnits::Feet);
        surface.setPalmettoCoverage(coverage, FractionUnits::Fraction);
        surface.setOverstoryBasalArea(basalArea, BasalAreaUnits::SquareFeetPerAcre);
    }

    template<class Inputs>
    void configure(Inputs& inputs) const
    {
        if (type == SurfaceFuelType::WesternAspen)
        {
            inputs.setIsUsingWesternAspen(true);
            inputs.setAspenFuelModelNumber(aspenModel);
            inputs.setAspenCuringLevel(curing, FractionUnits::Fraction);
            inputs.setAspenDBH(dbh, LengthUnits::Inches);
            inputs.setAspenFireSeverity(severity);
        }
        else if (type == SurfaceFuelType::PalmettoGallberry)
        {
            configurePalmetto(inputs);
        }
        else
        {
            inputs.setIsUsingChaparral(true);
            inputs.setChaparralFuelBedDepth(depth, LengthUnits::Feet);
            inputs.setChaparralFuelLoadInputMode(mode);
            inputs.setChaparralFuelDeadLoadFraction(dead);
            inputs.setChaparralFuelType(brush);
            inputs.setChaparralTotalFuelLoad(load, LoadingUnits::PoundsPerSquareFoot);
        }
    }
};

// One entry per model per worker, valid for one grid call. Keep the last
// exact moisture tuple even for array inputs. Dynamic load transfer depends
// on live herbaceous moisture, so a model number alone is insufficient.
class FuelCache
{
    using Moistures = std::array<double, 5>;
    struct Entry
    {
        bool checked = false;
        bool valid = false;
        CellStatus status;
        double depth;
        Moistures moisture;
        PreparedFuel fuel;
    };

    const FuelModels& fuels_;
    SurfaceInputs inputs_;
    SurfaceFuelbedIntermediates bed_;
    SurfaceFireReactionIntensity reaction_;
    Entry entries_[FuelConstants::MaxFuelModels];

public:
    explicit FuelCache(const FuelModels& fuels) : fuels_(fuels), bed_(fuels, inputs_), reaction_(bed_) {}

    CellStatus check(const SurfaceGridInputs& in, std::size_t i, double& depth)
    {
        const int model = in.fuelModelNumber[i];
        if (model < 1 || model >= FuelConstants::MaxFuelModels || !validInputs(in, i))
            return CellStatus::InvalidInput;
        auto& entry = entries_[model];
        if (!entry.checked)
        {
            entry.checked = true;
            if (!fuels_.isFuelModelDefined(model)) entry.status = CellStatus::InvalidInput;
            else if (fuels_.isAllFuelLoadZero(model)) entry.status = CellStatus::Nonburnable;
            else
            {
                entry.status = CellStatus::Success;
                entry.depth = fuels_.getFuelbedDepth(model, LengthUnits::Feet);
            }
        }
        if (entry.status == CellStatus::Success) depth = entry.depth;
        return entry.status;
    }

    PreparedFuel specialized(const Vegetation& vegetation, const SurfaceGridInputs& in, std::size_t i)
    {
        SurfaceInputs inputs;
        vegetation.configure(inputs);
        inputs.setMoistureOneHour(in.moistureOneHour[i], in.moistureUnits);
        inputs.setMoistureTenHour(in.moistureTenHour[i], in.moistureUnits);
        inputs.setMoistureHundredHour(in.moistureHundredHour[i], in.moistureUnits);
        inputs.setMoistureLiveHerbaceous(in.moistureLiveHerbaceous[i], in.moistureUnits);
        inputs.setMoistureLiveWoody(in.moistureLiveWoody[i], in.moistureUnits);
        SurfaceFuelbedIntermediates bed(fuels_, inputs);
        bed.calculateFuelbedIntermediates(0);
        SurfaceFireReactionIntensity reaction(bed);
        return prepareFuel(bed, reaction.calculateReactionIntensity());
    }

    const PreparedFuel& get(int model, const SurfaceGridInputs& in, std::size_t i)
    {
        auto& entry = entries_[model];
        const Moistures moisture{{in.moistureOneHour[i], in.moistureTenHour[i], in.moistureHundredHour[i],
            in.moistureLiveHerbaceous[i], in.moistureLiveWoody[i]}};
        if (!entry.valid || entry.moisture != moisture)
        {
            inputs_.setFuelModelNumber(model);
            inputs_.setMoistureOneHour(moisture[0], in.moistureUnits);
            inputs_.setMoistureTenHour(moisture[1], in.moistureUnits);
            inputs_.setMoistureHundredHour(moisture[2], in.moistureUnits);
            inputs_.setMoistureLiveHerbaceous(moisture[3], in.moistureUnits);
            inputs_.setMoistureLiveWoody(moisture[4], in.moistureUnits);
            bed_.calculateFuelbedIntermediates(model);
            entry.fuel = prepareFuel(bed_, reaction_.calculateReactionIntensity());
            entry.moisture = moisture;
            entry.valid = true;
        }
        return entry.fuel;
    }
};

struct SurfaceCell
{
    PreparedFuel fuel;
    SpreadInputs inputs;
    bool needDirection, needFlame;
};

struct SurfaceResult
{
    double rate, direction, intensity, flame;
};

struct CrownCell
{
    PreparedFuel fuel, model10;
    SpreadInputs inputs;
    Canopy canopy;
    double openWind, adjustment;
    bool scott;
};

struct CrownCellResult
{
    FireBehavior finalFire;
    double surfaceRate, crownRate;
    FireType::FireTypeEnum type;
};

#ifdef BEHAVE_OPENMP_TARGET
#pragma omp declare target
#endif
inline SurfaceResult compute(const SurfaceCell& cell)
{
    const auto result = spread(cell.fuel, cell.inputs, false, false, cell.needDirection);
    const double intensity = firelineIntensity(result.rate, cell.fuel.reactionIntensity, cell.fuel.residenceTime);
    return {result.rate, result.direction, intensity, cell.needFlame ? flameLength(intensity) : 0.0};
}

inline CrownResult evaluateCrown(const CrownCell& cell, const FireBehavior& surface, double& criticalWind)
{
    const SpreadInputs level{0.4 * cell.openWind, 0, 0, 0, false};
    const double model10Rate = spread(cell.model10, level, false, false, false).rate;
    double rateAtActiveWind = 0.0;
    if (cell.scott)
    {
        auto critical = cell.inputs;
        criticalWind = activeWind(cell.canopy.density,
            cell.model10.reactionIntensity, cell.model10.heatSink);
        critical.midflameWind = cell.adjustment * criticalWind;
        rateAtActiveWind = spread(cell.fuel, critical, false, false, false).rate;
    }
    return finishCrown(cell.canopy, surface, model10Rate, cell.scott, rateAtActiveWind);
}

inline CrownCellResult compute(const CrownCell& cell)
{
    const auto& fuel = cell.fuel;
    const double rate = spread(fuel, cell.inputs, false, false, false).rate;
    const double intensity = firelineIntensity(rate, fuel.reactionIntensity, fuel.residenceTime);
    const FireBehavior surface{rate, fuel.reactionIntensity * fuel.residenceTime, intensity, flameLength(intensity)};
    double criticalWind = 0;
    const auto result = evaluateCrown(cell, surface, criticalWind);
    return {result.finalFire, rate, result.crown.rate, result.type};
}
#ifdef BEHAVE_OPENMP_TARGET
#pragma omp end declare target
#endif

double windSpeed(double speed, SpeedUnits::SpeedUnitsEnum units, WindHeightInputMode::WindHeightInputModeEnum height)
{
    const double wind = SpeedUnits::toBaseUnits(speed, units);
    return height == WindHeightInputMode::TenMeter ?
        WindSpeedUtility().windSpeedAtTwentyFeetFromTenMeter(wind) : wind;
}

double windSpeed(const SurfaceGridInputs& in, std::size_t i)
{
    return windSpeed(in.windSpeed[i], in.windSpeedUnits, in.windHeight);
}

SpreadInputs environment(const SurfaceGridInputs& in, std::size_t i, double midflame)
{
    return {midflame, in.windDirection[i] == 360 ? 0.0 : in.windDirection[i],
        SlopeUnits::toBaseUnits(in.slope[i], in.slopeUnits), in.aspect[i],
        in.orientation == WindAndSpreadOrientationMode::RelativeToNorth};
}

double adjustment(const SurfaceGridInputs& in, double depth, std::size_t i,
    double height, double ratio, bool useRatio)
{
    const double cover = FractionUnits::toBaseUnits(in.canopyCover[i], in.coverUnits);
    WindAjustmentFactor factor;
    return useRatio ? factor.calculateWindAdjustmentFactorWithCrownRatio(cover, height, ratio, depth) :
        factor.calculateWindAdjustmentFactorWithoutCrownRatio(cover, height, depth);
}

double surfaceAdjustment(const SurfaceGridInputs& in, double depth, std::size_t i)
{
    if (in.windHeight == WindHeightInputMode::DirectMidflame) return 1.0;
    return adjustment(in, depth, i, LengthUnits::toBaseUnits(in.canopyHeight[i], in.canopyHeightUnits),
        FractionUnits::toBaseUnits(in.crownRatio[i], in.crownRatioUnits), true);
}

template<class Cell, class Prepare, class Store>
void runSpreadGrid(const FuelModels& fuels, GridShape shape, ExecutionOptions options,
    const unsigned char* mask, CellStatus* statuses, std::initializer_list<double*> outputs,
    Prepare prepare, Store store)
{
    if (options.backend == ExecutionBackend::OpenMPTarget)
    {
#ifdef BEHAVE_OPENMP_TARGET
        const auto count = shape.cellCount();
        if (!count) return;
        using Result = decltype(compute(Cell{}));
        std::vector<Cell> cells(count);
        std::vector<Result> results(count);
        std::vector<CellStatus> scratch(statuses ? 0 : count);
        auto* state = statuses ? statuses : scratch.data();
        auto* input = cells.data();
        auto* output = results.data();
        // Object-based fuel preparation stays on the host. Only plain numeric
        // records cross the device boundary. Masked cells never read inputs.
        runGrid<FuelCache>(shape, {ExecutionBackend::OpenMP, options.numThreads}, mask, state, outputs,
            [&](FuelCache& cache, std::size_t i) { return prepare(cache, i, input[i]); }, fuels);
#pragma omp target teams distribute parallel for map(to: input[0:count], state[0:count]) map(from: output[0:count])
        for (std::size_t i = 0; i < count; ++i)
        {
            if (state[i] == CellStatus::Success) output[i] = compute(input[i]);
        }
        for (std::size_t i = 0; i < count; ++i)
        {
            if (state[i] == CellStatus::Success) store(i, output[i]);
        }
#else
        throw std::runtime_error("Behave was built without OpenMP target support");
#endif
        return;
    }
    runGrid<FuelCache>(shape, options, mask, statuses, outputs,
        [&](FuelCache& cache, std::size_t i) {
            Cell cell;
            const auto status = prepare(cache, i, cell);
            if (status == CellStatus::Success) store(i, compute(cell));
            return status;
        }, fuels);
}

// Additional CPU outputs for a single direction. Keep the ordinary
// maximum-spread path free of ellipse and directional calculations.
struct SurfaceValues
{
    double rate = 0, direction = 0, intensity = 0, flame = 0;
    double vectorRate = 0, vectorIntensity = 0, vectorFlame = 0;
    double lengthToWidth = 1.0;
    double mortality = std::numeric_limits<double>::quiet_NaN();
};

CellStatus standardFuel(FuelCache& cache, const FuelModels& fuels, const SurfaceGridInputs& in,
    std::size_t i, int model, bool directional, bool needRatio, SurfaceValues& values)
{
    if (model < 1 || model >= FuelConstants::MaxFuelModels || !fuels.isFuelModelDefined(model))
        return CellStatus::InvalidInput;
    if (fuels.isAllFuelLoadZero(model)) return CellStatus::Nonburnable;
    double wind = windSpeed(in, i);
    if (in.windHeight != WindHeightInputMode::DirectMidflame)
    {
        wind *= adjustment(in, fuels.getFuelbedDepth(model, LengthUnits::Feet), i,
            LengthUnits::toBaseUnits(in.canopyHeight[i], in.canopyHeightUnits),
            FractionUnits::toBaseUnits(in.crownRatio[i], in.crownRatioUnits), true);
    }
    const auto& fuel = cache.get(model, in, i);
    const auto result = spread(fuel, environment(in, i, wind), false, directional || needRatio, true);
    values.rate = result.rate;
    values.direction = result.direction;
    values.intensity = firelineIntensity(result.rate, fuel.reactionIntensity, fuel.residenceTime);
    values.flame = flameLength(values.intensity);
    if (directional || needRatio)
    {
        FireSize ellipse;
        ellipse.calculateFireBasicDimensions(false, result.effectiveWind, SpeedUnits::FeetPerMinute,
            result.rate, SpeedUnits::FeetPerMinute);
        values.lengthToWidth = ellipse.getFireLengthToWidthRatio();
        if (directional)
        {
            values.vectorRate = directionalRate(result.rate, result.direction, ellipse,
                in.directionOfInterest[i], in.directionMode);
            values.vectorIntensity = firelineIntensity(values.vectorRate, fuel.reactionIntensity, fuel.residenceTime);
            values.vectorFlame = flameLength(values.vectorIntensity);
        }
    }
    return CellStatus::Success;
}

CellStatus twoFuels(FuelCache& cache, const FuelModels& fuels, const SurfaceGridInputs& in,
    std::size_t i, bool directional, SurfaceValues& values)
{
    const auto& mix = in.twoFuel;
    const double cover = FractionUnits::toBaseUnits(mix.firstFuelCoverage[i], mix.coverageUnits);
    if (!nonnegative(cover) || cover > 1.0 || mix.method < TwoFuelModelsMethod::Arithmetic
        || mix.method > TwoFuelModelsMethod::TwoDimensional) return CellStatus::InvalidInput;
    if (cover == 0 || cover == 1)
        return standardFuel(cache, fuels, in, i, cover == 1 ? in.fuelModelNumber[i] :
            mix.secondFuelModelNumber[i], directional, false, values);

    SurfaceValues first, second;
    const auto a = standardFuel(cache, fuels, in, i, in.fuelModelNumber[i], directional, false, first);
    const auto b = standardFuel(cache, fuels, in, i, mix.secondFuelModelNumber[i], directional,
        mix.method == TwoFuelModelsMethod::TwoDimensional, second);
    if (a == CellStatus::InvalidInput || b == CellStatus::InvalidInput) return CellStatus::InvalidInput;
    if (a == CellStatus::Nonburnable && b == CellStatus::Nonburnable) return CellStatus::Nonburnable;
    // Follow the point module's selection rules independently for each bearing.
    values = cover < 0.001 ? second : first;
    if (cover >= 0.001 && cover <= 0.999)
    {
        values.intensity = std::max(first.intensity, second.intensity);
        values.flame = std::max(first.flame, second.flame);
        values.vectorIntensity = std::max(first.vectorIntensity, second.vectorIntensity);
        values.vectorFlame = std::max(first.vectorFlame, second.vectorFlame);
    }
    values.rate = SurfaceTwoFuelModels::combineRates(mix.method, first.rate, second.rate, cover, second.lengthToWidth);
    if (directional)
        values.vectorRate = SurfaceTwoFuelModels::combineRates(mix.method, first.vectorRate,
            second.vectorRate, cover, second.lengthToWidth);
    return CellStatus::Success;
}

CellStatus vegetation(Surface& surface, const SurfaceGridInputs& in, std::size_t i,
    bool directional, SurfaceValues& values)
{
    surface.initializeMembers();
    surface.updateSurfaceInputs(0, in.moistureOneHour[i], in.moistureTenHour[i], in.moistureHundredHour[i],
        in.moistureLiveHerbaceous[i], in.moistureLiveWoody[i], in.moistureUnits, in.windSpeed[i],
        in.windSpeedUnits, in.windHeight, in.windDirection[i], in.orientation, in.slope[i], in.slopeUnits,
        in.aspect[i], in.canopyCover[i], in.coverUnits, in.canopyHeight[i], in.canopyHeightUnits,
        in.crownRatio[i], in.crownRatioUnits);
    Vegetation vegetation;
    const auto status = vegetation.read(in, i);
    if (status != CellStatus::Success) return status;
    vegetation.configure(surface);

    const auto intensity = FirelineIntensityUnits::BtusPerFootPerSecond;
    if (directional)
    {
        surface.doSurfaceRunInDirectionOfInterest(in.directionOfInterest[i], in.directionMode);
        values.vectorRate = surface.getSpreadRateInDirectionOfInterest(SpeedUnits::FeetPerMinute);
        values.vectorIntensity = surface.getFirelineIntensityInDirectionOfInterest(intensity);
        values.vectorFlame = surface.getFlameLengthInDirectionOfInterest(LengthUnits::Feet);
    }
    else surface.doSurfaceRunInDirectionOfMaxSpread();
    values.rate = surface.getSpreadRate(SpeedUnits::FeetPerMinute);
    values.direction = surface.getDirectionOfMaxSpread();
    values.intensity = surface.getFirelineIntensity(intensity);
    values.flame = surface.getFlameLength(LengthUnits::Feet);
    if (in.fuelType[i] == SurfaceFuelType::WesternAspen)
        values.mortality = surface.getAspenMortality(FractionUnits::Fraction);
    return CellStatus::Success;
}

void runExtendedSurface(const FuelModels& fuels, GridShape shape, const SurfaceGridInputs& in,
    const SurfaceGridOutputs& out, ExecutionOptions options)
{
    struct Worker
    {
        FuelCache cache;
        Surface surface;
        explicit Worker(const FuelModels& fuels) : cache(fuels), surface(fuels) {}
    };
    const bool directional = out.directionalSpreadRate || out.directionalFirelineIntensity || out.directionalFlameLength;
    runGrid<Worker>(shape, options, in.activeMask, out.status,
        {out.spreadRate, out.flameLength, out.firelineIntensity, out.directionOfMaxSpread,
         out.directionalSpreadRate, out.directionalFirelineIntensity, out.directionalFlameLength},
        [&](Worker& worker, std::size_t i) {
            if (!validInputs(in, i) || (directional && !std::isfinite(in.directionOfInterest[i])))
                return CellStatus::InvalidInput;
            SurfaceValues v;
            CellStatus status;
            if (in.fuelType[i] == SurfaceFuelType::Standard)
                status = standardFuel(worker.cache, fuels, in, i, in.fuelModelNumber[i], directional, false, v);
            else if (in.fuelType[i] == SurfaceFuelType::TwoFuel)
                status = twoFuels(worker.cache, fuels, in, i, directional, v);
            else status = vegetation(worker.surface, in, i, directional, v);
            if (status != CellStatus::Success) return status;
            if (out.spreadRate) out.spreadRate[i] = SpeedUnits::fromBaseUnits(v.rate, out.spreadRateUnits);
            if (out.directionOfMaxSpread) out.directionOfMaxSpread[i] = v.direction;
            if (out.flameLength) out.flameLength[i] = LengthUnits::fromBaseUnits(v.flame, out.flameLengthUnits);
            if (out.firelineIntensity) out.firelineIntensity[i] = FirelineIntensityUnits::fromBaseUnits(v.intensity, out.intensityUnits);
            if (out.directionalSpreadRate) out.directionalSpreadRate[i] = SpeedUnits::fromBaseUnits(v.vectorRate, out.spreadRateUnits);
            if (out.directionalFirelineIntensity)
                out.directionalFirelineIntensity[i] = FirelineIntensityUnits::fromBaseUnits(v.vectorIntensity, out.intensityUnits);
            if (out.directionalFlameLength) out.directionalFlameLength[i] = LengthUnits::fromBaseUnits(v.vectorFlame, out.flameLengthUnits);
            if (out.aspenMortality) out.aspenMortality[i] = v.mortality;
            return CellStatus::Success;
        }, fuels);
}

void storeSurface(const SurfaceGridOutputs& out, std::size_t i, const SurfaceResult& result)
{
    if (out.spreadRate) out.spreadRate[i] = SpeedUnits::fromBaseUnits(result.rate, out.spreadRateUnits);
    if (out.flameLength) out.flameLength[i] = LengthUnits::fromBaseUnits(result.flame, out.flameLengthUnits);
    if (out.firelineIntensity)
        out.firelineIntensity[i] = FirelineIntensityUnits::fromBaseUnits(result.intensity, out.intensityUnits);
    if (out.directionOfMaxSpread) out.directionOfMaxSpread[i] = result.direction;
}
}

namespace
{
// Keep invalid weather separate from static cell status so later steps can recover.
struct MoistureState
{
    int model = 0;
    std::array<double, 5> last{};
    FractionUnits::FractionUnitsEnum units = FractionUnits::Fraction;
    bool valid = false;

    void update(FuelCache& cache, const SurfaceGridInputs& in, std::size_t i,
        PreparedFuel& fuel, PreparedFuel* model10 = nullptr, const Vegetation* vegetation = nullptr)
    {
        const std::array<double, 5> next{{in.moistureOneHour[i], in.moistureTenHour[i],
            in.moistureHundredHour[i], in.moistureLiveHerbaceous[i], in.moistureLiveWoody[i]}};
        if (valid && units == in.moistureUnits && last == next) return;
        valid = std::all_of(next.begin(), next.end(), nonnegative);
        if (!valid) return;
        last = next;
        units = in.moistureUnits;
        if (!model && !vegetation) return; // Nonburnable cells still validate moisture.
        fuel = vegetation ? cache.specialized(*vegetation, in, i) : cache.get(model, in, i);
        if (model10) *model10 = cache.get(10, in, i);
    }
};

struct CrownMoisture
{
    MoistureState surface;
    double height = 0, base = 0, foliar = -1;

    void update(FuelCache& cache, const CrownGridInputs& in, std::size_t i, CrownCell& cell,
        const Vegetation* vegetation = nullptr)
    {
        surface.update(cache, in, i, cell.fuel, &cell.model10, vegetation);
        if (!surface.model && !vegetation) return;
        const double next = FractionUnits::toBaseUnits(in.moistureFoliar[i], in.moistureUnits);
        if (foliar == next) return;
        foliar = next;
        if (nonnegative(foliar))
            cell.canopy = prepareCanopy(height, base, cell.canopy.density, foliar);
    }
};

void validatePreparedOutputs(const SurfaceGridOutputs& out)
{
    if (out.directionalSpreadRate || out.directionalFirelineIntensity || out.directionalFlameLength || out.aspenMortality)
        throw std::invalid_argument("Prepared surface grids support maximum spread outputs only");
}

// Validate the static fields independently of the first weather sample.
void clearWeather(SurfaceGridInputs& in)
{
    in.windSpeed = in.windDirection = 0.0;
    in.moistureOneHour = in.moistureTenHour = in.moistureHundredHour = 0.0;
    in.moistureLiveHerbaceous = in.moistureLiveWoody = 0.0;
}
}

struct PreparedSurfaceGrid::Data
{
    struct Cell
    {
        PreparedFuel fuel;
        MoistureState moisture;
        SpreadInputs environment;
        double adjustment;
        CellStatus status;
    };
    explicit Data(const FuelModels& table) : fuels(table) {}
    FuelModels fuels;
    GridShape shape;
    SpeedUnits::SpeedUnitsEnum units;
    WindHeightInputMode::WindHeightInputModeEnum height;
    std::vector<Cell> cells;
};

PreparedSurfaceGrid BehaveGrid::prepareSurface(GridShape shape, const SurfaceGridInputs& inputs,
    ExecutionOptions options) const
{
    if (!inputs.fuelType.isConstant() || inputs.fuelType[0] != SurfaceFuelType::Standard)
        throw std::invalid_argument("Prepared surface grids require scalar Standard fuel type");
    auto data = std::make_shared<PreparedSurfaceGrid::Data>(fuels_);
    data->shape = shape;
    data->units = inputs.windSpeedUnits;
    data->height = inputs.windHeight;
    data->cells.resize(shape.cellCount());
    auto in = inputs;
    clearWeather(in);
    runGrid<FuelCache>(shape, options, nullptr, nullptr, {},
        [&](FuelCache& cache, std::size_t i) {
            auto& cell = data->cells[i];
            double depth;
            cell.status = in.activeMask && !in.activeMask[i] ? CellStatus::Masked : cache.check(in, i, depth);
            if (cell.status == CellStatus::Success) cell.moisture.model = in.fuelModelNumber[i];
            if (cell.status == CellStatus::Success || cell.status == CellStatus::Nonburnable)
                cell.moisture.update(cache, inputs, i, cell.fuel);
            if (cell.status != CellStatus::Success) return cell.status;
            cell.environment = environment(in, i, 0.0);
            cell.adjustment = surfaceAdjustment(in, depth, i);
            return cell.status;
        }, fuels_);
    return PreparedSurfaceGrid(data);
}

std::size_t PreparedSurfaceGrid::storageBytes() const
{
    return sizeof(Data) + data_->cells.capacity() * sizeof(Data::Cell);
}

void PreparedSurfaceGrid::run(GridField<double> speed, GridField<double> direction,
    const SurfaceGridOutputs& out, ExecutionOptions options) const
{
    validatePreparedOutputs(out);
    struct Worker {};
    runGrid<Worker>(data_->shape, options, nullptr, out.status,
        {out.spreadRate, out.flameLength, out.firelineIntensity, out.directionOfMaxSpread},
        [&](Worker&, std::size_t i) {
            const auto& cell = data_->cells[i];
            if (cell.status == CellStatus::Masked) return cell.status;
            if (!nonnegative(speed[i]) || !nonnegative(direction[i]) || direction[i] > 360)
                return CellStatus::InvalidInput;
            if (!cell.moisture.valid) return CellStatus::InvalidInput;
            if (cell.status != CellStatus::Success) return cell.status;
            auto env = cell.environment;
            env.midflameWind = windSpeed(speed[i], data_->units, data_->height) * cell.adjustment;
            env.windDirection = direction[i] == 360 ? 0.0 : direction[i];
            storeSurface(out, i, compute(SurfaceCell{cell.fuel, env,
                out.directionOfMaxSpread != nullptr, out.flameLength != nullptr}));
            return CellStatus::Success;
        });
}

void BehaveGrid::runSurface(GridShape shape, const SurfaceGridInputs& in,
    const SurfaceGridOutputs& out, ExecutionOptions options) const
{
    if (!in.fuelType.isConstant() || in.fuelType[0] != SurfaceFuelType::Standard ||
        out.directionalSpreadRate || out.directionalFirelineIntensity || out.directionalFlameLength || out.aspenMortality)
    {
        if (options.backend == ExecutionBackend::OpenMPTarget)
            throw std::invalid_argument("Extended surface calculations require CPU execution");
        if (out.aspenMortality)
            std::fill_n(out.aspenMortality, shape.cellCount(), std::numeric_limits<double>::quiet_NaN());
        runExtendedSurface(fuels_, shape, in, out, options);
        return;
    }
    runSpreadGrid<SurfaceCell>(fuels_, shape, options, in.activeMask, out.status,
        {out.spreadRate, out.flameLength, out.firelineIntensity, out.directionOfMaxSpread},
        [&](FuelCache& cache, std::size_t i, SurfaceCell& cell) {
            double depth;
            const auto status = cache.check(in, i, depth);
            if (status != CellStatus::Success) return status;
            const double midflame = windSpeed(in, i) * surfaceAdjustment(in, depth, i);
            cell = {cache.get(in.fuelModelNumber[i], in, i), environment(in, i, midflame),
                out.directionOfMaxSpread != nullptr, out.flameLength != nullptr};
            return CellStatus::Success;
        },
        [&](std::size_t i, const SurfaceResult& result) {
            storeSurface(out, i, result);
        });
}

namespace
{
void validateCrown(const CrownGridInputs& in)
{
    if (!in.fuelType.isConstant() || in.fuelType[0] != SurfaceFuelType::Standard)
        throw std::invalid_argument("Crown grids require standard surface fuels");
    if (in.windHeight == WindHeightInputMode::DirectMidflame)
        throw std::invalid_argument("Crown requires 20-foot or 10-meter wind");
}

CellStatus prepareCrownCell(FuelCache& cache, const CrownGridInputs& in, std::size_t i, CrownCell& cell,
    CrownMoisture* moisture = nullptr, bool allowSurfaceOnly = false, const Vegetation* vegetation = nullptr)
{
    double depth = vegetation ? vegetation->depth : 0;
    const auto status = vegetation ? (validInputs(in, i) ? CellStatus::Success : CellStatus::InvalidInput)
                                   : cache.check(in, i, depth);
    if (status != CellStatus::Success) return status;
    if (!nonnegative(in.moistureFoliar[i]) || !nonnegative(in.canopyBaseHeight[i])
        || in.canopyBaseHeight[i] > in.canopyHeight[i]
        || !nonnegative(in.canopyBulkDensity[i]) || (!allowSurfaceOnly && in.canopyBulkDensity[i] == 0))
        return CellStatus::InvalidInput;
    const double height = LengthUnits::toBaseUnits(in.canopyHeight[i], in.canopyHeightUnits);
    const double base = LengthUnits::toBaseUnits(in.canopyBaseHeight[i], in.canopyHeightUnits);
    const double wind = windSpeed(in, i);
    double factor;
    if (in.windAdjustment == WindAdjustmentFactorCalculationMethod::UserInput)
    {
        factor = in.windAdjustmentFactor[i];
        if (!nonnegative(factor) || factor > 1) return CellStatus::InvalidInput;
    }
    else
    {
        factor = adjustment(in, depth, i, height, height > 0 ? (height - base) / height : 0.0,
            in.windAdjustment == WindAdjustmentFactorCalculationMethod::UseCrownRatio);
    }
    if (moisture)
    {
        moisture->surface.model = vegetation ? 0 : in.fuelModelNumber[i];
        moisture->height = height;
        moisture->base = base;
        cell.canopy.density = DensityUnits::toBaseUnits(in.canopyBulkDensity[i], in.densityUnits);
        cell.inputs = environment(in, i, 0.0);
        cell.adjustment = factor;
        cell.scott = in.method == CrownMethod::ScottAndReinhardt;
        return CellStatus::Success;
    }
    const auto canopy = behave::prepareCanopy(height, base,
        DensityUnits::toBaseUnits(in.canopyBulkDensity[i], in.densityUnits),
        FractionUnits::toBaseUnits(in.moistureFoliar[i], in.moistureUnits));
    cell = {cache.get(in.fuelModelNumber[i], in, i), cache.get(10, in, i),
        environment(in, i, factor * wind), canopy, wind, factor,
        in.method == CrownMethod::ScottAndReinhardt};
    return CellStatus::Success;
}

void storeCrown(const CrownGridOutputs& out, std::size_t i, const CrownCellResult& result)
{
    const auto& fire = result.finalFire;
    if (out.finalSpreadRate) out.finalSpreadRate[i] = SpeedUnits::fromBaseUnits(fire.rate, out.spreadRateUnits);
    if (out.finalFlameLength)
        out.finalFlameLength[i] = LengthUnits::fromBaseUnits(fire.flame, out.flameLengthUnits);
    if (out.finalFirelineIntensity)
        out.finalFirelineIntensity[i] = FirelineIntensityUnits::fromBaseUnits(fire.intensity, out.intensityUnits);
    if (out.surfaceSpreadRate)
        out.surfaceSpreadRate[i] = SpeedUnits::fromBaseUnits(result.surfaceRate, out.spreadRateUnits);
    if (out.crownSpreadRate)
        out.crownSpreadRate[i] = SpeedUnits::fromBaseUnits(result.crownRate, out.spreadRateUnits);
    if (out.fireType) out.fireType[i] = result.type;
}
}

void BehaveGrid::runCrown(GridShape shape, const CrownGridInputs& in,
    const CrownGridOutputs& out, ExecutionOptions options) const
{
    validateCrown(in);
    runSpreadGrid<CrownCell>(fuels_, shape, options, in.activeMask, out.status,
        {out.finalSpreadRate, out.finalFlameLength, out.finalFirelineIntensity,
         out.surfaceSpreadRate, out.crownSpreadRate},
        [&](FuelCache& cache, std::size_t i, CrownCell& cell) {
            return prepareCrownCell(cache, in, i, cell);
        },
        [&](std::size_t i, const CrownCellResult& result) {
            storeCrown(out, i, result);
        });
}

struct PreparedCrownGrid::Data
{
    explicit Data(const FuelModels& table) : fuels(table) {}
    FuelModels fuels;
    GridShape shape;
    SpeedUnits::SpeedUnitsEnum units;
    WindHeightInputMode::WindHeightInputModeEnum height;
    std::vector<CrownCell> cells;
    std::vector<CellStatus> statuses;
    std::vector<CrownMoisture> moisture;
};

PreparedCrownGrid BehaveGrid::prepareCrown(GridShape shape, const CrownGridInputs& inputs,
    ExecutionOptions options) const
{
    validateCrown(inputs);
    auto data = std::make_shared<PreparedCrownGrid::Data>(fuels_);
    data->shape = shape;
    data->units = inputs.windSpeedUnits;
    data->height = inputs.windHeight;
    data->cells.resize(shape.cellCount());
    data->statuses.resize(shape.cellCount());
    data->moisture.resize(shape.cellCount());
    auto in = inputs;
    clearWeather(in);
    in.moistureFoliar = 0.0;
    runGrid<FuelCache>(shape, options, in.activeMask, data->statuses.data(), {},
        [&](FuelCache& cache, std::size_t i) {
            auto& moisture = data->moisture[i];
            const auto status = prepareCrownCell(cache, in, i, data->cells[i], &moisture);
            if (status == CellStatus::Success || status == CellStatus::Nonburnable)
                moisture.update(cache, inputs, i, data->cells[i]);
            return status;
        }, fuels_);
    return PreparedCrownGrid(data);
}

std::size_t PreparedCrownGrid::storageBytes() const
{
    return sizeof(Data) + data_->cells.capacity() * sizeof(CrownCell)
        + data_->moisture.capacity() * sizeof(CrownMoisture)
        + data_->statuses.capacity() * sizeof(CellStatus);
}

void PreparedCrownGrid::run(GridField<double> speed, GridField<double> direction,
    const CrownGridOutputs& out, ExecutionOptions options) const
{
    struct Worker {};
    runGrid<Worker>(data_->shape, options, nullptr, out.status,
        {out.finalSpreadRate, out.finalFlameLength, out.finalFirelineIntensity,
         out.surfaceSpreadRate, out.crownSpreadRate},
        [&](Worker&, std::size_t i) {
            const auto status = data_->statuses[i];
            if (status == CellStatus::Masked) return status;
            if (!nonnegative(speed[i]) || !nonnegative(direction[i]) || direction[i] > 360)
                return CellStatus::InvalidInput;
            const auto& moisture = data_->moisture[i];
            if (!moisture.surface.valid || (status == CellStatus::Success && !nonnegative(moisture.foliar)))
                return CellStatus::InvalidInput;
            if (status != CellStatus::Success) return status;
            auto cell = data_->cells[i];
            cell.openWind = windSpeed(speed[i], data_->units, data_->height);
            cell.inputs.midflameWind = cell.adjustment * cell.openWind;
            cell.inputs.windDirection = direction[i] == 360 ? 0.0 : direction[i];
            storeCrown(out, i, compute(cell));
            return CellStatus::Success;
        });
}

void PreparedSurfaceGrid::runWeather(const SurfaceGridInputs& in, const SurfaceGridOutputs& out,
    ExecutionOptions options)
{
    validatePreparedOutputs(out);
    if (in.windSpeedUnits != data_->units || in.windHeight != data_->height)
        throw std::invalid_argument("Weather updates require the original wind units and height");
    if (!data_.unique()) data_ = std::make_shared<Data>(*data_);
    runGrid<FuelCache>(data_->shape, options, nullptr, nullptr, {},
        [&](FuelCache& cache, std::size_t i) {
            const auto status = data_->cells[i].status;
            if (status == CellStatus::Success || status == CellStatus::Nonburnable)
                data_->cells[i].moisture.update(cache, in, i, data_->cells[i].fuel);
            return status;
        }, data_->fuels);
    run(in.windSpeed, in.windDirection, out, options);
}

void PreparedCrownGrid::runWeather(const CrownGridInputs& in, const CrownGridOutputs& out,
    ExecutionOptions options)
{
    if (in.windSpeedUnits != data_->units || in.windHeight != data_->height)
        throw std::invalid_argument("Weather updates require the original wind units and height");
    if (!data_.unique()) data_ = std::make_shared<Data>(*data_);
    runGrid<FuelCache>(data_->shape, options, nullptr, nullptr, {},
        [&](FuelCache& cache, std::size_t i) {
            const auto status = data_->statuses[i];
            if (status == CellStatus::Success || status == CellStatus::Nonburnable)
                data_->moisture[i].update(cache, in, i, data_->cells[i]);
            return status;
        }, data_->fuels);
    run(in.windSpeed, in.windDirection, out, options);
}

struct PreparedFireBehavior::Data
{
    struct Cell
    {
        CrownCell fire{};
        CrownMoisture moisture;
        CellStatus status = CellStatus::Masked;
    };
    Data(const FuelModels& table, GridShape size, ExecutionOptions execution,
        WindHeightInputMode::WindHeightInputModeEnum windHeight)
        : fuels(table), shape(size), options(execution), height(windHeight), cells(size.cellCount()) {}
    FuelModels fuels;
    GridShape shape;
    ExecutionOptions options;
    WindHeightInputMode::WindHeightInputModeEnum height;
    std::vector<Cell> cells;
    std::vector<Vegetation> vegetation;
};

PreparedFireBehavior BehaveGrid::prepareFireBehavior(GridShape shape, const FireBehaviorGridInputs& land,
    ExecutionOptions options) const
{
    CrownGridInputs in;
    in.fuelModelNumber = land.fuelModelNumber;
    in.method = land.method;
    in.windHeight = land.windHeight;
    in.orientation = land.orientation;
    in.windAdjustment = land.windAdjustment;
    in.windAdjustmentFactor = land.windAdjustmentFactor;
    in.slope = land.slope;
    in.slopeUnits = land.slopeUnits;
    in.aspect = land.aspect;
    in.canopyCover = land.canopyCover;
    in.coverUnits = land.coverUnits;
    in.canopyHeight = land.canopyHeight;
    in.canopyBaseHeight = land.canopyBaseHeight;
    in.canopyHeightUnits = land.canopyHeightUnits;
    in.canopyBulkDensity = land.canopyBulkDensity;
    in.densityUnits = land.densityUnits;
    validateCrown(in);
    auto data = std::make_shared<PreparedFireBehavior::Data>(fuels_, shape, options, in.windHeight);
    if (!land.fuelType.isConstant() || land.fuelType[0] != SurfaceFuelType::Standard)
        data->vegetation.resize(shape.cellCount());
    runGrid<FuelCache>(shape, options, land.activeMask, nullptr, {},
        [&](FuelCache& cache, std::size_t i) {
            auto& cell = data->cells[i];
            Vegetation* vegetation = nullptr;
            if (land.fuelType[i] != SurfaceFuelType::Standard)
            {
                vegetation = &data->vegetation[i];
                cell.status = vegetation->read(land, i);
                if (cell.status != CellStatus::Success) return cell.status;
            }
            cell.status = prepareCrownCell(cache, in, i, cell.fire, &cell.moisture, true, vegetation);
            return cell.status;
        }, fuels_);
    return PreparedFireBehavior(data);
}

std::size_t PreparedFireBehavior::storageBytes() const
{
    return sizeof(Data) + data_->cells.capacity() * sizeof(Data::Cell)
        + data_->vegetation.capacity() * sizeof(Vegetation);
}

namespace
{
bool needsBearing(const FireBehaviorGridOutputs::SurfaceOutputs& s)
{
    return s.directionalSpreadRate || s.directionalFirelineIntensity || s.directionalFlameLength;
}

void storeBehavior(const FireBehaviorGridOutputs& out, std::size_t i, const FireBehavior& fire,
    double* rate, double* intensity, double* flame)
{
    if (rate) rate[i] = SpeedUnits::fromBaseUnits(fire.rate, out.spreadRateUnits);
    if (intensity) intensity[i] = FirelineIntensityUnits::fromBaseUnits(fire.intensity, out.intensityUnits);
    if (flame) flame[i] = LengthUnits::fromBaseUnits(fire.flame, out.flameLengthUnits);
}

void computeBehavior(const CrownCell& cell, const Vegetation* vegetation, const FireBehaviorGridOutputs& out, std::size_t i)
{
    const auto& s = out.surface;
    const auto& c = out.crown;
    const auto& fuel = cell.fuel;
    const bool directional = needsBearing(s);
    const bool ellipse = directional || s.backingSpreadRate || s.flankingSpreadRate;
    const auto head = spread(fuel, cell.inputs, false, ellipse || s.effectiveWindSpeed,
        directional || s.directionOfMaxSpread);
    const double intensity = firelineIntensity(head.rate, fuel.reactionIntensity, fuel.residenceTime);
    const FireBehavior surface{head.rate, fuel.reactionIntensity * fuel.residenceTime, intensity, flameLength(intensity)};
    storeBehavior(out, i, surface, s.spreadRate, s.firelineIntensity, s.flameLength);
    if (s.aspenMortality)
        s.aspenMortality[i] = vegetation && vegetation->type == SurfaceFuelType::WesternAspen ?
            WesternAspen().calculateAspenMortality(vegetation->severity, surface.flame, vegetation->dbh) :
            std::numeric_limits<double>::quiet_NaN();
    if (s.directionOfMaxSpread) s.directionOfMaxSpread[i] = head.direction;
    if (s.reactionIntensity)
        s.reactionIntensity[i] = HeatSourceAndReactionIntensityUnits::fromBaseUnits(fuel.reactionIntensity, out.reactionUnits);
    if (s.heatPerUnitArea) s.heatPerUnitArea[i] = HeatPerUnitAreaUnits::fromBaseUnits(surface.heat, out.heatUnits);
    if (s.windAdjustmentFactor) s.windAdjustmentFactor[i] = cell.adjustment;
    if (s.midflameWindSpeed) s.midflameWindSpeed[i] = SpeedUnits::fromBaseUnits(cell.inputs.midflameWind, out.windSpeedUnits);
    if (s.effectiveWindSpeed) s.effectiveWindSpeed[i] = SpeedUnits::fromBaseUnits(head.effectiveWind, out.windSpeedUnits);
    if (ellipse)
    {
        FireSize size;
        size.calculateFireBasicDimensions(false, head.effectiveWind, SpeedUnits::FeetPerMinute,
            head.rate, SpeedUnits::FeetPerMinute);
        if (s.backingSpreadRate) s.backingSpreadRate[i] = size.getBackingSpreadRate(out.spreadRateUnits);
        if (s.flankingSpreadRate) s.flankingSpreadRate[i] = size.getFlankingSpreadRate(out.spreadRateUnits);
        if (directional)
        {
            const double rate = directionalRate(head.rate, head.direction, size, s.directionOfInterest[i], s.directionMode);
            const double line = firelineIntensity(rate, fuel.reactionIntensity, fuel.residenceTime);
            storeBehavior(out, i, {rate, surface.heat, line, flameLength(line)}, s.directionalSpreadRate,
                s.directionalFirelineIntensity, s.directionalFlameLength);
        }
    }

    const auto& canopy = cell.canopy;
    double criticalWind = 0;
    const auto result = canopy.density > 0 ? evaluateCrown(cell, surface, criticalWind) :
        CrownResult{surface, {}, 0, FireType::Surface};
    storeBehavior(out, i, result.crown, c.spreadRate, c.firelineIntensity, c.flameLength);
    storeBehavior(out, i, result.finalFire, out.finalSpreadRate, out.finalFirelineIntensity, out.finalFlameLength);
    if (out.fireType) out.fireType[i] = result.type;
    if (c.fractionBurned) c.fractionBurned[i] = result.fractionBurned;
    if (c.criticalOpenWindSpeed) c.criticalOpenWindSpeed[i] = SpeedUnits::fromBaseUnits(criticalWind, out.windSpeedUnits);
    if (c.criticalSurfaceIntensity)
        c.criticalSurfaceIntensity[i] = FirelineIntensityUnits::fromBaseUnits(canopy.criticalIntensity, out.intensityUnits);
    if (c.criticalSpreadRate) c.criticalSpreadRate[i] = SpeedUnits::fromBaseUnits(canopy.criticalRate, out.spreadRateUnits);
    if (c.transitionRatio) c.transitionRatio[i] = canopy.criticalIntensity < 1e-7 ? 0 : intensity / canopy.criticalIntensity;
    if (c.activeRatio) c.activeRatio[i] = canopy.criticalRate < 1e-7 ? 0 : result.crown.rate / canopy.criticalRate;
}
}

void PreparedFireBehavior::run(const FireWeatherGridInputs& weather, const FireBehaviorGridOutputs& out)
{
    if (!data_.unique()) data_ = std::make_shared<Data>(*data_);
    CrownGridInputs in;
    in.moistureOneHour = weather.moistureOneHour;
    in.moistureTenHour = weather.moistureTenHour;
    in.moistureHundredHour = weather.moistureHundredHour;
    in.moistureLiveHerbaceous = weather.moistureLiveHerbaceous;
    in.moistureLiveWoody = weather.moistureLiveWoody;
    in.moistureFoliar = weather.moistureFoliar;
    in.moistureUnits = weather.moistureUnits;
    const auto& s = out.surface;
    const auto& c = out.crown;
    runGrid<FuelCache>(data_->shape, data_->options, nullptr, out.status,
        {s.spreadRate, s.flameLength, s.firelineIntensity, s.directionOfMaxSpread, s.reactionIntensity,
         s.heatPerUnitArea, s.effectiveWindSpeed, s.midflameWindSpeed, s.windAdjustmentFactor,
         s.aspenMortality, s.backingSpreadRate, s.flankingSpreadRate, s.directionalSpreadRate, s.directionalFirelineIntensity,
         s.directionalFlameLength, c.spreadRate, c.flameLength, c.firelineIntensity, c.fractionBurned,
         c.criticalOpenWindSpeed, c.criticalSurfaceIntensity, c.criticalSpreadRate, c.transitionRatio,
         c.activeRatio, out.finalSpreadRate, out.finalFlameLength, out.finalFirelineIntensity},
        [&](FuelCache& cache, std::size_t i) {
            auto& cell = data_->cells[i];
            if (cell.status != CellStatus::Success) return cell.status;
            const double speed = weather.windSpeed[i];
            const double direction = weather.windDirection[i];
            if (!nonnegative(speed) || !nonnegative(direction) || direction > 360 ||
                (needsBearing(s) && !std::isfinite(s.directionOfInterest[i]))) return CellStatus::InvalidInput;
            auto& fire = cell.fire;
            auto& moisture = cell.moisture;
            const auto* vegetation = data_->vegetation.empty() || data_->vegetation[i].type == SurfaceFuelType::Standard
                ? nullptr : &data_->vegetation[i];
            if (fire.canopy.density > 0)
            {
                moisture.update(cache, in, i, fire, vegetation);
                if (!nonnegative(moisture.foliar)) return CellStatus::InvalidInput;
            }
            else moisture.surface.update(cache, in, i, fire.fuel, nullptr, vegetation);
            if (!moisture.surface.valid) return CellStatus::InvalidInput;
            fire.openWind = windSpeed(speed, weather.windSpeedUnits, data_->height);
            fire.inputs.midflameWind = fire.adjustment * fire.openWind;
            fire.inputs.windDirection = direction == 360 ? 0 : direction;
            computeBehavior(fire, vegetation, out, i);
            return CellStatus::Success;
        }, data_->fuels);
}
