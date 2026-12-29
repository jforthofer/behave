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

inline CrownCellResult compute(const CrownCell& cell)
{
    const auto& fuel = cell.fuel;
    const double rate = spread(fuel, cell.inputs, false, false, false).rate;
    const double intensity = firelineIntensity(rate, fuel.reactionIntensity, fuel.residenceTime);
    const FireBehavior surface{rate, fuel.reactionIntensity * fuel.residenceTime, intensity, flameLength(intensity)};
    const SpreadInputs level{0.4 * cell.openWind, 0, 0, 0, false};
    const double model10Rate = spread(cell.model10, level, false, false, false).rate;
    double rateAtActiveWind = 0.0;
    if (cell.scott)
    {
        auto critical = cell.inputs;
        critical.midflameWind = cell.adjustment * activeWind(cell.canopy.density,
            cell.model10.reactionIntensity, cell.model10.heatSink);
        rateAtActiveWind = spread(fuel, critical, false, false, false).rate;
    }
    const auto result = finishCrown(cell.canopy, surface, model10Rate, cell.scott, rateAtActiveWind);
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

bool fraction(double value, FractionUnits::FractionUnitsEnum units)
{
    return nonnegative(value) && FractionUnits::toBaseUnits(value, units) <= 1.0;
}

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
    switch (in.fuelType[i])
    {
    case SurfaceFuelType::WesternAspen:
    {
        const auto& a = in.aspen;
        if (a.model[i] < 1 || a.model[i] > 5 || !fraction(a.curing[i], a.curingUnits)
            || !nonnegative(a.dbh[i])) return CellStatus::InvalidInput;
        surface.setIsUsingWesternAspen(true);
        surface.setAspenFuelModelNumber(a.model[i]);
        surface.setAspenCuringLevel(a.curing[i], a.curingUnits);
        surface.setAspenDBH(a.dbh[i], a.dbhUnits);
        surface.setAspenFireSeverity(a.severity[i]);
        break;
    }
    case SurfaceFuelType::PalmettoGallberry:
    {
        const auto& p = in.palmetto;
        if (!nonnegative(p.ageOfRough[i]) || p.ageOfRough[i] == 0 || !nonnegative(p.understoryHeight[i])
            || p.understoryHeight[i] == 0 || !fraction(p.coverage[i], p.coverageUnits)
            || !nonnegative(p.overstoryBasalArea[i])) return CellStatus::InvalidInput;
        surface.setIsUsingPalmettoGallberry(true);
        surface.setAgeOfRough(p.ageOfRough[i]);
        surface.setHeightOfUnderstory(p.understoryHeight[i], p.heightUnits);
        surface.setPalmettoCoverage(p.coverage[i], p.coverageUnits);
        surface.setOverstoryBasalArea(p.overstoryBasalArea[i], p.basalAreaUnits);
        break;
    }
    case SurfaceFuelType::Chaparral:
    {
        const auto& c = in.chaparral;
        if (!nonnegative(c.depth[i]) || c.depth[i] == 0 || !fraction(c.deadFraction[i], FractionUnits::Fraction))
            return CellStatus::InvalidInput;
        surface.setIsUsingChaparral(true);
        surface.setChaparralFuelBedDepth(c.depth[i], c.depthUnits);
        surface.setChaparralFuelLoadInputMode(c.mode[i]);
        surface.setChaparralFuelDeadLoadFraction(c.deadFraction[i]);
        if (c.mode[i] == ChaparralFuelLoadInputMode::DirectFuelLoad)
        {
            if (!nonnegative(c.totalLoad[i])) return CellStatus::InvalidInput;
            if (c.totalLoad[i] == 0) return CellStatus::Nonburnable;
            surface.setChaparralFuelType(ChaparralFuelType::NotSet);
            surface.setChaparralTotalFuelLoad(c.totalLoad[i], c.loadUnits);
        }
        else if (c.mode[i] == ChaparralFuelLoadInputMode::FuelLoadFromDepthAndChaparralType
            && (c.type[i] == ChaparralFuelType::Chamise || c.type[i] == ChaparralFuelType::MixedBrush))
            surface.setChaparralFuelType(c.type[i]);
        else return CellStatus::InvalidInput;
        break;
    }
    default:
        return CellStatus::InvalidInput;
    }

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
        PreparedFuel& fuel, PreparedFuel* model10 = nullptr)
    {
        const std::array<double, 5> next{{in.moistureOneHour[i], in.moistureTenHour[i],
            in.moistureHundredHour[i], in.moistureLiveHerbaceous[i], in.moistureLiveWoody[i]}};
        if (valid && units == in.moistureUnits && last == next) return;
        valid = std::all_of(next.begin(), next.end(), nonnegative);
        if (!valid) return;
        last = next;
        units = in.moistureUnits;
        if (!model) return; // Nonburnable cells still validate moisture.
        fuel = cache.get(model, in, i);
        if (model10) *model10 = cache.get(10, in, i);
    }
};

struct CrownMoisture
{
    MoistureState surface;
    double height = 0, base = 0, foliar = -1;

    void update(FuelCache& cache, const CrownGridInputs& in, std::size_t i, CrownCell& cell)
    {
        surface.update(cache, in, i, cell.fuel, &cell.model10);
        if (!surface.model) return;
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
    CrownMoisture* moisture = nullptr)
{
    double depth;
    const auto status = cache.check(in, i, depth);
    if (status != CellStatus::Success) return status;
    if (!nonnegative(in.moistureFoliar[i]) || !nonnegative(in.canopyBaseHeight[i])
        || in.canopyBaseHeight[i] > in.canopyHeight[i]
        || !std::isfinite(in.canopyBulkDensity[i]) || in.canopyBulkDensity[i] <= 0)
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
        moisture->surface.model = in.fuelModelNumber[i];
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
