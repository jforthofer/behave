#ifndef BEHAVE_GRID_H
#define BEHAVE_GRID_H

#include <cstddef>
#include <memory>
#include <vector>
#include <type_traits>
#include "behaveUnits.h"
#include "surfaceInputEnums.h"
#include "crown.h"
#include "containEnums.h"
#include "mortality_inputs.h"
#include "spotInputs.h"

class FuelModels;

struct GridShape
{
    std::size_t rows;
    std::size_t columns;
    std::size_t cellCount() const;
};

// Borrowed contiguous row-major array or a scalar broadcast to every cell.
template<class T>
class GridField
{
public:
    GridField(T value = T{}) : value_(value) {}
    template<class U, class = typename std::enable_if<std::is_convertible<U*, const T*>::value>::type>
    GridField(U* data) : data_(data) {}
    bool isConstant() const { return !data_; }
    T operator[](std::size_t i) const { return data_ ? data_[i] : value_; }

private:
    const T* data_ = nullptr;
    T value_{};
};

enum class CellStatus : unsigned char { Success, Masked, InvalidInput, Nonburnable };

enum class SurfaceFuelType { Standard, TwoFuel, Chaparral, PalmettoGallberry, WesternAspen };

struct TwoFuelGridInputs
{
    GridField<int> secondFuelModelNumber;
    GridField<double> firstFuelCoverage;
    FractionUnits::FractionUnitsEnum coverageUnits = FractionUnits::Fraction;
    TwoFuelModelsMethod::TwoFuelModelsMethodEnum method = TwoFuelModelsMethod::Arithmetic;
};

struct ChaparralGridInputs
{
    GridField<ChaparralFuelLoadInputMode::ChaparralFuelInputLoadModeEnum> mode =
        ChaparralFuelLoadInputMode::DirectFuelLoad;
    GridField<ChaparralFuelType::ChaparralFuelTypeEnum> type;
    GridField<double> depth, deadFraction, totalLoad;
    LengthUnits::LengthUnitsEnum depthUnits = LengthUnits::Feet;
    LoadingUnits::LoadingUnitsEnum loadUnits = LoadingUnits::PoundsPerSquareFoot;
};

struct PalmettoGallberryGridInputs
{
    GridField<double> ageOfRough, understoryHeight, coverage, overstoryBasalArea;
    LengthUnits::LengthUnitsEnum heightUnits = LengthUnits::Feet;
    FractionUnits::FractionUnitsEnum coverageUnits = FractionUnits::Fraction;
    BasalAreaUnits::BasalAreaUnitsEnum basalAreaUnits = BasalAreaUnits::SquareFeetPerAcre;
};

struct WesternAspenGridInputs
{
    GridField<int> model; // 1 through 5
    GridField<double> curing, dbh;
    GridField<AspenFireSeverity::AspenFireSeverityEnum> severity;
    FractionUnits::FractionUnitsEnum curingUnits = FractionUnits::Fraction;
    LengthUnits::LengthUnitsEnum dbhUnits = LengthUnits::Inches;
};

struct SurfaceGridInputs
{
    GridField<int> fuelModelNumber;
    GridField<double> moistureOneHour, moistureTenHour, moistureHundredHour;
    GridField<double> moistureLiveHerbaceous, moistureLiveWoody;
    GridField<double> windSpeed, windDirection, slope, aspect;
    GridField<double> canopyCover, canopyHeight, crownRatio;
    const unsigned char* activeMask = nullptr; // zero skips a cell

    FractionUnits::FractionUnitsEnum moistureUnits = FractionUnits::Fraction;
    SpeedUnits::SpeedUnitsEnum windSpeedUnits = SpeedUnits::MilesPerHour;
    WindHeightInputMode::WindHeightInputModeEnum windHeight = WindHeightInputMode::TwentyFoot;
    WindAndSpreadOrientationMode::WindAndSpreadOrientationModeEnum orientation =
        WindAndSpreadOrientationMode::RelativeToNorth;
    SlopeUnits::SlopeUnitsEnum slopeUnits = SlopeUnits::Degrees;
    FractionUnits::FractionUnitsEnum coverUnits = FractionUnits::Fraction;
    LengthUnits::LengthUnitsEnum canopyHeightUnits = LengthUnits::Feet;
    FractionUnits::FractionUnitsEnum crownRatioUnits = FractionUnits::Fraction;

    // CPU surface options. Only the selected fuel group's fields are read.
    GridField<SurfaceFuelType> fuelType = SurfaceFuelType::Standard;
    TwoFuelGridInputs twoFuel;
    ChaparralGridInputs chaparral;
    PalmettoGallberryGridInputs palmetto;
    WesternAspenGridInputs aspen;
    GridField<double> directionOfInterest; // degrees in the selected orientation
    SurfaceFireSpreadDirectionMode::SurfaceFireSpreadDirectionModeEnum directionMode =
        SurfaceFireSpreadDirectionMode::FromIgnitionPoint;
};

struct SurfaceGridOutputs
{
    double* spreadRate = nullptr;
    double* flameLength = nullptr;
    double* firelineIntensity = nullptr;
    double* directionOfMaxSpread = nullptr; // degrees
    CellStatus* status = nullptr;
    SpeedUnits::SpeedUnitsEnum spreadRateUnits = SpeedUnits::ChainsPerHour;
    LengthUnits::LengthUnitsEnum flameLengthUnits = LengthUnits::Feet;
    FirelineIntensityUnits::FirelineIntensityUnitsEnum intensityUnits =
        FirelineIntensityUnits::BtusPerFootPerSecond;
    // Supplying any directional buffer requests the additional direction.
    double* directionalSpreadRate = nullptr;
    double* directionalFirelineIntensity = nullptr;
    double* directionalFlameLength = nullptr;
    double* aspenMortality = nullptr; // fraction, NaN outside western aspen
};

enum class CrownMethod { Rothermel, ScottAndReinhardt };

struct CrownGridInputs : SurfaceGridInputs
{
    CrownMethod method = CrownMethod::Rothermel;
    GridField<double> canopyBaseHeight, canopyBulkDensity, moistureFoliar;
    DensityUnits::DensityUnitsEnum densityUnits = DensityUnits::KilogramsPerCubicMeter;
    WindAdjustmentFactorCalculationMethod::WindAdjustmentFactorCalculationMethodEnum windAdjustment =
        WindAdjustmentFactorCalculationMethod::UseCrownRatio;
    GridField<double> windAdjustmentFactor;
};

struct CrownGridOutputs
{
    double* finalSpreadRate = nullptr;
    double* finalFlameLength = nullptr;
    double* finalFirelineIntensity = nullptr;
    double* surfaceSpreadRate = nullptr;
    double* crownSpreadRate = nullptr;
    FireType::FireTypeEnum* fireType = nullptr; // meaningful only for Success
    CellStatus* status = nullptr;
    SpeedUnits::SpeedUnitsEnum spreadRateUnits = SpeedUnits::ChainsPerHour;
    LengthUnits::LengthUnitsEnum flameLengthUnits = LengthUnits::Feet;
    FirelineIntensityUnits::FirelineIntensityUnitsEnum intensityUnits =
        FirelineIntensityUnits::BtusPerFootPerSecond;
};

struct IgniteGridInputs
{
    GridField<double> moistureOneHour, airTemperature, sunShade;
    FractionUnits::FractionUnitsEnum moistureUnits = FractionUnits::Fraction;
    FractionUnits::FractionUnitsEnum shadeUnits = FractionUnits::Fraction;
    TemperatureUnits::TemperatureUnitsEnum temperatureUnits = TemperatureUnits::Celsius;
    const unsigned char* activeMask = nullptr;
};

struct IgniteGridOutputs
{
    double* firebrandProbability = nullptr;
    double* fuelTemperature = nullptr;
    CellStatus* status = nullptr;
    FractionUnits::FractionUnitsEnum probabilityUnits = FractionUnits::Fraction;
    TemperatureUnits::TemperatureUnitsEnum temperatureUnits = TemperatureUnits::Celsius;
};

struct SafetyGridInputs
{
    GridField<double> flameHeight, areaPerPerson, areaPerEquipment;
    GridField<int> numberOfPersonnel, numberOfEquipment;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Feet;
    AreaUnits::AreaUnitsEnum areaUnits = AreaUnits::SquareFeet;
    const unsigned char* activeMask = nullptr;
};

struct SafetyGridOutputs
{
    double* separationDistance = nullptr;
    double* zoneRadius = nullptr;
    double* zoneArea = nullptr;
    CellStatus* status = nullptr;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Feet;
    AreaUnits::AreaUnitsEnum areaUnits = AreaUnits::SquareFeet;
};

struct VaporPressureGridInputs
{
    GridField<double> temperature, relativeHumidity;
    TemperatureUnits::TemperatureUnitsEnum temperatureUnits = TemperatureUnits::Celsius;
    FractionUnits::FractionUnitsEnum humidityUnits = FractionUnits::Fraction;
    const unsigned char* activeMask = nullptr;
};

struct VaporPressureGridOutputs
{
    double* deficit = nullptr;
    double* actual = nullptr;
    double* saturated = nullptr;
    CellStatus* status = nullptr;
    PressureUnits::PressureUnitsEnum units = PressureUnits::KiloPascal;
};

struct FineDeadFuelMoistureGridInputs
{
    // Zero-based categories from FineDeadFuelMoistureTool::calculateByIndex.
    GridField<int> aspect, dryBulb, elevation, month, relativeHumidity, shading, slope, timeOfDay;
    const unsigned char* activeMask = nullptr;
};

struct FineDeadFuelMoistureGridOutputs
{
    double* moisture = nullptr;
    double* reference = nullptr;
    double* correction = nullptr;
    CellStatus* status = nullptr;
    FractionUnits::FractionUnitsEnum units = FractionUnits::Fraction;
};

struct SlopeGridInputs
{
    GridField<int> mapRepresentativeFraction; // denominator of map scale
    GridField<double> mapDistance, contourInterval, numberOfContours;
    LengthUnits::LengthUnitsEnum mapUnits = LengthUnits::Inches;
    LengthUnits::LengthUnitsEnum contourUnits = LengthUnits::Feet;
    const unsigned char* activeMask = nullptr;
};

struct SlopeGridOutputs
{
    double* slope = nullptr;
    double* horizontalDistance = nullptr;
    double* elevationChange = nullptr;
    CellStatus* status = nullptr;
    SlopeUnits::SlopeUnitsEnum slopeUnits = SlopeUnits::Degrees;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Feet;
};

enum class SpotSource { BurningPile, SurfaceFire, TorchingTrees, ActiveCrown };

struct SpotGridInputs
{
    SpotSource source = SpotSource::SurfaceFire;
    GridField<SpotFireLocation::SpotFireLocationEnum> location;
    GridField<SpotDownWindCanopyMode::SpotDownWindCanopyModeEnum> canopyMode;
    GridField<double> ridgeToValleyDistance, ridgeToValleyElevation, downwindCoverHeight;
    GridField<double> windSpeedAtTwentyFeet, flameLength, pileFlameHeight, treeHeight, dbh;
    GridField<int> torchingTrees;
    GridField<SpotTreeSpecies::SpotTreeSpeciesEnum> species;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Feet;
    LengthUnits::LengthUnitsEnum ridgeDistanceUnits = LengthUnits::Miles;
    LengthUnits::LengthUnitsEnum dbhUnits = LengthUnits::Inches;
    SpeedUnits::SpeedUnitsEnum windSpeedUnits = SpeedUnits::MilesPerHour;
    const unsigned char* activeMask = nullptr;
};

struct SpotGridOutputs
{
    double* flatDistance = nullptr;
    double* mountainDistance = nullptr;
    CellStatus* status = nullptr;
    LengthUnits::LengthUnitsEnum units = LengthUnits::Miles;
};

struct MortalityGridInputs
{
    GridField<std::string> speciesCode;
    GridField<EquationType> equation = EquationType::crown_scorch;
    GridField<double> dbh, treeHeight, crownRatio, boleCharHeight, flameLengthOrScorchHeight;
    GridField<FireSeverity> severity = FireSeverity::empty;
    FlameLengthOrScorchHeightSwitch mode = FlameLengthOrScorchHeightSwitch::scorch_height;
    LengthUnits::LengthUnitsEnum dbhUnits = LengthUnits::Inches;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Feet;
    FractionUnits::FractionUnitsEnum crownRatioUnits = FractionUnits::Fraction;
    const unsigned char* activeMask = nullptr;
};

struct MortalityGridOutputs
{
    double* probability = nullptr;
    CellStatus* status = nullptr;
    FractionUnits::FractionUnitsEnum units = FractionUnits::Fraction;
};

struct ContainGridResource
{
    GridField<double> arrival, duration, productionRate, baseCost, hourlyCost;
};

struct ContainGridInputs
{
    GridField<double> reportSize, reportRate, attackDistance;
    GridField<double> lengthToWidthRatio = 1.0;
    GridField<int> fireStartMinutes;
    ContainAdapterEnums::ContainTactic::ContainTacticEnum tactic = ContainAdapterEnums::ContainTactic::HeadAttack;
    const ContainGridResource* resources = nullptr;
    std::size_t resourceCount = 0;
    AreaUnits::AreaUnitsEnum areaUnits = AreaUnits::Acres;
    SpeedUnits::SpeedUnitsEnum speedUnits = SpeedUnits::ChainsPerHour;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Chains;
    TimeUnits::TimeUnitsEnum resourceTimeUnits = TimeUnits::Minutes;
    const unsigned char* activeMask = nullptr;
};

struct ContainGridOutputs
{
    double* finalCost = nullptr;
    double* fireLineLength = nullptr;
    double* fireSize = nullptr;
    double* timeSinceReport = nullptr;
    ContainAdapterEnums::ContainStatus::ContainStatusEnum* containmentStatus = nullptr;
    CellStatus* status = nullptr;
    AreaUnits::AreaUnitsEnum areaUnits = AreaUnits::Acres;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Chains;
    TimeUnits::TimeUnitsEnum timeUnits = TimeUnits::Minutes;
};

struct FireSizeGridInputs
{
    GridField<double> effectiveWindSpeed, forwardSpreadRate, elapsedTime;
    bool isCrown = false;
    SpeedUnits::SpeedUnitsEnum windUnits = SpeedUnits::MilesPerHour;
    SpeedUnits::SpeedUnitsEnum rateUnits = SpeedUnits::ChainsPerHour;
    TimeUnits::TimeUnitsEnum timeUnits = TimeUnits::Minutes;
    const unsigned char* activeMask = nullptr;
};

struct FireSizeGridOutputs
{
    double* length = nullptr;
    double* width = nullptr;
    double* perimeter = nullptr;
    double* area = nullptr;
    double* lengthToWidthRatio = nullptr;
    CellStatus* status = nullptr;
    LengthUnits::LengthUnitsEnum lengthUnits = LengthUnits::Feet;
    AreaUnits::AreaUnitsEnum areaUnits = AreaUnits::Acres;
};

enum class ExecutionBackend { Serial, OpenMP, OpenMPTarget };

struct ExecutionOptions
{
    ExecutionBackend backend = ExecutionBackend::Serial;
    int numThreads = 0; // zero uses the OpenMP runtime default
};

// CPU snapshot for repeated standard-fuel maximum spread runs.
// Wind speed units, height and direction convention are fixed at preparation.
class PreparedSurfaceGrid
{
public:
    void run(GridField<double> windSpeed, GridField<double> windDirection,
        const SurfaceGridOutputs& outputs, ExecutionOptions options = {}) const;
    // Read wind and moisture from this step. Other inputs remain fixed.
    void runWeather(const SurfaceGridInputs& weather, const SurfaceGridOutputs& outputs,
        ExecutionOptions options = {});
    std::size_t storageBytes() const;

private:
    friend class BehaveGrid;
    struct Data;
    explicit PreparedSurfaceGrid(const std::shared_ptr<Data>& data) : data_(data) {}
    std::shared_ptr<Data> data_;
};

// CPU snapshot with a fixed crown method and canopy.
class PreparedCrownGrid
{
public:
    void run(GridField<double> windSpeed, GridField<double> windDirection,
        const CrownGridOutputs& outputs, ExecutionOptions options = {}) const;
    // Read wind and moisture from this step. Other inputs remain fixed.
    void runWeather(const CrownGridInputs& weather, const CrownGridOutputs& outputs,
        ExecutionOptions options = {});
    std::size_t storageBytes() const;

private:
    friend class BehaveGrid;
    struct Data;
    explicit PreparedCrownGrid(const std::shared_ptr<Data>& data) : data_(data) {}
    std::shared_ptr<Data> data_;
};

// Fixed landscape. A zero canopy bulk density selects surface-only behavior.
struct FireBehaviorGridInputs
{
    GridField<SurfaceFuelType> fuelType = SurfaceFuelType::Standard;
    WesternAspenGridInputs aspen;
    PalmettoGallberryGridInputs palmetto;
    ChaparralGridInputs chaparral;
    GridField<int> fuelModelNumber;
    GridField<double> slope, aspect, canopyCover, canopyHeight, canopyBaseHeight, canopyBulkDensity;
    const unsigned char* activeMask = nullptr;
    CrownMethod method = CrownMethod::Rothermel;
    WindHeightInputMode::WindHeightInputModeEnum windHeight = WindHeightInputMode::TwentyFoot;
    WindAndSpreadOrientationMode::WindAndSpreadOrientationModeEnum orientation =
        WindAndSpreadOrientationMode::RelativeToNorth;
    WindAdjustmentFactorCalculationMethod::WindAdjustmentFactorCalculationMethodEnum windAdjustment =
        WindAdjustmentFactorCalculationMethod::UseCrownRatio;
    GridField<double> windAdjustmentFactor;
    SlopeUnits::SlopeUnitsEnum slopeUnits = SlopeUnits::Degrees;
    FractionUnits::FractionUnitsEnum coverUnits = FractionUnits::Fraction;
    LengthUnits::LengthUnitsEnum canopyHeightUnits = LengthUnits::Feet;
    DensityUnits::DensityUnitsEnum densityUnits = DensityUnits::KilogramsPerCubicMeter;
};

struct FireWeatherGridInputs
{
    GridField<double> windSpeed, windDirection;
    GridField<double> moistureOneHour, moistureTenHour, moistureHundredHour;
    GridField<double> moistureLiveHerbaceous, moistureLiveWoody, moistureFoliar;
    SpeedUnits::SpeedUnitsEnum windSpeedUnits = SpeedUnits::MilesPerHour;
    FractionUnits::FractionUnitsEnum moistureUnits = FractionUnits::Fraction;
};

struct FireBehaviorGridOutputs
{
    struct SurfaceOutputs
    {
        double *spreadRate = nullptr, *flameLength = nullptr, *firelineIntensity = nullptr;
        double *directionOfMaxSpread = nullptr, *reactionIntensity = nullptr, *heatPerUnitArea = nullptr;
        double *effectiveWindSpeed = nullptr, *midflameWindSpeed = nullptr, *windAdjustmentFactor = nullptr;
        double* aspenMortality = nullptr;
        double *backingSpreadRate = nullptr, *flankingSpreadRate = nullptr;
        GridField<double> directionOfInterest;
        SurfaceFireSpreadDirectionMode::SurfaceFireSpreadDirectionModeEnum directionMode =
            SurfaceFireSpreadDirectionMode::FromIgnitionPoint;
        double *directionalSpreadRate = nullptr, *directionalFirelineIntensity = nullptr, *directionalFlameLength = nullptr;
    } surface;
    struct CrownOutputs
    {
        double *spreadRate = nullptr, *flameLength = nullptr, *firelineIntensity = nullptr;
        double *fractionBurned = nullptr, *criticalOpenWindSpeed = nullptr;
        double *criticalSurfaceIntensity = nullptr, *criticalSpreadRate = nullptr;
        double *transitionRatio = nullptr, *activeRatio = nullptr;
    } crown;
    double *finalSpreadRate = nullptr, *finalFlameLength = nullptr, *finalFirelineIntensity = nullptr;
    FireType::FireTypeEnum* fireType = nullptr; // meaningful for Success only
    CellStatus* status = nullptr;
    SpeedUnits::SpeedUnitsEnum spreadRateUnits = SpeedUnits::ChainsPerHour;
    SpeedUnits::SpeedUnitsEnum windSpeedUnits = SpeedUnits::MilesPerHour;
    LengthUnits::LengthUnitsEnum flameLengthUnits = LengthUnits::Feet;
    FirelineIntensityUnits::FirelineIntensityUnitsEnum intensityUnits = FirelineIntensityUnits::BtusPerFootPerSecond;
    HeatPerUnitAreaUnits::HeatPerUnitAreaUnitsEnum heatUnits = HeatPerUnitAreaUnits::BtusPerSquareFoot;
    HeatSourceAndReactionIntensityUnits::HeatSourceAndReactionIntensityUnitsEnum reactionUnits =
        HeatSourceAndReactionIntensityUnits::BtusPerSquareFootPerMinute;
};

class PreparedFireBehavior
{
public:
    void run(const FireWeatherGridInputs& weather, const FireBehaviorGridOutputs& outputs);
    std::size_t storageBytes() const;
private:
    friend class BehaveGrid;
    struct Data;
    explicit PreparedFireBehavior(const std::shared_ptr<Data>& data) : data_(data) {}
    std::shared_ptr<Data> data_;
};

enum class DeadFuelMoistureMethod { EquilibriumTimeLag };

struct RainWettingParameters
{
    double saturation = 2.5; // fraction of dry mass
    double lagHours = 14;
    double thresholdMmPerHour = 0.05;
    double scaleMmPerHour = 8;
};

struct FuelMoistureOptions
{
    DeadFuelMoistureMethod method = DeadFuelMoistureMethod::EquilibriumTimeLag;
    GridField<double> initialOneHour = .12, initialTenHour = .12, initialHundredHour = .12;
    FractionUnits::FractionUnitsEnum initialUnits = FractionUnits::Fraction;
    RainWettingParameters oneHourRain, tenHourRain, hundredHourRain;
    const unsigned char* activeMask = nullptr;
    bool solarCorrection = true;
};

struct AtmosphericGridInputs
{
    GridField<double> airTemperature, relativeHumidity;
    GridField<double> precipitation; // accumulated depth over this interval
    GridField<double> solarRadiation; // W/m² before shading
    GridField<double> shade; // fraction blocked
    GridField<double> fuelLevelWindSpeed;
    TemperatureUnits::TemperatureUnitsEnum temperatureUnits = TemperatureUnits::Celsius;
    FractionUnits::FractionUnitsEnum humidityUnits = FractionUnits::Fraction;
    LengthUnits::LengthUnitsEnum precipitationUnits = LengthUnits::Millimeters;
    SpeedUnits::SpeedUnitsEnum windSpeedUnits = SpeedUnits::MilesPerHour;
};

struct FuelMoistureGridOutputs
{
    double *moistureOneHour = nullptr, *moistureTenHour = nullptr, *moistureHundredHour = nullptr;
    CellStatus* status = nullptr;
    FractionUnits::FractionUnitsEnum units = FractionUnits::Fraction;
};

// In-memory restart record. All moisture values are fractions of dry mass.
struct FuelMoistureState
{
    GridShape shape;
    std::vector<double> oneHour, tenHour, hundredHour;
    std::vector<unsigned char> active;
};

class PreparedFuelMoisture
{
public:
    void advance(const AtmosphericGridInputs& atmosphere, double elapsedSeconds,
        const FuelMoistureGridOutputs& outputs = {});
    FuelMoistureState save() const { return state_; }
    void restore(const FuelMoistureState& saved);

private:
    friend class BehaveGrid;
    PreparedFuelMoisture(GridShape shape, const FuelMoistureOptions& options, ExecutionOptions execution);
    FuelMoistureState state_;
    RainWettingParameters rain_[3];
    ExecutionOptions execution_;
    bool solar_;
};

class BehaveGrid
{
public:
    // The table must outlive the grid. All supplied buffers must have at least
    // rows * columns elements. Outputs must not overlap inputs or one another.
    explicit BehaveGrid(const FuelModels& fuels) : fuels_(fuels) {}
    BehaveGrid(FuelModels&&) = delete;
    PreparedFuelMoisture prepareFuelMoisture(GridShape shape, const FuelMoistureOptions& options = {},
        ExecutionOptions execution = {}) const;
    PreparedFireBehavior prepareFireBehavior(GridShape shape, const FireBehaviorGridInputs& landscape,
        ExecutionOptions options = {}) const;
    static bool hasOpenMP();
    // Compiled target support and runtime device discovery are independent.
    static bool hasOpenMPTarget();
    static int targetDeviceCount();
    // Copies static inputs into computed records. Wind arrays are ignored.
    PreparedSurfaceGrid prepareSurface(GridShape shape, const SurfaceGridInputs& inputs,
        ExecutionOptions options = {}) const;
    void runSurface(GridShape shape, const SurfaceGridInputs& inputs,
        const SurfaceGridOutputs& outputs, ExecutionOptions options = {}) const;
    PreparedCrownGrid prepareCrown(GridShape shape, const CrownGridInputs& inputs,
        ExecutionOptions options = {}) const;
    void runCrown(GridShape shape, const CrownGridInputs& inputs,
        const CrownGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runIgnite(GridShape shape, const IgniteGridInputs& inputs,
        const IgniteGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runSafety(GridShape shape, const SafetyGridInputs& inputs,
        const SafetyGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runVaporPressure(GridShape shape, const VaporPressureGridInputs& inputs,
        const VaporPressureGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runFineDeadFuelMoisture(GridShape shape, const FineDeadFuelMoistureGridInputs& inputs,
        const FineDeadFuelMoistureGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runSlope(GridShape shape, const SlopeGridInputs& inputs,
        const SlopeGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runSpot(GridShape shape, const SpotGridInputs& inputs,
        const SpotGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runMortality(GridShape shape, const MortalityGridInputs& inputs,
        const MortalityGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runContain(GridShape shape, const ContainGridInputs& inputs,
        const ContainGridOutputs& outputs, ExecutionOptions options = {}) const;
    void runFireSize(GridShape shape, const FireSizeGridInputs& inputs,
        const FireSizeGridOutputs& outputs, ExecutionOptions options = {}) const;

private:
    const FuelModels& fuels_;
};

#endif
