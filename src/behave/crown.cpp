/******************************************************************************
*
* Project:  CodeBlocks
* Purpose:  Class for handling crown fire behavior
* Author:   William Chatham <wchatham@fs.fed.us>
* Credits:  Some of the code in this file is, in part or in whole, from
*           BehavePlus5 source originally authored by Collin D. Bevins and is
*           used with or without modification.
*
*******************************************************************************
*
* THIS SOFTWARE WAS DEVELOPED AT THE ROCKY MOUNTAIN RESEARCH STATION (RMRS)
* MISSOULA FIRE SCIENCES LABORATORY BY EMPLOYEES OF THE FEDERAL GOVERNMENT
* IN THE COURSE OF THEIR OFFICIAL DUTIES. PURSUANT TO TITLE 17 SECTION 105
* OF THE UNITED STATES CODE, THIS SOFTWARE IS NOT SUBJECT TO COPYRIGHT
* PROTECTION AND IS IN THE PUBLIC DOMAIN. RMRS MISSOULA FIRE SCIENCES
* LABORATORY ASSUMES NO RESPONSIBILITY WHATSOEVER FOR ITS USE BY OTHER
* PARTIES,  AND MAKES NO GUARANTEES, EXPRESSED OR IMPLIED, ABOUT ITS QUALITY,
* RELIABILITY, OR ANY OTHER CHARACTERISTIC.
*
* THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
* OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
* FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
* THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
* LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
* FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
* DEALINGS IN THE SOFTWARE.
*
******************************************************************************/

#include "crown.h"
#include "crownCompute.h"

#include <cmath>
#include "fuelModels.h"
#include "windSpeedUtility.h"

Crown::Crown(FuelModels& fuelModels)
    : Crown(static_cast<const FuelModels&>(fuelModels))
{
}

Crown::Crown(const FuelModels& fuelModels)
    : surfaceFuel_(fuelModels), crownFuel_(fuelModels)
{
    fuelModels_ = &fuelModels;
    initializeMembers();
}

Crown::~Crown()
{

}

Crown::Crown(const Crown& rhs)
    : surfaceFuel_(*rhs.fuelModels_), crownFuel_(*rhs.fuelModels_)
{
    memberwiseCopyAssignment(rhs);
}

Crown& Crown::operator=(const Crown& rhs)
{
    if (this != &rhs)
    {
        memberwiseCopyAssignment(rhs);
    }
    return *this;
}

void Crown::memberwiseCopyAssignment(const Crown& rhs)
{
    fuelModels_ = rhs.fuelModels_;
    surfaceFuel_ = rhs.surfaceFuel_;
    crownFuel_ = rhs.crownFuel_;
    crownInputs_ = rhs.crownInputs_;

    fireType_ = rhs.fireType_;
    crownFirelineIntensity_ = rhs.crownFirelineIntensity_;
    crownFlameLength_ = rhs.crownFlameLength_;
    crownFireSpreadRate_ = rhs.crownFireSpreadRate_;
    windSpeedAtTwentyFeet_ = rhs.windSpeedAtTwentyFeet_;
    crownFireLengthToWidthRatio_ = rhs.crownFireLengthToWidthRatio_;

    finalSpreadRate_ = rhs.finalSpreadRate_;
    finalHeatPerUnitArea_ = rhs.finalHeatPerUnitArea_;
    finalFirelineIntesity_ = rhs.finalFirelineIntesity_;
    finalFlameLength_ = rhs.finalFlameLength_;

    crownFireActiveWindSpeed_ = rhs.crownFireActiveWindSpeed_;
    crownFractionBurned_ = rhs.crownFractionBurned_;
}

void Crown::doCrownRunRothermel()
{
    runCrown(false);
}

void Crown::doCrownRunScottAndReinhardt()
{
    runCrown(true);
}

void Crown::runCrown(bool scott)
{
    const double height = surfaceFuel_.getCanopyHeight(LengthUnits::Feet);
    const double base = crownInputs_.getCanopyBaseHeight(LengthUnits::Feet);
    const auto canopy = behave::prepareCanopy(height, base,
        crownInputs_.getCanopyBulkDensity(DensityUnits::PoundsPerCubicFoot),
        crownInputs_.getMoistureFoliar(FractionUnits::Fraction));
    if (surfaceFuel_.getWindAdjustmentFactorCalculationMethod() == WindAdjustmentFactorCalculationMethod::UseCrownRatio)
    {
        surfaceFuel_.setCrownRatio(height > 0 ? (height - base) / height : 0.0, FractionUnits::Fraction);
    }
    if (scott)
    {
        // Before the surface run the wind adjustment can reflect the last fuel bed.
        double wind = surfaceFuel_.getInputWindSpeed(SpeedUnits::FeetPerMinute);
        if (surfaceFuel_.getWindHeightInputMode() == WindHeightInputMode::TenMeter)
            wind = WindSpeedUtility().windSpeedAtTwentyFeetFromTenMeter(wind);
        else if (surfaceFuel_.getWindHeightInputMode() == WindHeightInputMode::DirectMidflame)
            wind = surfaceFuel_.getWindSpeed(SpeedUnits::FeetPerMinute, WindHeightInputMode::TwentyFoot);
        surfaceFuel_.setWindSpeed(wind, SpeedUnits::FeetPerMinute, WindHeightInputMode::TwentyFoot);
    }
    surfaceFuel_.doSurfaceRunInDirectionOfMaxSpread();
    const behave::FireBehavior surface{
        surfaceFuel_.getSpreadRate(SpeedUnits::FeetPerMinute),
        surfaceFuel_.getHeatPerUnitArea(HeatPerUnitAreaUnits::BtusPerSquareFoot),
        surfaceFuel_.getFirelineIntensity(FirelineIntensityUnits::BtusPerFootPerSecond),
        surfaceFuel_.getFlameLength(LengthUnits::Feet)};

    // Rothermel (1991) uses model 10 on level ground with 40% of the open wind.
    crownFuel_ = surfaceFuel_;
    crownFuel_.setFuelModelNumber(10);
    crownFuel_.setWindAdjustmentFactorCalculationMethod(WindAdjustmentFactorCalculationMethod::UserInput);
    crownFuel_.setUserProvidedWindAdjustmentFactor(0.4);
    crownFuel_.setSlope(0.0, SlopeUnits::Degrees);
    crownFuel_.setWindAndSpreadOrientationMode(WindAndSpreadOrientationMode::RelativeToUpslope);
    crownFuel_.setWindDirection(0.0);
    crownFuel_.doSurfaceRunInDirectionOfMaxSpread();

    calculateWindSpeedAtTwentyFeet();
    crownFireActiveWindSpeed_ = 0.0;
    double rateAtActiveWind = 0.0;
    if (scott)
    {
        crownFireActiveWindSpeed_ = behave::activeWind(canopy.density,
            crownFuel_.getReactionIntensity(HeatSourceAndReactionIntensityUnits::BtusPerSquareFootPerMinute),
            crownFuel_.getHeatSink(HeatSinkUnits::BtusPerCubicFoot));
        Surface saved = surfaceFuel_;
        surfaceFuel_.setWindSpeed(crownFireActiveWindSpeed_, SpeedUnits::FeetPerMinute, WindHeightInputMode::TwentyFoot);
        surfaceFuel_.doSurfaceRunInDirectionOfMaxSpread();
        rateAtActiveWind = surfaceFuel_.getSpreadRate(SpeedUnits::FeetPerMinute);
        surfaceFuel_ = saved;
    }
    const auto result = behave::finishCrown(canopy, surface,
        crownFuel_.getSpreadRate(SpeedUnits::FeetPerMinute), scott, rateAtActiveWind);
    fireType_ = result.type;
    crownFractionBurned_ = result.fractionBurned;
    crownFireSpreadRate_ = result.crown.rate;
    crownFirelineIntensity_ = result.crown.intensity;
    crownFlameLength_ = result.crown.flame;
    finalSpreadRate_ = result.finalFire.rate;
    finalHeatPerUnitArea_ = result.finalFire.heat;
    finalFirelineIntesity_ = result.finalFire.intensity;
    finalFlameLength_ = result.finalFire.flame;
    crownFireSize_.calculateFireBasicDimensions(true, windSpeedAtTwentyFeet_, SpeedUnits::MilesPerHour,
        crownFireSpreadRate_, SpeedUnits::FeetPerMinute);
    crownFireLengthToWidthRatio_ = crownFireSize_.getFireLengthToWidthRatio();
}

double Crown::getCrownFireSpreadRate(SpeedUnits::SpeedUnitsEnum spreadRateUnits) const
{
    return SpeedUnits::fromBaseUnits(crownFireSpreadRate_, spreadRateUnits);
}

double Crown::getCrownFireSpreadDistance(LengthUnits::LengthUnitsEnum lengthUnits, double elapsedTime, TimeUnits::TimeUnitsEnum timeUnits) const
{
    double elapsedTimeInBaseUnits = TimeUnits::toBaseUnits(elapsedTime, timeUnits);
    double spreadRateInBaseUnits = crownFireSpreadRate_;
    double spreadDistanceInBaseUnits = spreadRateInBaseUnits * elapsedTimeInBaseUnits;
    return LengthUnits::fromBaseUnits(spreadDistanceInBaseUnits, lengthUnits);
}

double Crown::getSurfaceFireSpreadRate(SpeedUnits::SpeedUnitsEnum spreadRateUnits) const
{
    return surfaceFuel_.getSpreadRate(spreadRateUnits);
}

double Crown::getSurfaceFireSpreadDistance(LengthUnits::LengthUnitsEnum lengthUnits, double elapsedTime, TimeUnits::TimeUnitsEnum timeUnits) const
{
    return surfaceFuel_.getSpreadDistance(lengthUnits, elapsedTime, timeUnits);
}

double Crown::getCrownFirelineIntensity(FirelineIntensityUnits::FirelineIntensityUnitsEnum firelineIntensityUnits) const
{
    return FirelineIntensityUnits::fromBaseUnits(crownFirelineIntensity_, firelineIntensityUnits);
}

double Crown::getCrownFlameLength(LengthUnits::LengthUnitsEnum flameLengthUnits) const
{
    return LengthUnits::fromBaseUnits(crownFlameLength_, flameLengthUnits);
}

FireType::FireTypeEnum Crown::getFireType() const
{
    return fireType_;
}

double Crown::getFinalSpreadRate(SpeedUnits::SpeedUnitsEnum spreadRateUnits) const
{
    return SpeedUnits::fromBaseUnits(finalSpreadRate_, spreadRateUnits);
}

double Crown::getFinalHeatPerUnitArea(HeatPerUnitAreaUnits::HeatPerUnitAreaUnitsEnum heatPerUnitAreaUnits) const
{
    return HeatPerUnitAreaUnits::fromBaseUnits(finalHeatPerUnitArea_, heatPerUnitAreaUnits);
}

double Crown::getFinalFirelineIntesity(FirelineIntensityUnits::FirelineIntensityUnitsEnum firelineIntensityUnits) const
{
    return FirelineIntensityUnits::fromBaseUnits(finalFirelineIntesity_, firelineIntensityUnits);
}

double Crown::getFinalFlameLength(LengthUnits::LengthUnitsEnum flameLengthUnits) const
{
    return LengthUnits::fromBaseUnits(finalFlameLength_, flameLengthUnits);
}

double Crown::getCrownFireLengthToWidthRatio() const
{
    return crownFireLengthToWidthRatio_;
}

double Crown::getCrownFireArea(AreaUnits::AreaUnitsEnum areaUnits, double elapsedTime, TimeUnits::TimeUnitsEnum timeUnits) const
{
    return crownFireSize_.getFireArea(true, areaUnits, elapsedTime, timeUnits);
}

double Crown::getCrownFirePerimeter(LengthUnits::LengthUnitsEnum lengthUnits, double elapsedTime, TimeUnits::TimeUnitsEnum timeUnits) const
{
    return crownFireSize_.getFirePerimeter(true, lengthUnits, elapsedTime, timeUnits);
}

double Crown::getCriticalOpenWindSpeed(SpeedUnits::SpeedUnitsEnum speedUnits) const
{
    return SpeedUnits::fromBaseUnits(crownFireActiveWindSpeed_, speedUnits);
}

double Crown::getCrownFractionBurned() const
{
    return crownFractionBurned_;
}

void Crown::initializeMembers()
{
    fireType_ = FireType::Surface;
    finalSpreadRate_ = 0.0;
    finalHeatPerUnitArea_ = 0.0;
    finalFirelineIntesity_ = 0.0;
    finalFlameLength_ = 0.0;
    crownFirelineIntensity_ = 0.0;
    crownFlameLength_ = 0.0;
    crownFireSpreadRate_ = 0.0;
    windSpeedAtTwentyFeet_ = 0.0;
    crownFireLengthToWidthRatio_ = 1.0;
    crownFractionBurned_ = 0.0;

    crownFireActiveWindSpeed_ = 0.0;
    crownInputs_.initializeMembers();
}

void Crown::setFuelModels(FuelModels& fuelModels)
{
    fuelModels_ = &fuelModels;
}

void Crown::calculateWindSpeedAtTwentyFeet()
{
    WindHeightInputMode::WindHeightInputModeEnum windHeightInputMode;
    windHeightInputMode = surfaceFuel_.getWindHeightInputMode();

    if (windHeightInputMode == WindHeightInputMode::TwentyFoot)
    {
        windSpeedAtTwentyFeet_ = surfaceFuel_.getWindSpeed(SpeedUnits::FeetPerMinute, windHeightInputMode);
    }
    else if (windHeightInputMode == WindHeightInputMode::TenMeter)
    {
        WindSpeedUtility windSpeedUtility;
        double windSpeedAtTenMeters = surfaceFuel_.getWindSpeed(SpeedUnits::FeetPerMinute, windHeightInputMode);
        windSpeedAtTwentyFeet_ = windSpeedUtility.windSpeedAtTwentyFeetFromTenMeter(windSpeedAtTenMeters);
    }
}

void Crown::updateCrownInputs(int fuelModelNumber, double moistureOneHour, double moistureTenHour, double moistureHundredHour,
    double moistureLiveHerbaceous, double moistureLiveWoody, double moistureFoliar, FractionUnits::FractionUnitsEnum moistureUnits,
    double windSpeed, SpeedUnits::SpeedUnitsEnum windSpeedUnits, WindHeightInputMode::WindHeightInputModeEnum windHeightInputMode,
    double windDirection, WindAndSpreadOrientationMode::WindAndSpreadOrientationModeEnum windAndSpreadOrientationMode, double slope,
    SlopeUnits::SlopeUnitsEnum slopeUnits, double aspect, double canopyCover, FractionUnits::FractionUnitsEnum coverUnits, double canopyHeight,
    double canopyBaseHeight, LengthUnits::LengthUnitsEnum canopyHeightUnits, double crownRatio, FractionUnits::FractionUnitsEnum crownRatioUnits,
    double canopyBulkDensity, DensityUnits::DensityUnitsEnum densityUnits)
{
    surfaceFuel_.updateSurfaceInputs(fuelModelNumber, moistureOneHour, moistureTenHour, moistureHundredHour, moistureLiveHerbaceous,
        moistureLiveWoody, moistureUnits, windSpeed, windSpeedUnits, windHeightInputMode, windDirection,
        windAndSpreadOrientationMode, slope, slopeUnits, aspect, canopyCover, coverUnits, canopyHeight, canopyHeightUnits, crownRatio, crownRatioUnits);
    crownInputs_.updateCrownInputs(canopyBaseHeight, canopyHeightUnits, canopyBulkDensity, densityUnits, moistureFoliar, moistureUnits);
}

void Crown::setCanopyBaseHeight(double canopyBaseHeight, LengthUnits::LengthUnitsEnum heightUnits)
{
    crownInputs_.setCanopyBaseHeight(canopyBaseHeight, heightUnits);
}

void Crown::setCanopyBulkDensity(double canopyBulkDensity, DensityUnits::DensityUnitsEnum densityUnits)
{
    crownInputs_.setCanopyBulkDensity(canopyBulkDensity, densityUnits);
}

void Crown::setMoistureFoliar(double moistureFoliar, FractionUnits::FractionUnitsEnum moistureUnits)
{
    crownInputs_.setMoistureFoliar(moistureFoliar, moistureUnits);
}

std::string Crown::getFuelCode(int fuelModelNumber) const
{
    return fuelModels_->getFuelCode(fuelModelNumber);
}

std::string Crown::getFuelName(int fuelModelNumber) const
{
    return fuelModels_->getFuelName(fuelModelNumber);
}

double Crown::getFuelbedDepth(int fuelModelNumber, LengthUnits::LengthUnitsEnum lengthUnits) const
{
    return fuelModels_->getFuelbedDepth(fuelModelNumber, lengthUnits);
}

double Crown::getFuelMoistureOfExtinctionDead(int fuelModelNumber, FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return fuelModels_->getMoistureOfExtinctionDead(fuelModelNumber, moistureUnits);
}

double Crown::getFuelHeatOfCombustionDead(int fuelModelNumber, HeatOfCombustionUnits::HeatOfCombustionUnitsEnum heatOfCombustionUnits) const
{
    return fuelModels_->getHeatOfCombustionDead(fuelModelNumber, heatOfCombustionUnits);
}

double Crown::getFuelHeatOfCombustionLive(int fuelModelNumber, HeatOfCombustionUnits::HeatOfCombustionUnitsEnum heatOfCombustionUnits) const
{
    return fuelModels_->getHeatOfCombustionLive(fuelModelNumber, heatOfCombustionUnits);
}

double Crown::getFuelLoadOneHour(int fuelModelNumber, LoadingUnits::LoadingUnitsEnum loadingUnits) const
{
    return fuelModels_->getFuelLoadOneHour(fuelModelNumber, loadingUnits);
}

double Crown::getFuelLoadTenHour(int fuelModelNumber, LoadingUnits::LoadingUnitsEnum loadingUnits) const
{
    return fuelModels_->getFuelLoadTenHour(fuelModelNumber, loadingUnits);
}

double Crown::getFuelLoadHundredHour(int fuelModelNumber, LoadingUnits::LoadingUnitsEnum loadingUnits) const
{
    return fuelModels_->getFuelLoadHundredHour(fuelModelNumber, loadingUnits);
}

double Crown::getFuelLoadLiveHerbaceous(int fuelModelNumber, LoadingUnits::LoadingUnitsEnum loadingUnits) const
{
    return fuelModels_->getFuelLoadLiveHerbaceous(fuelModelNumber, loadingUnits);
}

double Crown::getFuelLoadLiveWoody(int fuelModelNumber, LoadingUnits::LoadingUnitsEnum loadingUnits) const
{
    return fuelModels_->getFuelLoadLiveWoody(fuelModelNumber, loadingUnits);
}

double Crown::getFuelSavrOneHour(int fuelModelNumber, SurfaceAreaToVolumeUnits::SurfaceAreaToVolumeUnitsEnum savrUnits) const
{
    return fuelModels_->getSavrOneHour(fuelModelNumber, savrUnits);
}

double Crown::getFuelSavrLiveHerbaceous(int fuelModelNumber, SurfaceAreaToVolumeUnits::SurfaceAreaToVolumeUnitsEnum savrUnits) const
{
    return fuelModels_->getSavrLiveHerbaceous(fuelModelNumber, savrUnits);
}

double Crown::getFuelSavrLiveWoody(int fuelModelNumber, SurfaceAreaToVolumeUnits::SurfaceAreaToVolumeUnitsEnum savrUnits) const
{
    return fuelModels_->getSavrLiveWoody(fuelModelNumber, savrUnits);
}

bool Crown::isFuelDynamic(int fuelModelNumber) const
{
    return fuelModels_->getIsDynamic(fuelModelNumber);
}

bool Crown::isFuelModelDefined(int fuelModelNumber) const
{
    return fuelModels_->isFuelModelDefined(fuelModelNumber);
}

bool Crown::isFuelModelReserved(int fuelModelNumber) const
{
    return fuelModels_->isFuelModelReserved(fuelModelNumber);
}

bool Crown::isAllFuelLoadZero(int fuelModelNumber) const
{
    return fuelModels_->isAllFuelLoadZero(fuelModelNumber);
}

void Crown::updateCrownsSurfaceInputs(int fuelModelNumber, double moistureOneHour, double moistureTenHour,
    double moistureHundredHour, double moistureLiveHerbaceous, double moistureLiveWoody,
    FractionUnits::FractionUnitsEnum moistureUnits, double windSpeed,
    SpeedUnits::SpeedUnitsEnum windSpeedUnits, WindHeightInputMode::WindHeightInputModeEnum windHeightInputMode,
    double windDirection, WindAndSpreadOrientationMode::WindAndSpreadOrientationModeEnum windAndSpreadOrientationMode,
    double slope, SlopeUnits::SlopeUnitsEnum slopeUnits, double aspect, double canopyCover, FractionUnits::FractionUnitsEnum coverUnits,
    double canopyHeight, LengthUnits::LengthUnitsEnum canopyHeightUnits, double crownRatio, FractionUnits::FractionUnitsEnum crownRatioUnits)
{
    surfaceFuel_.updateSurfaceInputs(fuelModelNumber, moistureOneHour, moistureTenHour, moistureHundredHour,
        moistureLiveHerbaceous, moistureLiveWoody, moistureUnits, windSpeed, windSpeedUnits, windHeightInputMode,
        windDirection, windAndSpreadOrientationMode, slope, slopeUnits, aspect, canopyCover, coverUnits,
        canopyHeight, canopyHeightUnits, crownRatio, crownRatioUnits);
}

void  Crown::setCanopyCover(double canopyCover, FractionUnits::FractionUnitsEnum coverUnits)
{
    surfaceFuel_.setCanopyCover(canopyCover, coverUnits);
}

void  Crown::setCanopyHeight(double canopyHeight, LengthUnits::LengthUnitsEnum canopyHeightUnits)
{
    surfaceFuel_.setCanopyHeight(canopyHeight, canopyHeightUnits);
}

void  Crown::setCrownRatio(double crownRatio, FractionUnits::FractionUnitsEnum crownRatioUnits)
{
    surfaceFuel_.setCrownRatio(crownRatio, FractionUnits::Fraction);
}

void  Crown::setFuelModelNumber(int fuelModelNumber)
{
    surfaceFuel_.setFuelModelNumber(fuelModelNumber);
}

void  Crown::setMoistureOneHour(double moistureOneHour, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureOneHour(moistureOneHour, moistureUnits);
}

void  Crown::setMoistureTenHour(double moistureTenHour, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureTenHour(moistureTenHour, moistureUnits);
}

void  Crown::setMoistureHundredHour(double moistureHundredHour, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureHundredHour(moistureHundredHour, moistureUnits);
}

void Crown::setMoistureDeadAggregate(double moistureDead, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureDeadAggregate(moistureDead, moistureUnits);
    crownFuel_.setMoistureDeadAggregate(moistureDead, moistureUnits);
}

void  Crown::setMoistureLiveHerbaceous(double moistureLiveHerbaceous, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureLiveHerbaceous(moistureLiveHerbaceous, moistureUnits);
}

void  Crown::setMoistureLiveWoody(double moistureLiveWoody, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureLiveWoody(moistureLiveWoody, moistureUnits);
    crownFuel_.setMoistureLiveWoody(moistureLiveWoody, moistureUnits);
}

void Crown::setMoistureLiveAggregate(double moistureLive, FractionUnits::FractionUnitsEnum moistureUnits)
{
    surfaceFuel_.setMoistureLiveAggregate(moistureLive, moistureUnits);
    crownFuel_.setMoistureLiveAggregate(moistureLive, moistureUnits);
}

void Crown::setMoistureScenarios(MoistureScenarios& moistureScenarios)
{
    surfaceFuel_.setMoistureScenarios(moistureScenarios);
}

bool Crown::setCurrentMoistureScenarioByName(std::string moistureScenarioName)
{
    return surfaceFuel_.setCurrentMoistureScenarioByName(moistureScenarioName);
}

bool Crown::setCurrentMoistureScenarioByIndex(int moistureScenarioIndex)
{
    return surfaceFuel_.setCurrentMoistureScenarioByIndex(moistureScenarioIndex);
}

void Crown::setMoistureInputMode(MoistureInputMode::MoistureInputModeEnum moistureInputMode)
{
    surfaceFuel_.setMoistureInputMode(moistureInputMode);
    crownFuel_.setMoistureInputMode(moistureInputMode);
}

void  Crown::setSlope(double slope, SlopeUnits::SlopeUnitsEnum slopeUnits)
{
    surfaceFuel_.setSlope(slope, slopeUnits);
}

void  Crown::setAspect(double aspect)
{
    surfaceFuel_.setAspect(aspect);
}

void  Crown::setWindSpeed(double windSpeed, SpeedUnits::SpeedUnitsEnum windSpeedUnits, WindHeightInputMode::WindHeightInputModeEnum windHeightInputMode)
{
    surfaceFuel_.setWindSpeed(windSpeed, windSpeedUnits, windHeightInputMode);
}

void  Crown::setWindDirection(double windDirection)
{
    surfaceFuel_.setWindDirection(windDirection);
}

void Crown::setWindHeightInputMode(WindHeightInputMode::WindHeightInputModeEnum windHeightInputMode)
{
    surfaceFuel_.setWindHeightInputMode(windHeightInputMode);
    crownFuel_.setWindHeightInputMode(windHeightInputMode);
}

void  Crown::setWindAndSpreadOrientationMode(WindAndSpreadOrientationMode::WindAndSpreadOrientationModeEnum windAndSpreadAngleMode)
{
    surfaceFuel_.setWindAndSpreadOrientationMode(windAndSpreadAngleMode);
}

void Crown::setUserProvidedWindAdjustmentFactor(double userProvidedWindAdjustmentFactor)
{
    surfaceFuel_.setUserProvidedWindAdjustmentFactor(userProvidedWindAdjustmentFactor);
}

void Crown::setWindAdjustmentFactorCalculationMethod(WindAdjustmentFactorCalculationMethod::WindAdjustmentFactorCalculationMethodEnum windAdjustmentFactorCalculationMethod)
{
    surfaceFuel_.setWindAdjustmentFactorCalculationMethod(windAdjustmentFactorCalculationMethod);
}

int Crown::getFuelModelNumber() const
{
    return surfaceFuel_.getFuelModelNumber();
}

double Crown::getMoistureOneHour(FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return surfaceFuel_.getMoistureOneHour(moistureUnits);
}

double Crown::getMoistureTenHour(FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return surfaceFuel_.getMoistureTenHour(moistureUnits);
}

double Crown::getMoistureHundredHour(FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return surfaceFuel_.getMoistureHundredHour(moistureUnits);
}

double Crown::getMoistureLiveHerbaceous(FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return surfaceFuel_.getMoistureLiveHerbaceous(moistureUnits);
}

double Crown::getMoistureLiveWoody(FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return surfaceFuel_.getMoistureLiveWoody(moistureUnits);
}

int Crown::getNumberOfMoistureScenarios()
{
    return surfaceFuel_.getNumberOfMoistureScenarios();
}

int Crown::getMoistureScenarioIndexByName(std::string name)
{
    return surfaceFuel_.getMoistureScenarioIndexByName(name);
}

bool Crown::getIsMoistureScenarioDefinedByName(std::string name)
{
    return surfaceFuel_.getIsMoistureScenarioDefinedByName(name);
}

std::string Crown::getMoistureScenarioDescriptionByName(std::string name)
{
    return surfaceFuel_.getMoistureScenarioDescriptionByName(name);
}

double Crown::getMoistureScenarioOneHourByName(std::string name, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioOneHourByName(name, moistureUnits);
}

double Crown::getMoistureScenarioTenHourByName(std::string name, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioTenHourByName(name, moistureUnits);
}

double Crown::getMoistureScenarioHundredHourByName(std::string name, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioHundredHourByName(name, moistureUnits);
}

double Crown::getMoistureScenarioLiveHerbaceousByName(std::string name, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioLiveHerbaceousByName(name, moistureUnits);
}

double Crown::getMoistureScenarioLiveWoodyByName(std::string name, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioLiveWoodyByName(name, moistureUnits);
}

bool Crown::getIsMoistureScenarioDefinedByIndex(int index)
{
    return surfaceFuel_.getIsMoistureScenarioDefinedByIndex(index);
}

std::string Crown::getMoistureScenarioNameByIndex(int index)
{
    return surfaceFuel_.getMoistureScenarioNameByIndex(index);
}

std::string Crown::getMoistureScenarioDescriptionByIndex(int index)
{
    return surfaceFuel_.getMoistureScenarioDescriptionByIndex(index);
}

double Crown::getMoistureScenarioOneHourByIndex(int index, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioOneHourByIndex(index, moistureUnits);
}

double Crown::getMoistureScenarioTenHourByIndex(int index, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioTenHourByIndex(index, moistureUnits);
}

double Crown::getMoistureScenarioHundredHourByIndex(int index, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioHundredHourByIndex(index, moistureUnits);
}

double Crown::getMoistureScenarioLiveHerbaceousByIndex(int index, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioLiveHerbaceousByIndex(index, moistureUnits);
}

double Crown::getMoistureScenarioLiveWoodyByIndex(int index, FractionUnits::FractionUnitsEnum moistureUnits)
{
    return surfaceFuel_.getMoistureScenarioLiveWoodyByIndex(index, moistureUnits);
}

double Crown::getWindSpeed(SpeedUnits::SpeedUnitsEnum windSpeedUnits, WindHeightInputMode::WindHeightInputModeEnum windHeightInputMode) const
{
    return surfaceFuel_.getWindSpeed(windSpeedUnits, windHeightInputMode);
}

double Crown::getWindDirection() const
{
    return surfaceFuel_.getWindDirection();
}

double Crown::getSlope(SlopeUnits::SlopeUnitsEnum slopeUnits) const
{
    return surfaceFuel_.getSlope(slopeUnits);
}

double Crown::getAspect() const
{
    return surfaceFuel_.getAspect();
}

double Crown::getCanopyCover(FractionUnits::FractionUnitsEnum canopyCoverUnits) const
{
    return surfaceFuel_.getCanopyCover(canopyCoverUnits);
}

double Crown::getCanopyHeight(LengthUnits::LengthUnitsEnum canopyHeighUnits) const
{
    return surfaceFuel_.getCanopyHeight(canopyHeighUnits);
}

double Crown::getCrownRatio(FractionUnits::FractionUnitsEnum crownRatioUnits) const
{
    return surfaceFuel_.getCrownRatio(crownRatioUnits);
}

double Crown::getCanopyBaseHeight(LengthUnits::LengthUnitsEnum canopyHeightUnits) const
{
    return crownInputs_.getCanopyBaseHeight(canopyHeightUnits);
}

double Crown::getCanopyBulkDensity(DensityUnits::DensityUnitsEnum canopyBulkDensityUnits) const
{
    return crownInputs_.getCanopyBulkDensity(canopyBulkDensityUnits);
}

double Crown::getMoistureFoliar(FractionUnits::FractionUnitsEnum moistureUnits) const
{
    return crownInputs_.getMoistureFoliar(moistureUnits);
}
