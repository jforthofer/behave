#ifndef BEHAVE_CROWN_COMPUTE_H
#define BEHAVE_CROWN_COMPUTE_H

#include "crown.h"
#include "surfaceCompute.h"

namespace behave
{
struct Canopy
{
    double density, heat, criticalIntensity, criticalRate;
};

// Inputs in feet, lb/ft^3 and fractional moisture. Convert the empirical
// thresholds once before entering the base-unit computation.
inline Canopy prepareCanopy(double height, double base, double density, double foliar)
{
    const double kgPerCubicMeter = DensityUnits::fromBaseUnits(density, DensityUnits::KilogramsPerCubicMeter);
    const double metersPerMinute = kgPerCubicMeter < 1e-7 ? 0.0 : 3.0 / kgPerCubicMeter;
    double percent = FractionUnits::fromBaseUnits(foliar, FractionUnits::Percent);
    double meters = LengthUnits::fromBaseUnits(base, LengthUnits::Meters);
    if (percent < 30.0) percent = 30.0;
    if (meters < 0.1) meters = 0.1;
    const double intensity = std::pow(0.010 * meters * (460.0 + 25.9 * percent), 1.5);
    return {density, density * (height - base) * 8000.0,
        FirelineIntensityUnits::toBaseUnits(intensity, FirelineIntensityUnits::KilowattsPerMeter),
        SpeedUnits::toBaseUnits(metersPerMinute, SpeedUnits::MetersPerMinute)};
}

struct FireBehavior
{
    double rate, heat, intensity, flame;
};

struct CrownResult
{
    FireBehavior finalFire;
    FireBehavior crown;
    double fractionBurned;
    FireType::FireTypeEnum type;
};

#ifdef BEHAVE_OPENMP_TARGET
#pragma omp declare target
#endif

// Scott and Reinhardt (2001), equation 20. Model 10 at zero slope,
// with a 0.4 wind adjustment factor. Returns 20-foot wind in ft/min.
inline double activeWind(double density, double reaction, double heatSink)
{
    const double activeRate = 3.28084 * (3.0 / (16.0185 * density));
    const double baseRate = reaction * 0.048317062998571636 / heatSink;
    const double factor = ((activeRate / 3.34) / baseRate - 1.0) / 0.0016102128596515481;
    return std::pow(factor, 1.0 / 1.4308256324729873) / 0.4;
}

inline FireBehavior crownBehavior(double rate, double heat, bool passive = false)
{
    // Preserve the order of operations of each published implementation.
    const double intensity = passive ? heat * rate / 60.0 : (rate / 60.0) * heat;
    // Thomas (1963), Btu/ft/s to feet.
    return {rate, heat, intensity, intensity <= 0.0 ? 0.0 : 0.2 * std::pow(intensity, 2.0 / 3.0)};
}

inline CrownResult finishCrown(const Canopy& canopy, const FireBehavior& surface,
    double model10Rate, bool scott, double surfaceRateAtActiveWind)
{
    CrownResult result{};
    result.crown = crownBehavior(3.34 * model10Rate, surface.heat + canopy.heat);
    const double transition = canopy.criticalIntensity < 1e-7 ? 0.0 : surface.intensity / canopy.criticalIntensity;
    const double active = canopy.criticalRate < 1e-7 ? 0.0 : result.crown.rate / canopy.criticalRate;
    if (scott)
    {
        const double initiation = 60.0 * canopy.criticalIntensity / surface.heat;
        const double range = surfaceRateAtActiveWind - initiation;
        double fraction = range > 1e-7 ? (surface.rate - initiation) / range : 0.0;
        result.fractionBurned = fraction > 1.0 ? 1.0 : (fraction < 0.0 ? 0.0 : fraction);
    }
    if (transition < 1.0)
    {
        result.type = active < 1.0 ? FireType::Surface : FireType::ConditionalCrownFire;
        result.finalFire = surface;
    }
    else if (active < 1.0)
    {
        result.type = FireType::Torching;
        if (scott)
        {
            const double rate = surface.rate + result.fractionBurned * (result.crown.rate - surface.rate);
            const double heat = surface.heat + canopy.heat * result.fractionBurned;
            result.finalFire = crownBehavior(rate, heat, true);
        }
        else
        {
            result.finalFire = result.crown;
            result.finalFire.rate = surface.rate;
        }
    }
    else
    {
        result.type = FireType::Crowning;
        result.finalFire = result.crown;
    }
    return result;
}
#ifdef BEHAVE_OPENMP_TARGET
#pragma omp end declare target
#endif
}
#endif
