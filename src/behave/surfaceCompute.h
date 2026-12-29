#ifndef BEHAVE_SURFACE_COMPUTE_H
#define BEHAVE_SURFACE_COMPUTE_H

#include <cmath>
#include "fireSize.h"
#include "surfaceFuelbedIntermediates.h"

namespace behave
{
// Quantities in Behave base units. Only the fuel model and moisture affect
// these coefficients for standard single-fuel runs, including dynamic fuels.
struct PreparedFuel
{
    double reactionIntensity, heatSink, residenceTime, baseRate;
    double windB, windC, packingPower, inversePackingPower, slopeCoefficient;
};

inline double baseSpreadRate(double reaction, double flux, double heatSink)
{
    return heatSink < 1e-7 ? 0.0 : reaction * flux / heatSink;
}

inline PreparedFuel prepareFuel(const SurfaceFuelbedIntermediates& bed, double reaction)
{
    const double sigma = bed.getSigma();
    const double relative = bed.getRelativePackingRatio();
    // Rothermel (1972), equations 48-50. Keep the two powers separate to
    // preserve rounding at the wind limit.
    const double windE = 0.715 * std::exp(-0.000359 * sigma);
    return {reaction, bed.getHeatSink(), sigma < 1e-7 ? 0.0 : 384.0 / sigma,
        baseSpreadRate(reaction, bed.getPropagatingFlux(), bed.getHeatSink()),
        0.02526 * std::pow(sigma, 0.54), 7.47 * std::exp(-0.133 * std::pow(sigma, 0.55)),
        std::pow(relative, windE), std::pow(relative, -windE),
        5.275 * std::pow(bed.getPackingRatio(), -0.3)};
}

struct SpreadInputs
{
    double midflameWind; // ft/min
    double windDirection, slope, aspect; // degrees
    bool relativeToNorth;
};

struct Spread
{
    double rate, direction, windFactor, slopeFactor, effectiveWind, windLimit, windOnlyRate;
    bool limited;
};

#ifdef BEHAVE_OPENMP_TARGET
#pragma omp declare target
#endif

inline double firelineIntensity(double rate, double reaction, double residenceTime)
{
    return rate * reaction * (residenceTime / 60.0);
}

// Byram (1959), Albini (1976). Input in Btu/ft/s, output in feet.
inline double flameLength(double intensity)
{
    return intensity < 1e-7 ? 0.0 : 0.45 * std::pow(intensity, 0.46);
}

inline Spread spread(const PreparedFuel& fuel, const SpreadInputs& in,
    bool limitWind, bool needEffectiveWind, bool needDirection)
{
    constexpr double pi = 3.14159265358979323846;
    Spread result{};
    result.windFactor = in.midflameWind < 1e-7 ? 0.0 :
        std::pow(in.midflameWind, fuel.windB) * fuel.windC * fuel.inversePackingPower;
    const double grade = std::tan(in.slope / 180.0 * pi);
    result.slopeFactor = fuel.slopeCoefficient * (grade * grade);
    result.windLimit = 0.9 * fuel.reactionIntensity;
    if (result.slopeFactor > 0 && result.slopeFactor > result.windLimit)
        result.slopeFactor = result.windLimit;

    const double degrees = in.relativeToNorth ? in.windDirection - in.aspect : in.windDirection;
    const double radians = degrees * pi / 180.0;
    const double windRate = fuel.baseRate * result.windFactor;
    const double x = fuel.baseRate * result.slopeFactor + windRate * std::cos(radians);
    const double y = windRate * std::sin(radians);
    result.rate = fuel.baseRate + std::sqrt(x * x + y * y);
    result.windOnlyRate = fuel.baseRate * (1.0 + result.windFactor);

    if (needDirection)
    {
        double azimuth = std::atan2(y, x) * (180.0 / pi);
        if (azimuth < -1e-20) azimuth += 360.0;
        if (std::fabs(azimuth) < 0.5) azimuth = 0.0; // BehavePlus convention
        if (in.relativeToNorth)
        {
            azimuth += in.aspect + 180.0;
            while (azimuth >= 360.0) azimuth -= 360.0;
        }
        result.direction = azimuth;
    }

    if ((limitWind || needEffectiveWind) && fuel.baseRate > 0.0)
    {
        const double phi = result.rate / fuel.baseRate - 1.0;
        result.effectiveWind = std::pow(phi * fuel.packingPower / fuel.windC, 1.0 / fuel.windB);
        if (limitWind && result.effectiveWind > result.windLimit)
        {
            result.limited = true;
            result.effectiveWind = result.windLimit;
            const double cap = fuel.windC * std::pow(result.windLimit, fuel.windB) * fuel.inversePackingPower;
            result.rate = fuel.baseRate * (1.0 + cap);
            result.windOnlyRate = fuel.baseRate * (1.0 + (cap < result.windFactor ? cap : result.windFactor));
        }
    }
    return result;
}
#ifdef BEHAVE_OPENMP_TARGET
#pragma omp end declare target
#endif

// Catchpole et al. (1982). All rates are in ft/min. The two modes use
// different origins for the requested bearing on the fire ellipse.
inline double directionalRate(double forward, double heading, const FireSize& size, double bearing,
    SurfaceFireSpreadDirectionMode::SurfaceFireSpreadDirectionModeEnum mode)
{
    if (forward == 0.0) return 0.0;
    constexpr double pi = 3.14159265358979323846;
    const double beta = std::fabs(std::remainder(heading - bearing, 360.0));
    const double radians = beta * pi / 180.0;
    const double c = std::cos(radians);
    if (mode == SurfaceFireSpreadDirectionMode::FromIgnitionPoint)
    {
        const double e = size.getEccentricity();
        return forward * (1.0 - e) / (1.0 - e * c);
    }
    const double f = (forward + size.getBackingSpreadRate(SpeedUnits::FeetPerMinute)) / 2.0;
    const double h = size.getFlankingSpreadRate(SpeedUnits::FeetPerMinute);
    const double s = std::sin(radians);
    return (forward - f) * c + std::sqrt(f * f * c * c + h * h * s * s);
}

}
#endif
