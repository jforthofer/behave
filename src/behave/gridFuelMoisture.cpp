#include "gridExecution.h"
#include <algorithm>

namespace
{
using behave::nonnegative;
struct Worker {};

bool valid(const RainWettingParameters& p)
{
    return nonnegative(p.saturation) && nonnegative(p.lagHours) && p.lagHours > 0
        && nonnegative(p.thresholdMmPerHour) && nonnegative(p.scaleMmPerHour) && p.scaleMmPerHour > 0;
}

struct Equilibrium
{
    double drying, wetting;
};

bool equilibrium(const AtmosphericGridInputs& in, std::size_t i, bool solar, Equilibrium& result)
{
    double temperature = TemperatureUnits::toBaseUnits(in.airTemperature[i], in.temperatureUnits);
    double humidity = FractionUnits::toBaseUnits(in.relativeHumidity[i], in.humidityUnits);
    if (!std::isfinite(temperature) || temperature <= -459.67 || !nonnegative(humidity) || humidity > 1)
        return false;
    if (solar)
    {
        const double radiation = in.solarRadiation[i];
        const double shade = in.shade[i];
        const double wind = SpeedUnits::fromBaseUnits(SpeedUnits::toBaseUnits(in.fuelLevelWindSpeed[i],
            in.windSpeedUnits), SpeedUnits::MilesPerHour);
        if (!nonnegative(radiation) || !nonnegative(shade) || shade > 1 || !nonnegative(wind)) return false;
        // Byram and Jemison correction in Rothermel et al. (1986), eqs. 1-2.
        // Convert W/m² to cal/(cm² min). Temperature rise is in degrees F.
        const double incident = radiation * (1 - shade) * (60.0 / 41840.0);
        const double rise = incident / (.015 * wind + .026);
        temperature += rise;
        humidity *= std::exp(-.033 * rise);
    }
    // Mandel et al. (2014), section 3. RH and equilibria in percent.
    const double h = humidity * 100;
    const double c = TemperatureUnits::fromBaseUnits(temperature, TemperatureUnits::Celsius);
    const double thermal = .18 * (21.1 - c) * -std::expm1(-.115 * h);
    const double vapor = std::exp(.1 * h);
    const double drying = (.924 * std::pow(h, .679) + .000499 * vapor + thermal) / 100;
    const double wetting = (.618 * std::pow(h, .753) + .000454 * vapor + thermal) / 100;
    if (!std::isfinite(drying) || !std::isfinite(wetting)) return false;
    result.drying = std::max(0.0, drying);
    result.wetting = std::max(0.0, std::min(wetting, drying));
    return true;
}
}

PreparedFuelMoisture BehaveGrid::prepareFuelMoisture(GridShape shape, const FuelMoistureOptions& options,
    ExecutionOptions execution) const
{
    return PreparedFuelMoisture(shape, options, execution);
}

PreparedFuelMoisture::PreparedFuelMoisture(GridShape shape, const FuelMoistureOptions& options,
    ExecutionOptions execution)
    : rain_{options.oneHourRain, options.tenHourRain, options.hundredHourRain},
      execution_(execution), solar_(options.solarCorrection)
{
    if (options.method != DeadFuelMoistureMethod::EquilibriumTimeLag)
        throw std::invalid_argument("Unsupported dead fuel moisture model");
    if (execution.backend == ExecutionBackend::OpenMPTarget || execution.numThreads < 0)
        throw std::invalid_argument("Fuel moisture requires valid CPU execution options");
    if (execution.backend == ExecutionBackend::OpenMP && !BehaveGrid::hasOpenMP())
        throw std::runtime_error("Behave was built without OpenMP support");
    for (const auto& p : rain_)
        if (!valid(p)) throw std::invalid_argument("Invalid rain wetting parameters");
    const auto n = shape.cellCount();
    state_.shape = shape;
    state_.oneHour.resize(n);
    state_.tenHour.resize(n);
    state_.hundredHour.resize(n);
    state_.active.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        state_.active[i] = !options.activeMask || options.activeMask[i];
        if (!state_.active[i]) continue;
        state_.oneHour[i] = FractionUnits::toBaseUnits(options.initialOneHour[i], options.initialUnits);
        state_.tenHour[i] = FractionUnits::toBaseUnits(options.initialTenHour[i], options.initialUnits);
        state_.hundredHour[i] = FractionUnits::toBaseUnits(options.initialHundredHour[i], options.initialUnits);
        if (!nonnegative(state_.oneHour[i]) || !nonnegative(state_.tenHour[i]) || !nonnegative(state_.hundredHour[i]))
            throw std::invalid_argument("Invalid initial fuel moisture");
    }
}

void PreparedFuelMoisture::restore(const FuelMoistureState& saved)
{
    const auto n = state_.shape.cellCount();
    if (saved.shape.rows != state_.shape.rows || saved.shape.columns != state_.shape.columns ||
        saved.active != state_.active || saved.oneHour.size() != n || saved.tenHour.size() != n ||
        saved.hundredHour.size() != n)
        throw std::invalid_argument("Incompatible fuel moisture checkpoint");
    for (std::size_t i = 0; i < n; ++i)
        if (saved.active[i] && (!nonnegative(saved.oneHour[i]) || !nonnegative(saved.tenHour[i]) ||
            !nonnegative(saved.hundredHour[i])))
            throw std::invalid_argument("Invalid checkpoint moisture");
    state_ = saved;
}

void PreparedFuelMoisture::advance(const AtmosphericGridInputs& in, double elapsedSeconds,
    const FuelMoistureGridOutputs& out)
{
    const double hours = elapsedSeconds / 3600;
    if (!nonnegative(hours) || hours == 0) throw std::invalid_argument("Expected a positive time step in seconds");
    const double response[] = {-std::expm1(-hours), -std::expm1(-hours / 10), -std::expm1(-hours / 100)};
    double* const states[] = {state_.oneHour.data(), state_.tenHour.data(), state_.hundredHour.data()};
    double* const outputs[] = {out.moistureOneHour, out.moistureTenHour, out.moistureHundredHour};
    behave::runGrid<Worker>(state_.shape, execution_, state_.active.data(), out.status,
        {outputs[0], outputs[1], outputs[2]}, [&](Worker&, std::size_t i) {
            const double depth = LengthUnits::fromBaseUnits(LengthUnits::toBaseUnits(in.precipitation[i],
                in.precipitationUnits), LengthUnits::Millimeters);
            const double rate = depth / hours;
            Equilibrium eq;
            if (!nonnegative(rate) || !equilibrium(in, i, solar_, eq)) return CellStatus::InvalidInput;
            for (int k = 0; k < 3; ++k)
            {
                double& m = states[k][i];
                const auto& p = rain_[k];
                if (rate > p.thresholdMmPerHour)
                {
                    const double wet = -std::expm1(-(rate - p.thresholdMmPerHour) / p.scaleMmPerHour);
                    m += (p.saturation - m) * -std::expm1(-hours * wet / p.lagHours);
                }
                else
                {
                    const double target = std::max(eq.wetting, std::min(m, eq.drying));
                    m += (target - m) * response[k];
                }
                if (outputs[k]) outputs[k][i] = FractionUnits::fromBaseUnits(m, out.units);
            }
            return CellStatus::Success;
        });
}
