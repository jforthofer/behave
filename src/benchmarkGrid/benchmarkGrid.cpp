#include "behaveGrid.h"
#include "fuelModels.h"
#include "surface.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>

template<class Run>
void benchmark(const char* name, std::size_t count, Run run)
{
    run(); // warm up
    std::vector<double> seconds;
    for (int trial = 0; trial < 5; ++trial)
    {
        const auto start = std::chrono::steady_clock::now();
        run();
        seconds.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    std::sort(seconds.begin(), seconds.end());
    std::cout << name << " median " << seconds[2] * 1000 << " ms, "
              << count / seconds[2] << " cells/s\n";
}

int main()
{
    const GridShape shape{200, 200};
    const auto n = shape.cellCount();
    FuelModels fuels;
    BehaveGrid grid(fuels);
    std::vector<int> models(n);
    std::vector<double> winds(n), slopes(n), rates(n), baseline(n);
    const int codes[] = {1, 101, 124, 145, 183};
    for (std::size_t i = 0; i < n; ++i)
    {
        models[i] = codes[i % 5];
        winds[i] = i % 23;
        slopes[i] = i % 41;
    }
    SurfaceGridInputs in;
    in.fuelModelNumber = models.data();
    in.windSpeed = winds.data();
    in.slope = slopes.data();
    in.moistureOneHour = 0.06;
    in.moistureTenHour = 0.07;
    in.moistureHundredHour = 0.08;
    in.moistureLiveHerbaceous = 0.60;
    in.moistureLiveWoody = 0.90;
    SurfaceGridOutputs out;
    out.spreadRate = rates.data();

    auto pointLoop = [&] {
        Surface point(fuels);
        for (std::size_t i = 0; i < n; ++i)
        {
            point.initializeMembers();
            point.updateSurfaceInputs(models[i], in.moistureOneHour[i], .07, .08, .60, .90, FractionUnits::Fraction,
                winds[i], SpeedUnits::MilesPerHour, WindHeightInputMode::TwentyFoot, 0,
                WindAndSpreadOrientationMode::RelativeToNorth, slopes[i], SlopeUnits::Degrees, 0,
                0, FractionUnits::Fraction, 0, LengthUnits::Feet, 0, FractionUnits::Fraction);
            point.doSurfaceRunInDirectionOfMaxSpread();
            baseline[i] = point.getSpreadRate(out.spreadRateUnits);
        }
    };
    benchmark("Surface point loop", n, pointLoop);
    benchmark("Surface serial grid", n, [&] { grid.runSurface(shape, in, out); });
    auto verify = [&] {
        for (std::size_t i = 0; i < n; ++i)
        {
            if (!(std::abs(rates[i] - baseline[i]) < 1e-6))
            {
                std::cerr << "Spread rate mismatch at cell " << i << '\n';
                return false;
            }
        }
        return true;
    };
    if (!verify()) return 1;
    if (BehaveGrid::hasOpenMP())
    {
        benchmark("Surface OpenMP grid (4 threads)", n, [&] {
            grid.runSurface(shape, in, out, {ExecutionBackend::OpenMP, 4});
        });
        if (!verify()) return 1;
    }

    if (BehaveGrid::hasOpenMPTarget())
    {
        std::cout << "OpenMP target devices reported: " << BehaveGrid::targetDeviceCount() << '\n';
        benchmark("Surface OpenMP target (including transfers)", n, [&] {
            grid.runSurface(shape, in, out, {ExecutionBackend::OpenMPTarget, 4});
        });
        if (!verify()) return 1;
    }

    CrownGridInputs canopy;
    static_cast<SurfaceGridInputs&>(canopy) = in;
    canopy.canopyCover = .5;
    canopy.canopyHeight = 60;
    canopy.canopyBaseHeight = 10;
    canopy.canopyBulkDensity = .2;
    canopy.moistureFoliar = 1.0;
    CrownGridOutputs result;
    for (auto method : {CrownMethod::Rothermel, CrownMethod::ScottAndReinhardt})
    {
        canopy.method = method;
        std::cout << (method == CrownMethod::Rothermel ? "Rothermel" : "Scott and Reinhardt") << '\n';
        result.finalSpreadRate = baseline.data();
        benchmark("Crown serial grid", n, [&] { grid.runCrown(shape, canopy, result); });
        if (BehaveGrid::hasOpenMP())
        {
            result.finalSpreadRate = rates.data();
            benchmark("Crown OpenMP grid (4 threads)", n, [&] {
                grid.runCrown(shape, canopy, result, {ExecutionBackend::OpenMP, 4});
            });
            if (!verify()) return 1;
        }
        if (BehaveGrid::hasOpenMPTarget())
        {
            result.finalSpreadRate = rates.data();
            benchmark("Crown OpenMP target (including transfers)", n, [&] {
                grid.runCrown(shape, canopy, result, {ExecutionBackend::OpenMPTarget, 4});
            });
            if (!verify()) return 1;
        }
    }

    // Continuously varying one-hour moisture forces a miss on every cell.
    std::vector<double> moisture(n);
    for (std::size_t i = 0; i < n; ++i) moisture[i] = .04 + .10 * i / n;
    in.moistureOneHour = moisture.data();
    benchmark("Varying moisture point loop", n, pointLoop);
    benchmark("Varying moisture serial grid", n, [&] { grid.runSurface(shape, in, out); });
    if (!verify()) return 1;
    if (BehaveGrid::hasOpenMP())
    {
        benchmark("Varying moisture OpenMP grid (4 threads)", n, [&] {
            grid.runSurface(shape, in, out, {ExecutionBackend::OpenMP, 4});
        });
        if (!verify()) return 1;
    }

    auto prepared = grid.prepareSurface(shape, in);
    std::cout << "Prepared surface storage " << prepared.storageBytes() << " bytes\n";
    benchmark("Surface preparation", n, [&] { grid.prepareSurface(shape, in); });
    auto windUpdates = [&](ExecutionOptions options) {
        in.windDirection = 0.0;
        benchmark("Direct wind update", n, [&] {
            in.windDirection = std::fmod(in.windDirection[0] + 15, 360.0);
            grid.runSurface(shape, in, out, options);
        });
        baseline = rates;
        prepared.run(in.windSpeed, in.windDirection, out, options);
        if (!verify()) return false;
        in.windDirection = 0.0;
        benchmark("Prepared wind update", n, [&] {
            in.windDirection = std::fmod(in.windDirection[0] + 15, 360.0);
            prepared.run(in.windSpeed, in.windDirection, out, options);
        });
        return true;
    };
    std::cout << "Wind updates serial\n";
    if (!windUpdates({})) return 1;
    if (BehaveGrid::hasOpenMP())
    {
        std::cout << "Wind updates OpenMP (4 threads)\n";
        if (!windUpdates({ExecutionBackend::OpenMP, 4})) return 1;
    }

    auto weatherUpdates = [&](auto& snapshot, auto& weather, auto& outputs) {
        benchmark("Static moisture serial", n, [&] { snapshot.runWeather(weather, outputs); });
        for (auto stride : {100, 1})
        {
            bool wetter = false;
            benchmark(stride == 100 ? "1% changed serial" : "100% changed serial", n, [&] {
                wetter = !wetter;
                for (std::size_t i = 0; i < n; i += stride)
                    moisture[i] = (wetter ? .05 : .04) + .10 * i / n;
                snapshot.runWeather(weather, outputs);
            });
        }
    };
    std::cout << "Surface weather updates\n";
    weatherUpdates(prepared, in, out);
    canopy.moistureOneHour = moisture.data();
    for (auto method : {CrownMethod::Rothermel, CrownMethod::ScottAndReinhardt})
    {
        canopy.method = method;
        std::cout << (method == CrownMethod::Rothermel ? "Rothermel" : "Scott and Reinhardt") << '\n';
        auto snapshot = grid.prepareCrown(shape, canopy);
        std::cout << "Prepared crown storage " << snapshot.storageBytes() << " bytes\n";
        benchmark("Crown preparation", n, [&] { grid.prepareCrown(shape, canopy); });
        auto updateCrown = [&](ExecutionOptions options) {
            result.finalSpreadRate = baseline.data();
            canopy.windDirection = 0.0;
            benchmark("Direct crown update", n, [&] {
                canopy.windDirection = canopy.windDirection[0] + 15;
                grid.runCrown(shape, canopy, result, options);
            });
            result.finalSpreadRate = rates.data();
            canopy.windDirection = 0.0;
            benchmark("Prepared crown update", n, [&] {
                canopy.windDirection = canopy.windDirection[0] + 15;
                snapshot.run(canopy.windSpeed, canopy.windDirection, result, options);
            });
            return verify();
        };
        std::cout << "Crown updates serial\n";
        if (!updateCrown({})) return 1;
        if (BehaveGrid::hasOpenMP())
        {
            std::cout << "Crown updates OpenMP (4 threads)\n";
            if (!updateCrown({ExecutionBackend::OpenMP, 4})) return 1;
        }
        weatherUpdates(snapshot, canopy, result);

        // Match the geometry-derived adjustment used by the crown calculation.
        canopy.crownRatio = 50.0 / 60.0;
        auto surfaceGrid = grid.prepareSurface(shape, canopy);
        FireBehaviorGridInputs land;
        land.method = method;
        land.fuelModelNumber = canopy.fuelModelNumber;
        land.slope = canopy.slope;
        land.canopyHeight = canopy.canopyHeight;
        land.canopyBaseHeight = canopy.canopyBaseHeight;
        land.canopyBulkDensity = canopy.canopyBulkDensity;
        land.canopyCover = canopy.canopyCover;
        FireWeatherGridInputs weather;
        weather.windSpeed = canopy.windSpeed;
        weather.moistureOneHour = canopy.moistureOneHour;
        weather.moistureTenHour = canopy.moistureTenHour;
        weather.moistureHundredHour = canopy.moistureHundredHour;
        weather.moistureLiveHerbaceous = canopy.moistureLiveHerbaceous;
        weather.moistureLiveWoody = canopy.moistureLiveWoody;
        weather.moistureFoliar = canopy.moistureFoliar;
        std::vector<double> separateSurface(n), combinedSurface(n);
        SurfaceGridOutputs surfaceOut;
        surfaceOut.spreadRate = separateSurface.data();
        result.finalSpreadRate = baseline.data();
        FireBehaviorGridOutputs combined;
        combined.surface.spreadRate = combinedSurface.data();
        combined.finalSpreadRate = rates.data();
        auto compareGrids = [&](ExecutionOptions options) {
            auto simulation = grid.prepareFireBehavior(shape, land, options);
            std::cout << "Separate / unified bytes " << surfaceGrid.storageBytes() + snapshot.storageBytes()
                      << " / " << simulation.storageBytes() << '\n';
            canopy.windDirection = 0.0;
            weather.windDirection = 0.0;
            benchmark("Separate weather updates", n, [&] {
                canopy.windDirection = canopy.windDirection[0] + 15;
                surfaceGrid.runWeather(canopy, surfaceOut, options);
                snapshot.runWeather(canopy, result, options);
            });
            benchmark("Unified weather update", n, [&] {
                weather.windDirection = weather.windDirection[0] + 15;
                simulation.run(weather, combined);
            });
            for (std::size_t i = 0; i < n; ++i)
                if (!(std::abs(combinedSurface[i] - separateSurface[i]) < 1e-6)) return false;
            return verify();
        };
        std::cout << "Combined serial\n";
        if (!compareGrids({})) return 1;
        if (BehaveGrid::hasOpenMP())
        {
            std::cout << "Combined OpenMP (4 threads)\n";
            if (!compareGrids({ExecutionBackend::OpenMP, 4})) return 1;
        }

    }

    std::vector<double> temperatures(n), humidity(n), sunshine(n), rain(n), ten(n), hundred(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        temperatures[i] = 22 + .3 * (i % 11);
        humidity[i] = .4 + .01 * (i % 13);
        sunshine[i] = 400 + i % 101;
        rain[i] = i % 20 == 0 ? 2 : 0;
    }
    AtmosphericGridInputs atmosphere;
    atmosphere.airTemperature = temperatures.data();
    atmosphere.relativeHumidity = humidity.data();
    atmosphere.solarRadiation = sunshine.data();
    atmosphere.fuelLevelWindSpeed = 2;
    atmosphere.precipitation = rain.data();
    FuelMoistureGridOutputs dead{moisture.data(), ten.data(), hundred.data()};
    auto deadModel = grid.prepareFuelMoisture(shape);
    benchmark("Dead moisture serial", n, [&] { deadModel.advance(atmosphere, 3600, dead); });
    if (BehaveGrid::hasOpenMP())
    {
        auto parallel = grid.prepareFuelMoisture(shape, {}, {ExecutionBackend::OpenMP, 4});
        benchmark("Dead moisture OpenMP (4 threads)", n, [&] { parallel.advance(atmosphere, 3600, dead); });
        const auto reference = deadModel.save();
        if (moisture != reference.oneHour || ten != reference.tenHour || hundred != reference.hundredHour)
            return 1;
    }

    // Additional CPU workloads. Species and resource schedules are shared
    // across cells, while tree diameters and report rates vary.
    std::vector<double> diameters(n);
    for (std::size_t i = 0; i < n; ++i) diameters[i] = 5.0 + (i % 30);
    MortalityGridInputs mortality;
    mortality.speciesCode = std::string("PSME");
    mortality.dbh = diameters.data();
    mortality.treeHeight = 80;
    mortality.crownRatio = .5;
    mortality.flameLengthOrScorchHeight = 40;
    benchmark("Mortality serial", n, [&] { grid.runMortality(shape, mortality, {rates.data()}); });
    if (!std::isfinite(rates[0])) return 1;

    SpotGridInputs spot;
    spot.source = SpotSource::ActiveCrown;
    spot.treeHeight = 60;
    spot.windSpeedAtTwentyFeet = 15;
    spot.flameLength = 20;
    spot.ridgeToValleyDistance = 1;
    spot.ridgeToValleyElevation = slopes.data();
    benchmark("Crown spotting serial", n, [&] { grid.runSpot(shape, spot, {nullptr, rates.data()}); });

    ContainGridResource crew{120, 480, 20};
    ContainGridInputs contain;
    contain.resources = &crew;
    contain.resourceCount = 1;
    contain.reportSize = 1;
    contain.reportRate = diameters.data();
    contain.lengthToWidthRatio = 3;
    const GridShape small{25, 40};
    benchmark("Containment (30 repeated rates) serial", small.cellCount(), [&] {
        grid.runContain(small, contain, {nullptr, rates.data()});
    });
    contain.reportRate = 5;
    benchmark("Uniform containment serial", small.cellCount(), [&] {
        grid.runContain(small, contain, {nullptr, rates.data()});
    });
}
