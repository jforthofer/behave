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

    benchmark("Surface point loop", n, [&] {
        Surface point(fuels);
        for (std::size_t i = 0; i < n; ++i)
        {
            point.initializeMembers();
            point.updateSurfaceInputs(models[i], .06, .07, .08, .60, .90, FractionUnits::Fraction,
                winds[i], SpeedUnits::MilesPerHour, WindHeightInputMode::TwentyFoot, 0,
                WindAndSpreadOrientationMode::RelativeToNorth, slopes[i], SlopeUnits::Degrees, 0,
                0, FractionUnits::Fraction, 0, LengthUnits::Feet, 0, FractionUnits::Fraction);
            point.doSurfaceRunInDirectionOfMaxSpread();
            baseline[i] = point.getSpreadRate(out.spreadRateUnits);
        }
    });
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
    }
}
