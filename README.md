# Behave
A new implementation of the extended Rothermel model

## Dependencies
- [CMake](https://cmake.org/download/)
- [LLVM/Clang](https://clang.llvm.org/)
- [Doxygen](doxygen.nl)

## Building
```bash
make
```

## Creating Docs + Tags
```bash
make dev
```

## Testing

### Surface / Crown / Contain
```bash
make test
```

### Mortality
```
make test_mortality
```

## In-memory grids

Link your C++14 application with the CMake target `behave_core`. The surface
grid computes maximum spread for one fuel model per cell.
Each cell is independent. It does not propagate a fire front over time.

```sh
cmake -S . -B ../behave-build -DCMAKE_BUILD_TYPE=Release \
    -DBEHAVE_ENABLE_OPENMP=ON -DBEHAVE_BUILD_BENCHMARKS=ON
cmake --build ../behave-build --parallel 4
../behave-build/testBehave
../behave-build/testGrid
../behave-build/benchmarkGrid
```

The benchmark compares surface and crown spread rates and median runtimes
over five runs on a 200 × 200 grid. OpenMP is optional. The serial backend is the default.
Requesting OpenMP in a serial-only build throws `std::runtime_error`.

```cpp
#include "behaveGrid.h"
#include "fuelModels.h"
#include <vector>

int main()
{
    FuelModels fuels;
    BehaveGrid grid(fuels);
    GridShape shape{2, 3};
    int models[] = {101, 124, 99, 1, 124, 145};
    double slopes[] = {0, 30, 0, 5, 8, 12};
    SurfaceGridInputs in;
    in.fuelModelNumber = models;
    in.slope = slopes;              // degrees
    in.windSpeed = 5.0;             // mph at 20 feet
    in.windDirection = 45.0;        // degrees relative to north
    in.aspect = 95.0;
    in.moistureOneHour = 0.06;      // fraction
    in.moistureTenHour = 0.07;
    in.moistureHundredHour = 0.08;
    in.moistureLiveHerbaceous = 0.60;
    in.moistureLiveWoody = 0.90;

    std::vector<double> rates(shape.cellCount());
    std::vector<CellStatus> status(shape.cellCount());
    SurfaceGridOutputs out;
    out.spreadRate = rates.data();  // chains per hour
    out.status = status.data();

    ExecutionOptions options;
    if (BehaveGrid::hasOpenMP()) options = {ExecutionBackend::OpenMP, 4};
    grid.runSurface(shape, in, out, options);
}
```

Each numerical input accepts a constant or a contiguous array indexed by
`row * columns + column`. Unset numerical inputs default to zero. Set units
once per field using the options in `src/behave/behaveGrid.h`. Caller-owned
buffers must remain valid during the call and contain at least
`shape.cellCount()` elements. Keep output buffers separate from each other
and from inputs. Keep the fuel table alive and unchanged during execution.

All outputs are optional. Use `flameLength`, `firelineIntensity`, and
`directionOfMaxSpread` to request additional results. A zero in the optional
byte array `activeMask` marks a masked cell. Masked and invalid cells receive
NaN. Defined zero-load fuels receive zero for valid inputs. The status field
distinguishes these cases. Use fuel numbers 1–255 defined in the table,
angles in [0, 360], nonnegative slope below 90 degrees or nonnegative percent
slope, and cover and crown ratio in [0, 1] or equivalent percentages.

### Module coverage

Each method takes a shape, an input structure, an output structure and
optional execution settings. For example, `runSpot` uses `SpotGridInputs`
and `SpotGridOutputs`. Check `status` before reading categorical outputs
(`fireType` and `containmentStatus`), which are written only on success.
For containment, success means the solver ran. Read `containmentStatus` to
determine the outcome.

| Method | Calculation and input conventions |
| --- | --- |
| `runSurface` | Maximum spread, direction, flame length and fireline intensity for a single fuel model per cell. |
| `runCrown` | Rothermel or Scott and Reinhardt. Supply 20-foot or 10-meter wind, canopy base height in canopy height units, positive canopy bulk density (default kg/m³) and foliar moisture in moisture units. |
| `runFireSize` | Surface or crown ellipse dimensions, area and perimeter at the given elapsed time. Use effective wind and forward spread rate. |
| `runSpot` | Flat and mountainous spotting distances from a burning pile, surface fire, torching trees or active crown. Use 20-foot wind. Select one source per call. |
| `runIgnite` | Firebrand ignition probability and fuel temperature from one-hour moisture, air temperature and shade. |
| `runSafety` | Separation distance, zone radius and area using flame height, personnel and equipment counts and space per person and equipment unit. |
| `runMortality` | One tree per cell. Supply species codes as `std::string` values or arrays. The built-in species table supports crown scorch and bole char. Unknown species and unsupported equation pairs return `InvalidInput`. |
| `runContain` | Provide an array of `ContainGridResource` and its count. Each resource field can be constant or per cell. Arrival and duration default to minutes. Production and report rates share speed units. The solver uses the point API's default retry and simulation limits. |
| `runFineDeadFuelMoisture` | Supply zero-based category indexes from `FineDeadFuelMoistureTool`, including the month group and time-of-day index. |
| `runSlope` | Calculate slope, horizontal distance and elevation change from map measurements. Use 24000 for a 1:24000 scale. |

To run a crown calculation with the same surface inputs as the example above,
insert the following before the end of `main`. Crown calculations include their
own surface run. Request `surfaceSpreadRate` to retrieve that result directly.

```cpp
CrownGridInputs canopy;
static_cast<SurfaceGridInputs&>(canopy) = in;
canopy.method = CrownMethod::ScottAndReinhardt;
canopy.canopyCover = 0.5;
canopy.canopyHeight = 60.0;
canopy.canopyBaseHeight = 10.0;
canopy.canopyBulkDensity = 0.2;
canopy.moistureFoliar = 1.0;

std::vector<double> finalRates(shape.cellCount());
CrownGridOutputs crown;
crown.finalSpreadRate = finalRates.data();
crown.surfaceSpreadRate = rates.data();
crown.status = status.data();
grid.runCrown(shape, canopy, crown, options);
```

The grid API currently covers the calculations listed above. Two-fuel
surface runs, specialized vegetation inputs, directional surface spread,
and GPU execution remain outside this implementation.
