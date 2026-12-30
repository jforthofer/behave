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

Link your C++14 application with the CMake target `behave_core`. The CPU surface
grid supports mixed fuel types and optional directional results.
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
| `runSurface` | Maximum spread and heading, optional directional spread, flame lengths, intensities and western aspen mortality. |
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

### Combined surface and crown simulation on the CPU

Use `prepareFireBehavior` for a fixed landscape and changing weather. The
simulation owns the prepared landscape, mask and fuel table. It remembers the
execution options and visits the cells once per time step. The first run
prepares moisture-dependent quantities. Later runs compare values in each cell
even when the same array addresses are reused.

This example uses the grid, shape, models, slopes and options from the first
example. Replace the final surface call with the following code.

```cpp
FireBehaviorGridInputs land;
land.fuelModelNumber = models;
land.slope = slopes;
land.canopyCover = 0.5;
land.canopyHeight = 60;       // feet
land.canopyBaseHeight = 10;   // feet
land.canopyBulkDensity = 0.2; // kg/m³
land.method = CrownMethod::ScottAndReinhardt;
auto simulation = grid.prepareFireBehavior(shape, land, options);

FireWeatherGridInputs weather;
weather.windSpeed = 12;      // mph at 20 feet
weather.windDirection = 45;
weather.moistureOneHour = .06;
weather.moistureTenHour = .07;
weather.moistureHundredHour = .08;
weather.moistureLiveHerbaceous = .60;
weather.moistureLiveWoody = .90;
weather.moistureFoliar = 1.0;

std::vector<double> surface(shape.cellCount()), potential(shape.cellCount());
std::vector<FireType::FireTypeEnum> types(shape.cellCount());
FireBehaviorGridOutputs results;
results.surface.spreadRate = surface.data();
results.crown.spreadRate = potential.data();
results.finalSpreadRate = rates.data();
results.fireType = types.data();
results.status = status.data();
simulation.run(weather, results);

// Consume the results before the next step overwrites them.
weather.windDirection = 90;
weather.moistureOneHour = .05;
simulation.run(weather, results);
```

- All eight weather fields accept scalars or row-major arrays. Wind height
  (20 feet or 10 meters), orientation, canopy, fuel, terrain and mask stay fixed.
  Prepare again to change them. Use separate copies for concurrent simulations.
- The surface and crown calculations share the actual surface fire behavior.
  Wind adjustment uses the crown ratio derived from canopy geometry by default.
  To match a separate surface simulation, supply the same ratio there.
  `land.windAdjustment` also accepts `DontUseCrownRatio` or `UserInput` with
  `land.windAdjustmentFactor`. The model 10 reference run remains independent.
- Zero canopy bulk density selects surface-only behavior. These cells ignore
  foliar moisture, have zero crown outputs and report the surface results as
  final. Negative or nonfinite density is invalid. For positive density,
  provide canopy height, base height and foliar moisture. Only use fire type
  where status is `Success`.
- `results.crown` describes potential crown behavior. The final outputs follow
  the selected method. Fraction burned and critical open wind are Scott and
  Reinhardt diagnostics and return zero for Rothermel. Output units are shared
  across groups, with separate units for spread rates and wind speeds.
- To request directional surface spread, set `results.surface.directionOfInterest`
  in degrees and supply `results.surface.directionalSpreadRate`. This leaves
  the heading spread used for crown initiation unchanged.
- `land.fuelType` supports standard fuels, chaparral, western aspen and
  palmetto–gallberry using the input groups below. Two-fuel mixtures require
  `runSurface` and give `InvalidInput` here. Specialized fuel comparisons
  cover surface behavior. The combined path uses the same model 10 crown
  equations as for standard fuels.

### Predicting dead fuel moisture from weather

Use a separate moisture grid to drive the combined fire simulation above.
This model tracks 1-, 10- and 100-hour dead fuels through time. It runs on
the CPU with serial or OpenMP execution. The existing fine dead fuel lookup
tables remain available independently.

After creating `simulation`, `weather` and `results` above, allocate three
buffers once. Use the same mask for both grids.

```cpp
FuelMoistureOptions config;
config.activeMask = land.activeMask;
config.initialOneHour = .06;
config.initialTenHour = .08;
config.initialHundredHour = .12;
auto moisture = grid.prepareFuelMoisture(shape, config, options);

std::vector<double> one(shape.cellCount()), ten(shape.cellCount()), hundred(shape.cellCount());
FuelMoistureGridOutputs dead{one.data(), ten.data(), hundred.data()};
weather.moistureOneHour = one.data();
weather.moistureTenHour = ten.data();
weather.moistureHundredHour = hundred.data();

AtmosphericGridInputs air;
air.airTemperature = 25;       // Celsius
air.relativeHumidity = .35;    // fraction
air.solarRadiation = 550;      // W/m²
air.shade = .25;               // fraction blocked
air.fuelLevelWindSpeed = 2;    // mph at fuel level
air.precipitation = 0;         // mm during this interval

moisture.advance(air, 3600, dead);
simulation.run(weather, results);
const auto checkpoint = moisture.save();

// Next half hour, with 1 mm of liquid rain
air.precipitation = 1;
moisture.advance(air, 1800, dead);
simulation.run(weather, results);
```

- Each atmospheric field and initial moisture accepts a scalar or array.
  Initial moisture defaults to 12% in all classes. Prefer local measurements
  or spin up using historical weather. The three outputs and all other fire
  moisture inputs must use the same units. Supply live and foliar moisture
  separately. Keep the output arrays alive while the fire model reads them.
- Advance once per weather interval with positive elapsed seconds and
  representative conditions. Precipitation is interval depth, never a running
  gauge total. Split steps at changes in rain or weather and apportion depth
  accordingly. Snow, interception, runoff and snowmelt are not modeled.
  The fire model can run more frequently using the latest arrays.
- Shade is a fraction in [0,1]. Use zero shade for radiation already measured
  at the fuel. Fuel-level wind is distinct from above-canopy fire wind.
  Radiation and wind default to zero. Set `config.solarCorrection = false`
  before preparation to use ambient temperature and humidity directly.
- Masked and invalid cells return NaN and retain their prior state. Request
  `dead.status` to distinguish them. Missing weather intervals are skipped
  without interpolation. Invalid initial values in active cells reject setup.
- `save()` copies the shape, mask and three fractional moisture arrays into
  memory. Call `moisture.restore(checkpoint)` before replaying the next
  interval with the same model settings. Restore checks dimensions, active
  cells and values. Save the simulation clock and settings separately.
  Restoring updates internal state only. The next advance writes new outputs.

#### Equations and calibration limits

The equilibrium backend uses [Mandel et al. (2014), equations 3 and 4](https://nhess.copernicus.org/articles/14/2829/2014/nhess-14-2829-2014.pdf#page=6).
It integrates the exponential response for constant conditions over each
interval. Moisture between wetting and drying equilibria stays unchanged.
The optional [Byram–Jemison correction in Rothermel et al. (1986), equations 1 and 2](https://www.frames.gov/documents/behaveplus/publications/Rothermel_etal_1986_INT-RP-359.pdf#page=13)
estimates conditions at the fuel. Applying this fine-fuel correction to all
three classes is a modeling assumption.

The default liquid-rain parameters are 2.5 saturation fraction, 14 hours
wetting time, 0.05 mm/h threshold and 8 mm/h scale. These published values
were fitted for 10-hour fuels. Their use for 1- and 100-hour fuels is provisional.
Set `config.oneHourRain`, `config.tenHourRain` and `config.hundredHourRain`
independently for local calibration. Check against measured moisture before
operational use. Nelson is an external comparison model only.

### Repeated weather updates on the CPU

When fuel moisture and terrain stay fixed, prepare the standard surface grid
once. This saves fuel-bed and wind-adjustment calculations on each update.
For example, reuse the inputs and output buffers in the first example.

```cpp
auto prepared = grid.prepareSurface(shape, in, options);
prepared.run(in.windSpeed, in.windDirection, out, options);
// Consume the first result before overwriting the same buffers.
prepared.run(12.0, 90.0, out, options);
```

For crown fire, reuse the canopy inputs and crown outputs from the preceding
crown example. Choose either Rothermel or Scott and Reinhardt at preparation.

```cpp
canopy.method = CrownMethod::ScottAndReinhardt;
auto preparedCrown = grid.prepareCrown(shape, canopy, options);
preparedCrown.run(canopy.windSpeed, canopy.windDirection, crown, options);
// Save the first result before updating wind.
preparedCrown.run(18.0, 135.0, crown, options);
```

The crown snapshot stores both fuel beds, canopy thresholds and wind adjustment
factors. Use 20-foot or 10-meter wind. Each update recomputes fire type and
all requested `CrownGridOutputs`. Prepare a new snapshot to change methods.

#### Automatic moisture updates

Use `runWeather` at every time step when moisture can change. Pass the current
input fields, including all moisture classes, even when only one value changed.
For example, with the default fractional moisture units and the grids above,

```cpp
std::vector<double> oneHour(shape.cellCount(), 0.06);
in.moistureOneHour = oneHour.data();
canopy.moistureOneHour = oneHour.data();
oneHour[0] = 0.09;
prepared.runWeather(in, out, options);
canopy.moistureFoliar = 1.1;
preparedCrown.runWeather(canopy, crown, options);
```

Each call compares the current values with the last sample at each active
cell. Editing an array in place works. Changes in one-hour, ten-hour,
hundred-hour, live herbaceous or live woody moisture refresh the affected
fuel beds, including model 10 for crown runs. Changing moisture units also
refreshes the fuel beds. A foliar-only change updates canopy thresholds
independently. Invalid moisture can recover on the next valid sample.

Both methods accept scalar or per-cell wind fields. `run` uses the last
prepared or updated moisture without checking any input arrays for changes.
`runWeather` reads wind speed, direction, moisture and their units. Keep the
original wind speed units and height. Other inputs remain fixed. Prepare again
after changes to the fuel table, model numbers, mask, terrain, orientation,
canopy structure or wind adjustment settings.

The prepared grid owns its data. Copies share storage until a weather update
gives the updated copy its own state. Use separate copies for concurrent
scenarios and avoid simultaneous reads and updates on the same instance.
`storageBytes()` estimates storage for the snapshot and cell arrays, excluding
the fuel table's internal allocations.

The prepared surface path accepts the default scalar `SurfaceFuelType::Standard` with scalar
or per-cell fuel model numbers. It supports maximum spread rate, direction,
intensity, flame length and cell status. Use `runSurface` for specialized
fuels or directional outputs.

### Directional spread and specialized fuels on the CPU

To request both maximum and directional spread, add these lines before the
surface call in the first example. Bearings are degrees in the input orientation.
The default direction mode is `FromIgnitionPoint`.

```cpp
std::vector<double> directional(shape.cellCount());
in.directionOfInterest = 90.0;
in.directionMode = SurfaceFireSpreadDirectionMode::FromPerimeter;
out.directionalSpreadRate = directional.data();
```

You can also supply a bearing array and request `directionalFirelineIntensity`
or `directionalFlameLength` independently. Each uses the same units as its
maximum-spread counterpart.

Set `in.fuelType` to one `SurfaceFuelType` or a row-major array of types.
Supply common moisture, wind, slope and canopy inputs for every active cell.
Each cell reads only the fields for its selected fuel.

| SurfaceFuelType | Additional inputs |
| --- | --- |
| Standard (default) | `fuelModelNumber` |
| TwoFuel | `fuelModelNumber`, `twoFuel.secondFuelModelNumber`, `twoFuel.firstFuelCoverage`. Select Arithmetic (default), Harmonic or TwoDimensional with `twoFuel.method`. |
| Chaparral | `chaparral.depth`, `deadFraction` (fraction) and `totalLoad`. To infer load, set `mode` to `FuelLoadFromDepthAndChaparralType` and `type` to Chamise or MixedBrush. |
| PalmettoGallberry | `palmetto.ageOfRough`, `understoryHeight`, `coverage` and `overstoryBasalArea` |
| WesternAspen | `aspen.model` (1–5), `curing`, `dbh` and `severity`. Optional `out.aspenMortality` gives a fraction and NaN outside successful aspen cells. |

Standalone `runCrown` and `prepareCrown` require the default scalar Standard fuel type. The other CPU
modules compute scalar-only inputs once and copy results to active cells.
Containment workers also reuse results for up to 256 exact report rates per
call when resources and every other input are scalar. Crown spotting reuses
the flat distance when tree height, intensity and wind repeat, applying the
terrain correction separately for each cell.

### Surface and crown execution

The point and grid paths share the spread and crown equations in
`surfaceCompute.h` and `crownCompute.h`. For each grid call, each CPU worker
caches the most recent fuel-bed calculation per fuel model. A change to any
of the five moisture values triggers recalculation, including dynamic fuel
load transfer. Changes to wind, terrain and canopy are evaluated per cell.
Workers release their caches when the call returns, so custom models can
be changed between calls. The benchmark includes a continuously varying
moisture field to measure the cost when no calculations can be reused.

### Optional OpenMP target execution

`runSurface` and `runCrown` also accept `ExecutionBackend::OpenMPTarget`.
This experimental backend uses OpenMP target directives. An accelerator
requires an offload-capable compiler, its device runtime and compiler flags
for the intended device. Configure those through your CMake toolchain or
C++ flags at configure time. The default build leaves this backend off.

```sh
cmake -S . -B ../behave-build/target -DCMAKE_BUILD_TYPE=Release \
    -DBEHAVE_ENABLE_OPENMP=ON -DBEHAVE_ENABLE_OPENMP_TARGET=ON \
    -DBEHAVE_BUILD_BENCHMARKS=ON
cmake --build ../behave-build/target --parallel 4
OMP_TARGET_OFFLOAD=DISABLED ../behave-build/target/testGrid
```

Use `BehaveGrid::hasOpenMPTarget()` to check whether the backend was compiled
and `BehaveGrid::targetDeviceCount()` to check how many devices the runtime
reports. The runtime can fall back to the host. On an accelerator system,
require offloading for validation and benchmarking with the following commands.

```sh
OMP_TARGET_OFFLOAD=MANDATORY ../behave-build/target/testGrid
OMP_TARGET_OFFLOAD=MANDATORY ../behave-build/target/benchmarkGrid
```

For example, select target execution for the crown example above with
`options.backend = ExecutionBackend::OpenMPTarget;` before calling
`runCrown`. Host workers validate inputs, prepare fuel and canopy data, and
convert units. The target computes spread and fire behavior. Each call
allocates staging buffers and transfers prepared cells and results.
`numThreads` controls host preparation. Other modules reject target execution.
The benchmark includes staging and transfers in the reported wall time.
