# Working on Behave

Behave implements the extended Rothermel fire spread model and related wildfire
calculations in C++14.

## Where to work

- Start with `src/behave/behaveRun.h` for the public facade and
  `src/behave/client.cpp` for example usage. Follow the relevant module into
  its input handling and calculation code under `src/behave/`.
- Use the unit types and `toBaseUnits` / `fromBaseUnits` helpers in
  `behaveUnits.h`. Check which units the calculation expects before changing
  a conversion. For unit-related fixes, test equivalent inputs in two units.
- Follow the surrounding C++ style and preserve existing file notices.
  Register new implementation files and headers in the explicit `SOURCE`
  and `HEADERS` lists in `CMakeLists.txt`. Match filename case on Linux.

## Build and verify

Always build out of source in `../behave-build`. Run these commands from the
repository root. The root Makefile's build and test targets use `build/`,
so use CMake and run the test binaries directly.

```sh
cmake -S . -B ../behave-build
cmake --build ../behave-build --parallel 4
../behave-build/testBehave
```

Rebuild after edits. For optional clients, add `-DRAWS_BATCH=ON`,
`-DCOMPUTE_SPOT_PILE=ON`, `-DCOMPUTE_SPOT_SURFACE=ON`, or
`-DCOMPUTE_SPOT_TORCHING_TREES=ON` to the configure command as needed.

Add regression cases in `src/testBehave/testBehave.cpp` alongside related
cases. Use `reportTestResult` and the existing tolerance where applicable.
Check the failure count in the summary. Explain the source of any changed
expected values or tolerances.

For mortality changes, also run the FOFEM comparison from the repository root.

```sh
../behave-build/testMortality \
  src/testMortality/FOFEM_input.tre \
  src/testMortality/FOFEM_Mortality_Output.csv \
  ../behave-build/results.csv
```

This overwrites `../behave-build/results.csv`. Save a pre-change copy and
compare the absolute differences for affected rows. The program can exit
successfully despite differences. Preserve the reference inputs in
`src/testMortality/`.

## Generated files

Avoid `make clean`. It deletes the tracked `docs/` tree and leaves
`../behave-build` untouched. Regenerate Doxygen output with `make gendocs`
only when updating generated documentation.
