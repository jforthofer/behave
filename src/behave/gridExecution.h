#ifndef BEHAVE_GRID_EXECUTION_H
#define BEHAVE_GRID_EXECUTION_H

#include "behaveGrid.h"
#include <cmath>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#ifdef BEHAVE_HAS_OPENMP
#include <omp.h>
#endif

namespace behave
{
inline bool nonnegative(double x)
{
    return std::isfinite(x) && x >= 0;
}

// Construct the module in place once per worker. Several point classes keep
// pointers to their own members and cannot be safely copied between threads.
template<class Worker, bool variableWork = false, class Calculate, class... Args>
void runGrid(GridShape shape, ExecutionOptions options, const unsigned char* mask,
    CellStatus* statuses, std::initializer_list<double*> outputs,
    Calculate calculate, const Args&... args)
{
    auto runCell = [&](Worker& worker, std::size_t i) {
        const auto status = mask && !mask[i] ? CellStatus::Masked : calculate(worker, i);
        if (statuses) statuses[i] = status;
        if (status != CellStatus::Success)
        {
            const double value = status == CellStatus::Nonburnable ? 0.0 :
                std::numeric_limits<double>::quiet_NaN();
            for (auto output : outputs)
            {
                if (output) output[i] = value;
            }
        }
    };
    if (options.backend == ExecutionBackend::OpenMPTarget)
        throw std::invalid_argument("OpenMP target supports only surface and crown grids");
    const auto count = shape.cellCount();
    if (options.numThreads < 0) throw std::invalid_argument("Negative thread count");
    if (options.backend == ExecutionBackend::OpenMP)
    {
#ifdef BEHAVE_HAS_OPENMP
        if (!count) return;
        int threads = options.numThreads ? options.numThreads : omp_get_max_threads();
        if (count < static_cast<std::size_t>(threads)) threads = static_cast<int>(count);
#pragma omp parallel num_threads(threads)
        {
            Worker worker{args...};
            if (variableWork)
            {
#pragma omp for schedule(guided)
                for (std::size_t i = 0; i < count; ++i) runCell(worker, i);
            }
            else
            {
#pragma omp for schedule(static)
                for (std::size_t i = 0; i < count; ++i) runCell(worker, i);
            }
        }
        return;
#else
        throw std::runtime_error("Behave was built without OpenMP support");
#endif
    }
    Worker worker{args...};
    for (std::size_t i = 0; i < count; ++i)
    {
        runCell(worker, i);
    }
}
}
#endif
