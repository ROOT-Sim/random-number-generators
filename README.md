# ROOT-Sim Random Number Generators Library

[![Continuous Integration](https://github.com/ROOT-Sim/random-number-generators/actions/workflows/build_and_test.yml/badge.svg)](https://github.com/ROOT-Sim/random-number-generators/actions/workflows/build_and_test.yml)
[![GitHub issues](https://img.shields.io/github/issues/ROOT-Sim/random-number-generators)](https://github.com/ROOT-Sim/random-number-generators/issues)
[![REUSE status](https://api.reuse.software/badge/github.com/ROOT-Sim/random-number-generators)](https://api.reuse.software/info/github.com/ROOT-Sim/random-number-generators)

*Brought to you by the [High Performance Computing & Simulation (HPCS)](https://hpcs.ing.uniroma2.it/) Research Group*

----------------------------------------------------------------------------------------

## Overview

The ROOT-Sim Random Number Generators (RNG) Library provides a collection of Piece-Wise Deterministic Random Number Generators designed for use in simulation models. It serves as a core component for the [ROOT-Sim](https://github.com/ROOT-Sim/cROOT-Sim) framework, delivering robust, high-performance, and reproducible random streams for Logical Processes.

## Features

This library supports multiple common statistical distributions and relies on a fast underlying Pseudo-Random Number Generator (PRNG), such as Xoroshiro, to ensure performance and statistical quality.

Available distributions and utilities include:

*   **Uniform Distributions:** Standard continuous random numbers and discrete 64-bit unsigned integers.
*   **Normal Distributions:** Standard normally distributed random values.
*   **Exponential Distributions:** Exponentially distributed random numbers for inter-arrival times.
*   **Gamma Distributions:** Support for the Gamma distribution shape parameters.
*   **Poisson Distributions:** Discrete probability distributions for event occurrences.
*   **Zipf Distributions:** Skewed distributions often used to model popularity or access patterns.
*   **Range Selections:** Uniform and non-uniform selections across defined minimum and maximum bounds.
*   **Multiple Independent Streams:** Per-stream `struct rng_t` contexts initialized via `initialize_stream()` and seeded with XXTEA from `master_seed`, supporting independent, reproducible streams per Logical Process or subsystem.

## Integration

To utilize the random number generation facilities in your model, include the main header:

```c
#include <ROOT-Sim/random.h>
```

This project relies on CMake and requires a C11-compliant compiler. To build and link the library, follow the standard CMake build process:

```bash
mkdir build
cd build
cmake ..
make
```

## Multiple Streams

Every generator function operates on an explicit `struct rng_t` context, so you can maintain any number of independent, reproducible random streams (for example, one per Logical Process or subsystem).

```c
#include <ROOT-Sim/random.h>

struct rng_t stream_a;
struct rng_t stream_b;

initialize_stream(0, &stream_a);
initialize_stream(1, &stream_b);

double u = Random(&stream_a);
double n = Normal(&stream_b);
```

`initialize_stream(unsigned stream, struct rng_t *ctx)` combines the `stream` identifier with `master_seed` and encrypts the 256-bit state using XXTEA so distinct stream IDs start from uncorrelated states.

### Setting the Master Seed

At startup, a constructor initialises `master_seed` from the current wall-clock time (`gettimeofday()` on POSIX, `GetTickCount()` on Windows). To get deterministic, reproducible sequences across runs, call `set_master_seed()` **before** calling `initialize_stream()`:

```c
#include <ROOT-Sim/random.h>

int main(void)
{
    set_master_seed(42);

    struct rng_t ctx;
    initialize_stream(0, &ctx);
    /* ... */
}
```

> `set_master_seed()` only affects subsequent calls to `initialize_stream()`; already-initialised `struct rng_t` contexts keep their existing state.

## Reversibility

The underlying xoshiro256\*\* state transition is a bijection over $\mathbb{F}_2^{256}$, so any single step can be inverted exactly using only bitwise operations:

```c
void RandomRewind(struct rng_t *ctx, uint64_t steps);
```

### Fixed-draw distributions

Distributions that always consume a fixed number of uniform draws are statelessly reversible via convenience macros: the reverse event handler only needs to know which function was called:

| Function | Uniform draws | Reverse macro |
| :--- | :--- | :--- |
| `RandomU64(ctx)` | 1 | `RandomU64Reverse(ctx)` |
| `Random(ctx)` | 1 | `RandomReverse(ctx)` |
| `Expent(ctx, mean)` | 1 | `ExpentReverse(ctx)` |
| `Poisson(ctx)` | 1 | `PoissonReverse(ctx)` |
| `RandomRange(ctx, min, max)` | 1 | `RandomRangeReverse(ctx)` |
| `RandomRangeNonUniform(ctx, x, min, max)` | 2 | `RandomRangeNonUniformReverse(ctx)` |
| `Normal(ctx)` (Box-Muller) | 2 | `NormalReverse(ctx)` |

### Variable-draw (rejection-sampling) distributions

`Gamma(ctx, ia)` (when `ia >= 6`) and `Zipf(ctx, skew, limit)` use rejection sampling and consume a variable number of uniform draws per call. Because multiple pre-states can map to the same post-state, they cannot be inverted from `struct rng_t` alone.

To reverse them in optimistic PDES without bloating `struct rng_t`, use the counted variants and store `steps` in transient per-event reverse metadata (reclaimed at GVT):

```c
// Forward handler
uint64_t steps = 0;
double g = GammaCount(&state->rng, 10, &steps); // or ZipfCount(&state->rng, skew, limit, &steps)
// save `steps` in event reverse metadata

// Reverse handler
RandomRewind(&state->rng, steps);
```

`Gamma()` and `Zipf()` are equivalent to calling `GammaCount(..., NULL)` and `ZipfCount(..., NULL)`. For `Gamma(ctx, ia)` with `ia < 6`, the direct method always consumes exactly `ia` uniform draws (`steps == ia`).

## License

This project is licensed under the GPL-3.0-only license, with some components utilizing the CC0-1.0 license. See the `LICENSES` directory or the REUSE configuration for more precise details regarding file-level licensing.
