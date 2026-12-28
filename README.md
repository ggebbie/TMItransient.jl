# TMItransient

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://ggebbie.github.io/TMItransient.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://ggebbie.github.io/TMItransient.jl/dev)
[![Build Status](https://github.com/ggebbie/TMItransient.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ggebbie/TMItransient.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/ggebbie/TMItransient.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/ggebbie/TMItransient.jl)

Transient simulations using the TMI circulation matrix. This Julia package builds upon 
the package [TMI.jl](https://github.com/ggebbie/TMI.jl).

# Usage

All times are in years. Every function takes a TMI version string, the capture times `τ_capture` at which results are saved, and the keywords `region` (a TMI surface region, default `:GLOBAL`) and `τ_sim` (the solver's time grid, normally left at its default).

```julia
using TMItransient, TMI, Statistics
TMIversion = "modern_90x45x33_GH10_GH12"

# Step response: the response to "turning on" the surface of a region.
# Returns an EvolvingField (a time series of TMI Fields) saved at τ_capture.
D = step_response(TMIversion, [0.0, 1.0, 10.0, 100.0]; region = :GLOBAL)
D.times            # [0.0, 1.0, 10.0, 100.0]
Field(D, 2)        # the TMI.Field at the second time (also D[2], D[end], D[2:3], or `for c in D`)

# Save only a diagnostic of the field at each capture time, not the fields themselves.
times, gmean = step_response(TMIversion, [1.0, 10.0, 100.0]) do c
    mean(c)        # volume-weighted global mean, from TMI's `mean(::Field)`
end

# Values at locations, a vector of (lon, lat, depth) at each time
locs = [(200.0, 30.0, 500.0), (320.0, -10.0, 1000.0)]
times, y = step_response(observer(locs), TMIversion, [1.0, 10.0, 100.0])

# Impulse response: the time derivative of the step response (cell averages around each
# capture time). Capture times must be positive. Works with a diagnostic function too.
G = impulse_response(TMIversion, [1.0, 10.0, 100.0])
times, g = impulse_response(observer(locs), TMIversion, [1.0, 10.0, 100.0])

# Age statistics: when the step response reaches 10%, 50% and 90% of its steady state.
# τ_capture should run to equilibrium, ideally log-spaced.
stats = age_statistics(TMIversion, 10 .^ range(-1, 3.5, length = 40))
stats.t10, stats.t50, stats.t90        # TMI Fields, in years

# Mean age from the impulse response (compare with TMI.meanage)
a = mean_age_from_impulse(TMIversion, 10 .^ range(-2, log10(5000), length = 100))

# Fraction of the water in a vintage: left the surface between two calendar years
g = vintage_distribution(TMIversion, 1450, 1850; tmodern = 2025)   # use -Inf for "everything older"
```

Long capture times are expensive (a step response out to 4000 years takes about 2 minutes), so the examples above are best run with short times first. See the accuracy sections below for the solver settings.

# ExponentialUtilities

The gold standard for Julia is to use the `OrdinaryDifferentialEquations` package, but that package introduced a bug into this package after version 6.33.3. It is also a heavy dependency. Here we have implemented an algorithm with `ExponentialUtilities` to get around these two issues.

`ExponentialUtilities.expv` has no error control within a step, so results depend on the simulation time grid `τ_sim` and the Krylov size `m`. `step_response` therefore steps a steady-state-shifted problem (described in the next section) on a log-spaced grid and uses defaults found by testing: a 100-step `τ_sim` out to 4000 years and `m = 300`, about 2 minutes for a global step response. Both can be changed (`τ_sim` is a keyword argument; accuracy against steps and `m` is shown below). The step response may slightly overshoot its steady-state value or go slightly negative because of solver error, so the tests of bounds and monotonicity allow a tolerance of 1e-6 (we have not measured the actual size of the overshoot).

We would like to re-introduce a QNDF (or other `OrdinaryDiffEq`) solver for an independent check of the late-time errors. The old QNDF code is not part of the package at the moment. Benchmarks of the previous implementation: QNDF took 90 wall seconds for 100 years, 98 for 2000 and 106 for 10k, while the exponential algorithm took 167 seconds for 4k.

# Accuracy of the steady-state-shift step response

`step_response` uses the steady-state shift: the singular rows of `L` (surface and mixed-layer points) are dropped with `nonsingular_subset`, the interior is written as `x(t) = xf + dx(t)`, and `dx(t) = exp(t L_interior) dx0` is stepped with `ExponentialUtilities.expv` on a log-spaced grid `τ_sim`. Output is saved only at `τ_capture` (`simulate_capture`).

Script: `test/offline/step_response_accuracy.jl` (about 15 minutes, `julia --project=. test/offline/step_response_accuracy.jl`).

Test: `modern_90x45x33_GH10_GH12`, region `:GLOBAL`, 57,514 interior points, capture times up to 4000. The base run is the original default: 500 steps, Krylov size `m = 100`, `tol = 1e-6` (the defaults have since changed to a 100-step grid and `m = 300`, see the convergence test below). The table gives the maximum difference from the base run, in the shifted field (initial size about 1).

| run | time | t ≤ 10 | t = 100 | t = 500 | t = 1000 | t = 2000 | t = 4000 |
|---|---|---|---|---|---|---|---|
| 1500 steps, m=100, tol 1e-8 | 311 s | <1e-13 | 5e-13 | 3e-4 | 1.3e-3 | 0.080 | 0.034 |
| 500 steps, m=200, tol 1e-8 | 295 s | <1e-13 | 5e-14 | 3e-4 | 1.3e-3 | 0.079 | 0.043 |
| 100 steps, m=100, tol 1e-6 | 22 s | <1e-13 | 2e-4 | 0.010 | 0.13 | 0.11 | 0.024 |
| 100 steps, m=200, tol 1e-6 | 62 s | <1e-13 | 6e-11 | 3e-4 | 5e-3 | 0.032 | 0.005 |

(The base run itself took about 140 s.)

Findings:

- Early times (t ≤ 100) agree to about 1e-13 or better in every run except the coarse 100-step grid at `m = 100`, which differs by 2e-4 at t = 100. The base run is fine there.
- Late times (t ≥ 500): the two refined runs agree with each other at t = 500–2000 (about 3e-4, 1.3e-3, 0.08), so the base run is the less accurate one.
- There is no converged reference yet. At t = 4000 the two refined runs differ from each other (0.034 vs 0.043), so the late-time answer is uncertain at about the 0.03 level, which is large compared with a shifted field of size about 1.
- Both refined runs also tightened `tol` from 1e-6 to 1e-8, so the effect of tolerance cannot be separated from step count and Krylov size. Tolerance is probably the main factor.
- `expv` has no error control within a step, so long steps can be inaccurate without warning.

## Convergence test: tolerance and Krylov size

Script: `test/offline/step_response_convergence.jl` (about 8 minutes, `julia --project=. test/offline/step_response_convergence.jl`).

Same test case, 100-step grid. Differences are maximum differences from a reference run with `m = 400`, `tol = 1e-10` (191 s), in the shifted field.

| run (100-step grid) | time | t = 100 | t = 500 | t = 1000 | t = 2000 | t = 4000 |
|---|---|---|---|---|---|---|
| m=200, tol 1e-6 | 61 s | 6e-11 | 6.4e-4 | 6.5e-3 | 0.10 | 0.068 |
| m=200, tol 1e-8 | 60 s | 6e-11 | 6.4e-4 | 6.5e-3 | 0.10 | 0.068 |
| m=200, tol 1e-10 | 60 s | 6e-11 | 6.4e-4 | 6.5e-3 | 0.10 | 0.068 |
| m=300, tol 1e-10 | 117 s | 7e-14 | 6.5e-6 | 4.1e-4 | 8e-3 | 0.037 |

- `tol` has no effect: the three `m = 200` runs agree to every digit and take the same time. `expv` does not use `tol` to control accuracy here, so accuracy is set by `m`.
- Going from `m = 200` to `m = 300` reduces the errors by 10 to 100 times for t up to 2000, at about twice the cost.
- Late times are still not converged. At t = 4000 `m = 300` differs from the `m = 400` reference by 0.037, and the reference itself may be off at that level, so it is not a verified truth. (The 2-norm of the shifted field at t = 4000 is 0.92; these are maximum single-point differences, not relative errors.)
- `norm(dx)` decays monotonically: 204, 188, 147, 95, 58, 17, 0.92 at t = 1, 10, 100, 500, 1000, 2000, 4000.

Decision: the current defaults are `m = 300` with a 100-step `τ_sim` grid (about 2 minutes for a global step response with capture times up to 4000). The earlier 500-step grid would cost about 5 times as much.

Next steps:

1. Resurrect the QNDF solver for an independent check of the late-time errors.
2. Try `expv_timestep` with `adaptive = true`, which controls its own error.
3. Use the few slowest eigenmodes for the late-time tail (t above about 1000).

# Mean age from the impulse response

`TMItransient.mean_age_from_impulse(TMIversion, τ_capture)` integrates the impulse response, `Σ G Δτ t`, adds the water that has not arrived by the end of the record (`xf - D0 - Σ G Δτ`) at the end time `tend` (a lower bound), and divides by the steady state `xf`. The surface, at steady state from `t = 0`, has mean age 0. See the docstring for details.

# Mean age from the impulse response: offline test

The accuracy test needs a long impulse-response calculation (about 4 minutes), so it is not part of `runtests.jl`. Run it from the package root:

```
julia --project=. test/offline/test_mean_age_from_impulse.jl
```

Setup: `modern_90x45x33_GH10_GH12`, region `:GLOBAL`, 100 log-spaced capture times from 0.01 to 5000 years, default `τ_sim` and `m = 300`. The reference is `TMI.meanage` from the equilibrium inversion (global mean 715 years, maximum 1877 years). Errors are percent differences at interior points, with a 10-year floor on the denominator so young water does not dominate.

| version of the calculation | median error | 95th percentile | maximum |
|---|---|---|---|
| plain sum `Σ G Δτ t` (no correction) | 0.10 % | 0.46 % | 14.9 % |
| divide by `Σ G Δτ` (earlier correction) | 0.12 % | 0.43 % | 11.8 % |
| missing water arrives at `tend`, divided by `xf` (current) | 0.21 % | 0.29 % | 4.7 % |

The first two rows are from an earlier version of the code and no longer exist in it; they are kept for comparison. The current version has a slightly worse median error but a better 95th percentile and a much smaller maximum. It also gives exactly zero at the surface and mixed layer, where the earlier correction was undefined (0/0). With the current version the mean age at the compared points is 351.2 years against 350.5 years from `TMI.meanage`.

# Optional stiff solver: `alg = :qndf`

`step_response` (and so `impulse_response`) takes `alg = :exp` (default, the matrix exponential above) or `alg = :qndf`, the adaptive QNDF stiff solver. QNDF is an optional extension; load it first:

```julia
using TMItransient
using OrdinaryDiffEqBDF   # or: using OrdinaryDiffEq

D = step_response(TMIversion, τ_capture; region = :NATL, alg = :qndf)
```

`τ_sim` is not used with `:qndf`, because the solver chooses its own steps. The system is linear, so the extension passes the exact Jacobian to the solver. Without it, the stiff solvers return exploding solutions on this problem.

For NATL, `:qndf` agrees with `:exp` to about 1e-6 through 100 years. The difference is 4e-4 at 1000 years and 0.03 at 4000 years, which is the size of the late-time uncertainty of the `expv` solution described above. This gives an independent check of the late-time errors.

# Vintage planviews: visual test (offline)

`test/offline/vintage_visual_test/` re-makes the vintage maps of Jenkins et al. (2024, Nature Geoscience) with `vintage_distribution` and plots them for comparison with the original figures (code adapted from `NobleGasRelic`). It is not part of `runtests.jl`. It has its own project (TMI, TMItransient, `GeoPythonPlot`, `DrWatson`, `OrdinaryDiffEqBDF`); run it from that directory:

```
julia --project=. vintage_visual_test.jl
```

**What it does.** One `step_response` (global source, no cached step-response file) is captured at the lags 0, 222, 722, 1222, 1722 and 2222 years, for the modern year 2022. Each vintage is a difference of the step response between two lags, from `vintage_distribution(D, t₀, tf; tmodern = 2022, xf = xf)`: Modern Warming (1800–2022 CE), Little Ice Age (1300–1800), Medieval Climate Anomaly (800–1300), Dark Ages Cold Period (300–800), Roman Warm Period (−200–300), and pre-Roman Warm Period (before −200, using the steady state `xf`). It writes planviews of the percent of water in each vintage at 2000, 2500, 3000, 3500 and 4000 m, 30 PNGs per run.

**Toggles** (comment or uncomment one line each, near the top of the script):

- `TMIversion`: `modern_90x45x33_GH10_GH12` (4°×4°, the default) or `modern_180x90x33_GH11_GH12` (2°×2°). The file prefix is `TMI_4x4_2012` or `TMI_2x2_GH11_GH12`.
- `alg`: `:exp` (default) or `:qndf` (see above). `:exp` plots go to `plots/`, `:qndf` plots to `plots_qndf/`.

`plots_NobleGasRelic/` holds the original figures (planviews at 3500 m only). For the 4×4 version the file names match, so the images can be compared side by side. PNG files are git-ignored.

**Checks printed by the script.** The six vintages sum exactly to `xf - D(0)` (1 in the interior, 0 at the surface and mixed layer, which are at steady state from `t = 0`). The range of the fractions shows the numerical error of the step response:

| TMI version | `alg` | minimum fraction | maximum fraction | `step_response` time |
|---|---|---|---|---|
| 4°×4° | `:exp` | −1.3e-3 | 1.0000 | not timed |
| 4°×4° | `:qndf` | −9e-11 | 1.0000 | not timed |
| 2°×2° | `:exp` | −1.8e-2 | 1.0000 | not timed |
| 2°×2° | `:qndf` | −1.3e-10 | 1.0000 | 148 s |

Negative fractions are unphysical. With `:exp` they are about 1e-3 on the 4×4 grid and 2e-2 on the 2×2 grid; `:qndf` removes them. A complete run of the script took about 3 minutes or less for the 4×4 grid.

**Comparison with the original figures** (4×4, 3500 m, by eye): the large-scale patterns agree for all vintages that were compared (Modern Warming, Little Ice Age, pre-Roman Warm Period). The Pacific interior has low percentages that rise toward the Southern Ocean and the North Atlantic, and the contours sit in similar places. The 2×2 maps show the same patterns with more detail. `:qndf` and `:exp` give the same 4×4 maps: the Modern Warming image is pixel-identical and the other two differ in about 1% of pixels, which are shifts in contour lines. No numerical comparison with the original fields has been made.

**Notes.**

- `GeoPythonPlot` is not in the General registry. The project takes it from `ggebbie/GeoPythonPlot.jl` (rev `julia1.12`) through `[sources]`.
- With the current matplotlib 3.11 and cartopy 0.25, the axes title set inside `planviewplot` is not drawn in the saved PNG, so the script adds the title to the figure and saves again. The colorbar uses `GeoPythonPlot`'s `seismic` colormap; the original figures used `inferno_r`.

# Package setup

This package was setup with PkgTemplates.jl. 
