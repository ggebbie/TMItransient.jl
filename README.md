# TMItransient

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://ggebbie.github.io/TMItransient.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://ggebbie.github.io/TMItransient.jl/dev)
[![Build Status](https://github.com/ggebbie/TMItransient.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ggebbie/TMItransient.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/ggebbie/TMItransient.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/ggebbie/TMItransient.jl)

Transient simulations using the TMI circulation matrix. This Julia package builds upon 
the package [TMI.jl](https://github.com/ggebbie/TMI.jl).

# ExponentialUtilities

The gold standard for Julia is to use the `OrdinaryDifferentialEquations` package, but that package introduced a bug into this package after version 6.33.3. It is also a heavy dependency. Here we have implemented an algorithm with `ExponentialUtilities` to get around these two issues.

The use of `ExponentialUtilities` requires some extra thought. Results depend on which timestep we choose. By trial and error, we currently get the best global results with a time coordinate:
```julia
τs = vcat(0:0.01:1.0,1.01:0.1:10,11:4000)
```
Incorrect choices can lead to numerical error or instability. We also find         that this algorithm doesn't converge to 1 as well (overshoots). We should also check whether negative values are possible.

Ultimately we would like to re-introduce a QNDF (or other OrdinaryDifferentialEquation) solver for comparison. Previously, a QNDF method seems to have speedup of about 2x over `ExponentialUtilities`. Some benchmarks include: 90 wall seconds for 100 years, 98 seconds for 2000, 106 for 10k. The exponential algorithm, on the other hand, took 167 sec for 4k.

# To do

- add region to step_response and impulse_response
- use underscores in some function names 

# Package setup

This package was setup with PkgTemplates.jl. 
