# GeometricSolutions

[![Stable Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGNI.github.io/GeometricSolutions.jl/stable)
[![Latest Docs](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaGNI.github.io/GeometricSolutions.jl/latest)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Build Status](https://github.com/JuliaGNI/GeometricSolutions.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/GeometricSolutions.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaGNI/GeometricSolutions.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/GeometricSolutions.jl)

*GeometricSolutions.jl* provides 0-based time-series and solution data structures for differential equation problems defined in [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) and integrated with [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl). It also provides integration return codes, solver statistics, error and invariant diagnostics, and optional HDF5 persistence for ensemble solutions.

## Features

- **Solution containers:** `GeometricSolution` and `EnsembleSolution` (subtypes of `GeometricBase.AbstractSolution`) with configurable storage stride (`step`); `GeometricSolution` provides component-wise series access (`sol.t`, `sol.q`, `sol[:q]`) and 0-based per-step state indexing (`sol[0]`, `sol[n]`), while `EnsembleSolution` collects one `GeometricSolution` per ensemble member.
- **Equation-specific type aliases:** `SolutionODE`, `SolutionDAE`, `SolutionSDE`, `SolutionPODE`, `SolutionPDAE`, and `SolutionPSDE` specialize `GeometricSolution` on the underlying `GeometricEquations` problem type for dispatch.
- **Zero-based series types:** `TimeSeries`, `DataSeries`, and `ScalarDataSeries` backed by `OffsetArrays`, together with `GeometricSolutions.ntimesteps` for floating-point step counting.
- **Return codes and solver statistics:** the public `GeometricSolutions.ReturnCode` enum module (`Default`, `Success`, `MaxIters`, `Stalled`, `InternalLineSearchFailed`, `InternalLinearSolveFailed`, `Unstable`), `successful_retcode`, and `IntegrationStats`.
- **Error and geometric diagnostics:** `maximum_error`, `relative_maximum_error`, `relative_norm_error`, `compute_difference`, `compute_relative_error`, `compute_error_drift`, `compute_invariant`, `compute_invariant_error`, `compute_momentum_error`, and `compute_one_form`.
- **Optional HDF5 persistence:** the `GeometricSolutionsHDF5Ext` package extension implements `GeometricBase.h5save` and `GeometricBase.h5load` for `EnsembleSolution` when `HDF5` is loaded (persisting time, state series, and parameters; `retcode` and `stats` reset to their defaults on load).

## Installation

*GeometricSolutions.jl* requires Julia 1.12 or later. Install it from the Julia REPL using Pkg:

```julia
using Pkg
Pkg.add("GeometricSolutions")
```

To run the Quick Start examples below, also add [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) and [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl). To enable HDF5 saving and loading for `EnsembleSolution`, install and load [HDF5.jl](https://github.com/JuliaIO/HDF5.jl) alongside *GeometricSolutions.jl*:

```julia
Pkg.add(["GeometricSolutions", "GeometricEquations", "GeometricBase", "HDF5"])
```

## Quick Start

Construct a `GeometricSolution` from a `GeometricEquations` problem, inspect 0-based time and state series, check the return code and statistics, and evaluate invariant diagnostics:

```julia
using GeometricEquations
using GeometricSolutions
using GeometricSolutions: ReturnCode

# Harmonic oscillator on [0, 10] with time step Δt = 0.1
v!(v, t, q, p, params) = (v .= p; nothing)
f!(f, t, q, p, params) = (f .= -q; nothing)
prob = PODEProblem(v!, f!, (0.0, 10.0), 0.1, [1.0], [0.0])

# Allocate a solution storing every time step (pass step > 1 to thin storage)
sol = GeometricSolution(prob)

# Populate the stored states and record the integration outcome
for n in 1:nstore(sol)
    t = sol[n].t
    sol[n].q .= cos(t)
    sol[n].p .= -sin(t)
end
sol.retcode = ReturnCode.Success

# Access 0-based series, states, return code, and statistics
sol.t[0], sol.q[0], sol.p[0]
successful_retcode(sol.retcode)
sol.stats

# Evaluate the Hamiltonian invariant and its relative error
hamiltonian(t, q, p, params) = (q[1]^2 + p[1]^2) / 2
H, relerr = compute_invariant_error(sol.t, sol.q, sol.p, parameters(prob), hamiltonian)
```

For an ensemble of problems, `EnsembleSolution` collects one `GeometricSolution` per member and supports HDF5 persistence once `HDF5` is loaded. HDF5 files persist time, state series, and parameters; each member's `retcode` and `stats` are not persisted and reset to `ReturnCode.Default` and default `IntegrationStats` on load:

```julia
using GeometricBase: h5load, h5save
using GeometricEquations
using GeometricSolutions
using HDF5

v!(v, t, q, params) = (v .= q; nothing)
ics = [(q = StateVariable([1.0]),), (q = StateVariable([2.0]),)]
ens = ODEEnsemble(v!, (0.0, 1.0), 0.1, ics)
esol = EnsembleSolution(ens)

h5save("ensemble.h5", esol)
loaded = h5load(EnsembleSolution, "ensemble.h5", ens)
```

## Documentation & Ecosystem

Full API reference documentation is available in the [stable documentation](https://JuliaGNI.github.io/GeometricSolutions.jl/stable) and the [latest development documentation](https://JuliaGNI.github.io/GeometricSolutions.jl/latest).

*GeometricSolutions.jl* is part of the [JuliaGNI](https://github.com/JuliaGNI) ecosystem:

- [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl) — shared interfaces (`AbstractSolution`, `State`, `h5save`, `h5load`).
- [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) — differential equation and ensemble problem definitions.
- [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl) — geometric numerical integrators that populate `GeometricSolution` and `EnsembleSolution`.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git-hook setup.
