# Release Notes

All notable changes to GeometricSolutions.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31. 52 versions were released before it, the most recent tag
`v0.6.5`, and none of them are written up here: the record of that history is `git log` and the
tags. It is named as a gap rather than reconstructed, because a changelog assembled after the
fact loses exactly the reasoning that makes it worth keeping.

## [Unreleased]

### Breaking Changes

- **`TimeSeries{T, N, OT}` is now `TimeSeries{T, OT}`: the number of steps `N` is no type parameter
  any more.** `ntime(ts)` returns it as before. A signature or an annotation that names only
  `TimeSeries{T}` needs no change. With `N` in the type, the type of every `GeometricSolution`
  depended on its number of steps, so it could not be inferred, and each new number of steps compiled
  the constructor and every method that takes a solution again (35 ms for the constructor).

### Performance

- **The type of `GeometricSolution(problem)` is inferred where the type of `initialstate(problem)`
  is.** The constructor collected the data series and the periodicity by keys that were known only
  at runtime, which also made 2 to 4 allocations per stored state for a DAE, PODE, IODE or IDAE
  problem and none for an ODE problem, and it copied the initial state into a second one. Per stored
  state, it now allocates only the arrays of that state. For 1000 steps of an IDAE problem with 4
  components, a construction goes from 24 159 to 20 103 allocations, for an IODE problem from 20 131
  to 16 085, and for an ODE problem from 8 078 to 8 049 (Julia 1.13.5, GeometricBase 0.15.7, against
  `089ebbc`). `initialstate` is not inferred with GeometricBase 0.15.7. The stored values are
  unchanged.

- **The `GeometricSolution` constructor writes the times into the stored states without a dynamic
  dispatch per state.** The type of the initial state is not inferred from the problem, so the loop
  in the constructor dispatched at every state and made 5 allocations for each, about 256 bytes for
  an ODE problem and 432 bytes for an IODE problem. It now runs behind a function barrier. For 1000
  steps of an ODE problem with 4 components, a construction goes from 13 060 to 8 078 allocations
  and from 800 kB to 544 kB; for the corresponding IODE problem, from 25 113 to 20 131 allocations
  and from 1.68 MB to 1.25 MB (Julia 1.13.5, GeometricBase 0.15.7, against `2c7770e`). The stored
  values are unchanged.

### Changed

- The `[compat]` floor of GeometricBase is raised from 0.15.0 to 0.15.6. With an older version, a
  stored state of an ODE problem takes 1056 to 1376 bytes instead of 448, and the bound of
  `test/integration/solutions.jl` on the bytes per stored state fails.
- `KNOWN_ISSUES.md` drops K2, a `version` in `Project.toml` behind the newest tag: both are 0.7.4.

### Tests

- `test/integration/solutions.jl` checks that the constructor is inferred exactly when
  `initialstate` is, that the type of a solution does not depend on its number of steps, and that
  the values of the stored initial state share no array with the problem.
- `test/integration/solutions.jl` checks the time of every stored state, for `step = 1` and
  `step = 10`, and bounds the bytes that a construction allocates per stored state. The bound fails
  with the loop in the constructor body. `test/helpers/allocations.jl` holds `min_allocated`.
- `test/quality/explicit_imports.jl` enables `all_explicit_imports_are_public` and
  `all_qualified_accesses_are_public` (ignoring `Base.Callable`), and adds `test_explicit_imports`
  coverage for `GeometricSolutionsHDF5Ext` (with `no_implicit_imports` enabled and ignoring
  `HDF5.H5DataStore`).

## [0.7.4]

### New Features

- **A `GeometricSolution` carries the outcome of a run: `sol.retcode` and `sol.stats`.** The
  return code is a value of the new enum `ReturnCode.T`, with SciML's names `Default`,
  `Success`, `MaxIters`, `Stalled`, `InternalLineSearchFailed`, `InternalLinearSolveFailed` and
  `Unstable`. `ReturnCode` is public and not exported. The new exported
  `successful_retcode(retcode)` is `true` for `Success` only. The stats are the new exported
  type `IntegrationStats{R}`, isbits for an isbits `R`, with the counts `naccept`,
  `nnonliniter`, `nnonlinconvfail`, `nmaxiters`, `nstalled`, `nlinesearchfail`, `nsingular`,
  `nnonfinite` and `nresidual`, and the largest residual norm `maxfnorm::R`, where
  `R = real(datatype(problem))`. A new solution has `ReturnCode.Default` and
  `IntegrationStats{R}()`, every count 0 and `maxfnorm` zero; both fields can be assigned,
  `sol.retcode = ReturnCode.Unstable`, `sol.stats = stats`. This package only stores the two
  fields; nothing in it writes them during a run. The HDF5 extension neither stores nor
  restores them, so a solution read back has `Default` and zero stats. An `EnsembleSolution`
  has no return code of its own; each member solution has its fields. A solution component
  named `retcode` or `stats` shadows the field in `sol.retcode`, as components already shadow
  `step` and `nstore`; `getfield` reaches the field.

### Changes

- **`GeometricSolution` has a new last type parameter, `R`,** the real type of the stats, and
  each alias `SolutionODE`, `SolutionDAE`, `SolutionSDE`, `SolutionPODE`, `SolutionPDAE` and
  `SolutionPSDE` takes it too. Every constructor is unchanged, and a method on an alias is still
  more specific than one on `GeometricSolution`. A method written against the seven parameters,
  such as `compute_one_form(::GeometricSolution{dType, tType, tsType, dsType, stType, probType,
  perType})`, still matches; only code that spells out the full concrete type of a solution
  needs the eighth parameter.

## [0.7.3]

### Bug Fixes

- **The `ntimesteps` docstring defines `T`.** The signature now reads
  `ntimesteps(tbegin::T, tend::T, Δt::T) where {T <: AbstractFloat}` and the tolerance
  `8 * eps(T) * max(abs(tbegin), abs(tend))`, and states that the endpoints and the step are
  converted to `W = promote_type(T, Float64)` and every expression, the tolerance included, is
  evaluated in `W`. Before, the text referred to "the tolerance of `T`" with no `T` on the page,
  and wrote `eps` without its argument. The `W` statement matters for `Float16`: read in `T`, the
  formula rounds the tolerance up and would accept a step count that the code, evaluating in
  `Float64`, does not return. Documentation only; no code or behaviour changes.
- **A time step that points away from `tend` throws instead of returning a negative count.**
  `ntimesteps(tbegin, tend, Δt)` and `TimeSeries(tbegin, tend, Δt)` with floating-point times now
  throw `ArgumentError("time step $Δt does not point from $tbegin to $tend")` when the sign of
  `Δt` is opposite to that of `tend - tbegin`. Before, `ntimesteps` returned a negative count
  (0 to 1 in steps of -0.3 gave -4; in steps of -2.0 it gave -1), and `TimeSeries` either failed
  with `ArgumentError: length cannot be negative, got -3` or, where the step was longer than the
  span, returned an empty series. An empty finite span (`tbegin == tend`) still has 0 steps,
  whatever the sign of `Δt`. Counts for a step that points from `tbegin` to `tend` do not change,
  and integer and rational times are unchanged (they keep `tbegin:Δt:tend`). Code that relied on
  the negative count or the empty series for a wrong-sign step now gets the error.
- **`ntimesteps` shares the counting rule of `ntime(::EquationProblem)`.** The floating-point
  method no longer carries its own copy of the rule; it calls
  `GeometricEquations.ntimesteps((tbegin, tend), Δt)`, which GeometricEquations declares public
  in 0.21.9. A solution's time grid and its problem's step count follow one rule by construction,
  not by two copies kept in step. The two copies agreed on all 48,000 spans of a sweep with
  matching signs (steps λ/k, k = 1:200, spans mλ, m = 1:10, three start times, forward and
  backward, `Float16`, `Float32`, `Float64` and `BigFloat`), so no count changes.
- **Compat: `GeometricEquations = "0.21.9"`** (from 0.21.8), the first release with
  `ntimesteps` public. Needed by the item above; the lower bound excludes 0.21.8.

## [0.7.2]

### New Features

- **`ntimesteps` is public.** `ntimesteps(tbegin, tend, Δt)`, the rule by which
  `TimeSeries(tbegin, tend, Δt)` counts its steps (see 0.7.1), is declared `public`. It is not
  exported. A downstream package that counts the steps of a run can now use the same rule as the
  solution's time grid, through `GeometricSolutions.ntimesteps` or an explicit
  `using GeometricSolutions: ntimesteps`, without relying on an internal name:
  `ntimesteps(tbegin, tend, Δt) == ntime(TimeSeries(tbegin, tend, Δt))` for floating-point times.
  No behaviour changes.

## [0.7.1]

### Bug Fixes

- **`TimeSeries(tbegin, tend, Δt)` no longer drops the last step.** The grid was the float range
  `tbegin:Δt:tend`, which loses the final step where `(tend - tbegin)/Δt` rounds just below an
  integer. A span of 5λ in steps of λ/21, with λ = 2π/k0 and k0 = 2π·100e9/2.99792458e10, has the
  quotient 104.99999999999999: the grid held 104 steps of 105 and ended at 1.4847 instead of
  1.4990. In a sweep of steps λ/k, k = 1:200, over spans mλ, m = 1:10, 183 of 2000 `Float64`
  spans and 92 of 2000 `Float32` spans lost the last step.
  `GeometricSolution(problem)` and `EnsembleSolution(problem)` build their grids through this
  constructor, so an integrator that steps `ntime(solution)`, such as `integrate` in
  GeometricIntegratorsBase, took one step too few on such spans.

  The number of steps is now `round((tend - tbegin)/Δt)` when `tbegin + n·Δt` lies within 8 ulp
  (`8·eps·max(|tbegin|, |tend|)`) of `tend`, and `floor` otherwise, in the internal function
  `ntimesteps`. The endpoints and the step are converted to `promote_type(T, Float64)` before the
  quotient and the end-point residual are computed, so that `tend - tbegin` does not round in a
  narrow time type (in `Float16`, the span 0.5 to 1025 in steps of 0.5 gave 2048 steps instead of
  2049); the tolerance stays that of the time type `T`, and the grid elements keep `T`. A span
  that is a whole number of steps always holds all of them; a span that is not still ends at the
  last step before `tend`, as before. The rule applies to floating-point times only: integer and
  rational times keep the exact range `tbegin:Δt:tend`, so an `Int8` series keeps its element
  type and integer endpoints near `typemax` do not wrap. A zero `Δt` throws
  `ArgumentError("time step cannot be zero")` for every time type, and so does
  `TimeSeries(n, Δt)`, which delegates to `TimeSeries(zero(Δt), n * Δt, Δt)`. No API change.
- **The `GeometricEquations` floor is 0.21.8** (`[compat] GeometricEquations = "0.21.8"`, from
  0.21.5). From 0.21.8, `ntime(::EquationProblem)` counts with the same rule, so the step count
  of a problem is the number of steps of its solution's grid. Before, it rounded up and took one
  step too many on some of the same spans.

## [0.7.0]

### Breaking Changes

- **The time series of an `EnsembleSolution` has a concrete type.** The field `t` was declared
  `TimeSeries{tType}`, which leaves the other parameters of `TimeSeries` open, so every access
  to `sol.t` was inferred as an abstract type. `EnsembleSolution` takes a fifth type parameter,
  `tsType <: TimeSeries{tType}`, appended after `probType`, and `t::tsType`. A signature or an
  `isa` test that names the first four parameters or fewer, such as
  `EnsembleSolution{T, T1, Vector{ST}}`, matches as before. Only code that takes
  `EnsembleSolution{dType, tType, sType, probType}` for a concrete type, for example as a field
  type or in a `typeof` comparison, sees a change: that spelling is now a `UnionAll`.

### Changes

- **The `OffsetArrays` floor is 1.14** (`[compat] OffsetArrays = "1.14"`, from `"1"`).
  `OffsetArrays` 1.13 and earlier redefine `Base.fill(::Any, ::Tuple{Vararg{Union{Integer,
  AbstractUnitRange}}})`, and Julia 1.12 does not permit method overwriting during
  precompilation, so `OffsetArrays` and with it this package do not precompile at those versions.
- **The test environment declares `[compat] Aqua = "0.8.14"`.** Without an entry, a resolve at
  the lower bounds takes Aqua 0.1.0, whose `test_all` has no `ambiguities` keyword. Aqua 0.8.14 is
  the first release whose piracy check runs on Julia 1.12: earlier releases read the `mt` field of
  `Core.TypeName`, which Julia 1.12 removes.

## [0.6.8]

### Changes

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  No source file changes, and no workaround for the older floor existed to delete: the package
  has no version-conditional code.

## [0.6.7]

### Bug Fixes

- **`SolutionODE`, `SolutionDAE`, `SolutionSDE`, `SolutionPODE`, `SolutionPDAE` and
  `SolutionPSDE` match the solutions they name.** Each alias passed five type parameters to
  `GeometricSolution`, which has seven, so the problem-type bound fell on the `NamedTuple` slot of
  the data series and no solution matched any alias: `GeometricSolution(prob) isa SolutionPODE`
  was `false` for a `PODEProblem` or an `LODEProblem`. Each alias now has the seven parameters
  of `GeometricSolution`, with its bounds and the bound on the problem type, so each alias is a
  subtype of `GeometricSolution` and a method on an alias is more specific than one on
  `GeometricSolution`. A caller that branches on these
  aliases, such as `plot_energy_error` in GeometricProblems, now takes the partitioned branch
  for a partitioned solution
  ([JuliaGNI/NonlinearIntegrators.jl#117](https://github.com/JuliaGNI/NonlinearIntegrators.jl/issues/117)).

### Changes

- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.
- `test/solutions.jl` moved to `test/integration/solutions.jl`, and `test/hdf5.jl` to
  `test/integration/hdf5.jl`. The test convention keeps a test file at the top level of `test/`
  only where it mirrors `src/<name>.jl`, and there is no `src/solutions.jl` or `src/hdf5.jl`.
  `solutions.jl` tests `src/geometric_solution.jl` and `src/ensemble_solution.jl`, whose deepest
  common directory is `src/` itself. `hdf5.jl` tests the package extension
  `ext/GeometricSolutionsHDF5Ext.jl`, which has no mirror under `src/`.

## [0.6.6]

### New Features

- An `HDF5` package extension, `GeometricSolutionsHDF5Ext`, stores an `EnsembleSolution`.
  `GeometricBase.h5save(h5, sol; path)` writes it, and
  `GeometricBase.h5load(EnsembleSolution, h5, problem; path)` reads it back. A state variable `q`
  is one dataset of size `(size(q)..., nstore + 1, nsamples)`, where column `n + 1` holds time
  index `n`. Each parameter is a dataset under `parameters/`, of size `(size(p)..., nsamples)`.
  HDF5 cannot hold the equation, so the read takes the `EnsembleProblem` and rebuilds the
  solution from it, which gives every `DataSeries` its 0-based axis. The read throws an
  `ArgumentError` when the file does not belong to that problem: a different member count, time
  step, time span, stored-step count, set of state variables, initial condition, or any member's
  parameters.

  The two functions are GeometricBase's generics, and this package does not export them.
  `ReducedComplexityModeling` exports its own `h5save` and `h5load`, so an export here would make
  both names an `UndefVarError` for a caller that loads the two packages. GeometricBase 0.14.12
  is the first version with the generics.

### Changes

- The `[compat]` floors are raised to `GeometricBase = "0.15.0"`, `GeometricEquations = "0.21.5"`
  and `julia = "1.11"`, because GeometricBase 0.15 declares its stubs public and requires Julia
  1.11. Julia 1.10 users keep 0.6.5. The floor raise changes no source file.

### Tests

- A new `test/quality/explicit_imports.jl` runs ExplicitImports in the `core` group.
- The test suite follows the shared layout. The test dependencies are in `test/Project.toml`,
  and `Project.toml` has no `[extras]` or `[targets]`. `runtests.jl` runs the files through
  `@safetestset` in the `core` group. Each test file is named after the source file it tests:
  `dataseries.jl`, `timeseries.jl`, `diagnostics.jl`, `solutions.jl` for `GeometricSolution` and
  `EnsembleSolution`, and `hdf5.jl` for the HDF5 extension. The files that draw random numbers
  set a fixed seed.
- A new `test/quality/aqua.jl` runs Aqua. Its ambiguity check is marked broken with issue #33:
  two ambiguities between `==` on `TimeSeries` and GeometricBase's `==` on `AbstractVariable`.
  `Project.toml` gets the bound `Test = "1"`, which Aqua's compat check needs.
- The link to issue #33 is on the same line as the `broken = true` mark in
  `test/quality/aqua.jl`, as the shared `test-layout.jl --check` requires for every broken mark.
- `test/Project.toml` no longer has `[compat]` entries for `GeometricBase`, `GeometricEquations`,
  `HDF5`, `LinearAlgebra`, `OffsetArrays` and `Test`. These are dependencies of the root
  `Project.toml`, so the root's bounds apply to them in the test environment too, and a second
  bound can only duplicate or narrow the root's. The shared `test-layout.jl --check` reports such
  an entry.
- An unused binding goes out of `test/dataseries.jl`.
