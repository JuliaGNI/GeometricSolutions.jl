# Known issues

Defects found in review and not fixed in the change that found them.

### K2 · `Project.toml` declares `version = "0.6.4"` while the newest tag is `v0.6.5`.

- **location:** `Project.toml`
- **evidence:** Noticed
  2026-08-31 while seeding this file; the cause has not been established and nothing was
  changed. Resolve before the next release, since the close-out commit sets `version` by hand
  and would otherwise re-use a burnt number.
- **kind:** not verified
- **found:** 2026-08-31

### K3 · A single `GeometricSolution` has no HDF5 methods.

- **location:** —
- **evidence:** Only `EnsembleSolution` has them.
- **kind:** defect
- **found:** 2026-09-22

### K1 · No test in `test/dataseries.jl` catches two mutants of `src/dataseries.jl`.

- **location:** `src/dataseries.jl:55`, `src/dataseries.jl:90`
- **evidence:** two mutants survive `test/dataseries.jl`.
  - `GeometricBase.reset!(ds::DataSeries) = ds[begin] = ds[end]` changed to
    `ds[begin] = ds[begin]` survives every test file: no test calls `reset!`.
  - `err / maximum(abs, ref)` changed to `err / minimum(abs, ref)` in the pointwise relative
    error survives `test/dataseries.jl`. `test/diagnostics.jl:176` and `:183` catch it.

  Reproducer, with the mutation applied by hand to `src/dataseries.jl`:
  `julia --project=. -e 'using TestEnv; TestEnv.activate(); include("test/dataseries.jl")'`
  passes. Fix: add assertions for `reset!` and for the pointwise relative maximum error to
  `test/dataseries.jl`.
- **kind:** missing test
- **found:** 2026-09-26

### K4 · No test checks that a solution component named `retcode` or `stats` shadows the field.

- **location:** `src/geometric_solution.jl` `function Base.getproperty(`
- **evidence:** `getproperty` returns a component of the data series before a field, so
  `sol.retcode` and `sol.stats` give such a component and `getfield` reaches the field. No test
  builds such a solution: `ODEProblem` with the initial conditions `(stats = [1.0],)` or
  `(retcode = [1.0],)` raises `FieldError: type NamedTuple has no field q` in GeometricEquations.
- **kind:** missing test
- **found:** 2026-12-05, the decided edge "a component named `retcode` or `stats`" of the spec

### K5 · The bound on the bytes per stored state fails with GeometricBase 0.15.0, the lower `[compat]` bound.

- **location:** `test/integration/solutions.jl` `@test 0 < bytes / 1000 < 576`
- **evidence:** with GeometricBase 0.15.0 on Julia 1.13.5, a stored state of the ODE problem of the
  test takes 1376 bytes; with 0.15.7 it takes 448. The Downgrade workflow runs this combination.
- **kind:** defect
- **found:** 2026-12-23
