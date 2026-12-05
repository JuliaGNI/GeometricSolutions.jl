"""
`ReturnCode`: the outcome of a run, stored in the field `retcode` of a
[`GeometricSolution`](@ref GeometricSolutions.GeometricSolution)

The values of the enum `ReturnCode.T` carry the names of SciML's return codes:

* `ReturnCode.Default`: the solution has not been integrated
* `ReturnCode.Success`: the run ended without a failure
* `ReturnCode.MaxIters`: a nonlinear solve reached its iteration limit
* `ReturnCode.Stalled`: a nonlinear solve stopped making progress
* `ReturnCode.InternalLineSearchFailed`: the line search of a nonlinear solve failed
* `ReturnCode.InternalLinearSolveFailed`: a linear solve met a singular system
* `ReturnCode.Unstable`: the solution or a residual became non-finite

`ReturnCode` is public and not exported; write `GeometricSolutions.ReturnCode` or import it.
[`successful_retcode`](@ref GeometricSolutions.successful_retcode) tells whether a code means
success.
"""
module ReturnCode

@enum T Default Success MaxIters Stalled InternalLineSearchFailed InternalLinearSolveFailed Unstable

end

"""
    successful_retcode(retcode::ReturnCode.T)

Return `true` for `ReturnCode.Success` and `false` for every other return code, `Default`
included.
"""
successful_retcode(retcode::ReturnCode.T) = retcode === ReturnCode.Success

"""
`IntegrationStats{R}`: the counters of one run of an integrator, stored in the field `stats`
of a [`GeometricSolution`](@ref)

`R` is the real type of the solution's data, `real(datatype(problem))`. A new solution holds
`IntegrationStats{R}()`.

### Fields

* `naccept`: steps taken
* `nnonliniter`: iterations of the nonlinear solver
* `nnonlinconvfail`: nonlinear solves that did not succeed
* `nmaxiters`: nonlinear solves that reached their iteration limit
* `nstalled`: nonlinear solves that stalled
* `nlinesearchfail`: nonlinear solves whose line search failed
* `nsingular`: nonlinear solves that met a singular linear system
* `nnonfinite`: nonlinear solves that met a non-finite value
* `nresidual`: evaluations of the residual
* `maxfnorm`: the largest residual norm that a nonlinear solve returned

### Constructors

```julia
IntegrationStats{R}()
IntegrationStats{R}(naccept, nnonliniter, nnonlinconvfail, nmaxiters, nstalled,
    nlinesearchfail, nsingular, nnonfinite, nresidual, maxfnorm)
```

The first sets every count to 0 and `maxfnorm` to `zero(R)`.
"""
struct IntegrationStats{R <: Real}
    naccept::Int
    nnonliniter::Int
    nnonlinconvfail::Int
    nmaxiters::Int
    nstalled::Int
    nlinesearchfail::Int
    nsingular::Int
    nnonfinite::Int
    nresidual::Int
    maxfnorm::R
end

function IntegrationStats{R}() where {R <: Real}
    IntegrationStats{R}(0, 0, 0, 0, 0, 0, 0, 0, 0, zero(R))
end
