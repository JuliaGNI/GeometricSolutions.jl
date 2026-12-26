using GeometricBase
using GeometricEquations
using GeometricEquations.Tests
using GeometricSolutions
using HDF5
using Test

using GeometricBase: datatype, h5load, h5save
using GeometricSolutions: ReturnCode

const counts = (:naccept, :nnonliniter, :nnonlinconvfail, :nmaxiters, :nstalled,
    :nlinesearchfail, :nsingular, :nnonfinite, :nresidual)

v2(v, t, q, params) = nothing
u3(u, t, q, λ, params) = nothing
ϕ2(ϕ, t, q, params) = nothing
pv(v, t, q, p, params) = nothing
pu(u, t, q, p, λ, params) = nothing
B2(B, t, q, params) = nothing
pB(B, t, q, p, params) = nothing

struct _ShadowingProblem <: GeometricProblem{Nothing, Float64, Float64} end
GeometricBase.datatype(::_ShadowingProblem) = Float64
GeometricBase.timetype(::_ShadowingProblem) = Float64
GeometricBase.timespan(::_ShadowingProblem) = (0.0, 1.0)
GeometricBase.timestep(::_ShadowingProblem) = 0.5
GeometricBase.periodicity(::_ShadowingProblem) = NamedTuple()
function GeometricBase.initialstate(::_ShadowingProblem)
    State(0.0, (retcode = StateVariable([1.0]), stats = StateVariable([2.0])))
end

@testset "$(rpad("A new solution has the default return code and zero stats",80))" begin
    for (T, x₀) in ((Float64, [1.0]), (Float32, Float32[1.0]))
        prob = Tests.ExponentialGrowth.odeproblem(x₀; tbegin = zero(T), tend = one(T),
            Δt = T(0.1))
        @test datatype(prob) == T

        for sol in (GeometricSolution(prob), GeometricSolution(prob, 2))
            @test sol.retcode === ReturnCode.Default
            @test sol.stats isa IntegrationStats{T}
            @test typeof(sol).parameters[end] == T
            for c in counts
                @test getfield(sol.stats, c) === 0
            end
            @test sol.stats.maxfnorm === zero(T)
        end
    end
end

@testset "$(rpad("IntegrationStats",80))" begin
    @test fieldnames(IntegrationStats) == (counts..., :maxfnorm)
    for T in (Float32, Float64)
        @test all(c -> fieldtype(IntegrationStats{T}, c) == Int, counts)
        @test fieldtype(IntegrationStats{T}, :maxfnorm) == T
        @test IntegrationStats{T}() ==
              IntegrationStats{T}(0, 0, 0, 0, 0, 0, 0, 0, 0, zero(T))
    end
    @test isbitstype(IntegrationStats{Float64})
    @test isbitstype(IntegrationStats{Float32})
end

@testset "$(rpad("successful_retcode",80))" begin
    @test Set(Symbol.(instances(ReturnCode.T))) ==
          Set([:Default, :Success, :MaxIters, :Stalled, :InternalLineSearchFailed,
        :InternalLinearSolveFailed, :Unstable])
    @test successful_retcode(ReturnCode.Success)
    for r in instances(ReturnCode.T)
        r === ReturnCode.Success && continue
        @test !successful_retcode(r)
    end
end

@testset "$(rpad("The return code and the stats round-trip",80))" begin
    prob = Tests.ExponentialGrowth.odeproblem()
    sol = GeometricSolution(prob)

    sol.retcode = ReturnCode.Unstable
    @test sol.retcode === ReturnCode.Unstable
    @test getfield(sol, :retcode) === ReturnCode.Unstable

    s = IntegrationStats{Float64}(1, 2, 3, 4, 5, 6, 7, 8, 9, 0.5)
    sol.stats = s
    @test sol.stats === s
    @test sol.stats.nresidual == 9
    @test sol.stats.maxfnorm == 0.5

    # The field has the solution's precision, so stats of another precision do not fit.
    noconvert = r"^MethodError: Cannot `convert` an object of type\s+(GeometricSolutions\.)?IntegrationStats\{Float32\} to an object of type\s+(GeometricSolutions\.)?IntegrationStats\{Float64\}"
    @test_throws noconvert sol.stats = IntegrationStats{Float32}()
end

@testset "$(rpad("ReturnCode is public, not exported",80))" begin
    @test Base.ispublic(GeometricSolutions, :ReturnCode)
    @test !Base.isexported(GeometricSolutions, :ReturnCode)
    @test Base.isexported(GeometricSolutions, :successful_retcode)
    @test Base.isexported(GeometricSolutions, :IntegrationStats)
end

@testset "$(rpad("Constructors and aliases",80))" begin
    tspan = (0.0, 1.0)
    Δt = 0.1
    ode = Tests.ExponentialGrowth.odeproblem()
    dae = DAEProblem(v2, u3, ϕ2, tspan, Δt, [1.0, 1.0], [0.0])
    sde = SDEProblem(v2, B2, WienerProcess(1), tspan, Δt, [1.0, 1.0])
    pode = PODEProblem(pv, pv, tspan, Δt, [1.0], [1.0])
    pdae = PDAEProblem(pv, pv, pu, pu, pv, tspan, Δt, [1.0], [1.0], [0.0])
    psde = PSDEProblem(pv, pv, pB, pB, WienerProcess(1), tspan, Δt, [1.0], [1.0])

    aliases = (
        SolutionODE, SolutionDAE, SolutionSDE, SolutionPODE, SolutionPDAE, SolutionPSDE)
    problems = (ode, dae, sde, pode, pdae, psde)

    kind(::GeometricSolution) = 0
    kind(::SolutionODE) = 1
    kind(::SolutionDAE) = 2
    kind(::SolutionSDE) = 3
    kind(::SolutionPODE) = 4
    kind(::SolutionPDAE) = 5
    kind(::SolutionPSDE) = 6

    for (i, (A, prob)) in enumerate(zip(aliases, problems))
        ts = TimeSeries(initialtime(prob), finaltime(prob), timestep(prob))
        sols = (GeometricSolution(prob), GeometricSolution(prob, 2),
            GeometricSolution(ts, prob), GeometricSolution(ts, prob, 2))
        for sol in sols
            @test sol isa A
            @test sol.retcode === ReturnCode.Default
            @test sol.stats === IntegrationStats{Float64}()
            # The alias takes every parameter of `GeometricSolution`, the precision of the stats
            # included.
            @test A{typeof(sol).parameters...} === typeof(sol)
            # A method on the alias is more specific than one on `GeometricSolution`.
            @test kind(sol) == i
        end
    end
end

@testset "$(rpad("Ensemble members carry their own return code and stats",80))" begin
    ens = EnsembleSolution(Tests.ExponentialGrowth.odeensemble())
    @test !hasfield(typeof(ens), :retcode)
    @test all(s -> s.retcode === ReturnCode.Default, ens)
    @test all(s -> s.stats === IntegrationStats{Float64}(), ens)

    ens[1].retcode = ReturnCode.MaxIters
    @test ens[1].retcode === ReturnCode.MaxIters
    @test ens[2].retcode === ReturnCode.Default
end

@testset "$(rpad("HDF5 neither stores nor restores the return code and the stats",80))" begin
    problem = Tests.ExponentialGrowth.odeensemble()
    sol = EnsembleSolution(problem)
    for s in sol
        s.retcode = ReturnCode.Success
        s.stats = IntegrationStats{Float64}(1, 2, 3, 4, 5, 6, 7, 8, 9, 0.5)
    end

    file = tempname() * ".h5"
    h5open(io -> h5save(io, sol), file, "w")
    h5open(file, "r") do io
        @test !haskey(io, "retcode")
        @test !haskey(io, "stats")
    end
    sol2 = h5open(io -> h5load(EnsembleSolution, io, problem), file, "r")

    @test all(s -> s.retcode === ReturnCode.Default, sol2)
    @test all(s -> s.stats === IntegrationStats{Float64}(), sol2)
end

@testset "$(rpad("Shadowing of retcode and stats fields",80))" begin
    sol = GeometricSolution(_ShadowingProblem())

    @test hasproperty(sol, :retcode)
    @test hasproperty(sol, :stats)
    @test sol.retcode isa DataSeries
    @test sol.stats isa DataSeries
    @test sol.retcode[0] == [1.0]
    @test sol.stats[0] == [2.0]

    @test getfield(sol, :retcode) === ReturnCode.Default
    @test getfield(sol, :stats) === IntegrationStats{Float64}()

    # `setfield!` updates the solution fields while `getproperty` returns the series.
    setfield!(sol, :retcode, ReturnCode.Success)
    s = IntegrationStats{Float64}(1, 0, 0, 0, 0, 0, 0, 0, 0, 0.25)
    setfield!(sol, :stats, s)
    @test getfield(sol, :retcode) === ReturnCode.Success
    @test getfield(sol, :stats) === s
    @test sol.retcode isa DataSeries
    @test sol.stats isa DataSeries
end
