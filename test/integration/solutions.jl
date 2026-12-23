using GeometricEquations
using GeometricEquations.Tests
using GeometricSolutions
using Test

using GeometricBase: eachsample
using GeometricSolutions: arrays

include("../helpers/allocations.jl")

const nstep = 10

@testset "$(rpad("Geometric Solution",80))" begin
    prob = Tests.ExponentialGrowth.odeproblem()
    sol1 = GeometricSolution(prob)
    sol2 = GeometricSolution(prob, nstep)

    @test sol1.timeser == sol2.timeser
    @test sol1.dataser != sol2.dataser

    @test sol1.t == sol1[:t]
    @test sol1.q == sol1[:q]

    @test step(sol1) == sol1.step == 1
    @test ntime(sol1) == ntime(sol1.timeser)
    @test nstore(sol1) == sol1.nstore == ntime(sol1.timeser) == length(sol1.t) - 1
    @test timesteps(sol1) == collect(initialtime(prob):timestep(prob):finaltime(prob))

    @test step(sol2) == sol2.step == 10
    @test ntime(sol2) == ntime(sol2.timeser)
    @test nstore(sol2) == sol2.nstore == div(ntime(sol2), nstep) == length(sol2.t) - 1
    @test timesteps(sol2) == collect(initialtime(prob):timestep(prob):finaltime(prob))

    @test sol1[0].t == initialstate(prob).t
    @test sol1[0].q == initialstate(prob).q

    @test sol1[1].t == initialstate(prob).t + timestep(prob)
    @test sol2[1].t == initialstate(prob).t + timestep(prob) * nstep

    t = timesteps(sol1)
    s = initialstate(prob)
    for i in eachtimestep(t)
        q̄ = copy(s.q)
        Tests.ExponentialGrowth.solution(s.q, t[i], q̄, t[i - 1], parameters(prob))
        copy!(sol1, s, i)
        copy!(sol2, s, i)
    end

    @test sol1.q[ntime(t)] ==
          sol2.q[div(ntime(t), nstep)] ==
          sol1.q[end] ==
          sol2.q[end]

    sol = GeometricSolution(prob)
    for n in eachtimestep(sol)
        Tests.ExponentialGrowth.solution(
            sol[n].q, sol[n].t, sol[0].q, sol[0].t, parameters(prob))
    end

    @test relative_maximum_error(sol, sol).q == 0

    @test arrays(sol).q == hcat(map(q -> vec(q), sol.q)...)
end

@testset "$(rpad("Solution of a span of whole steps",80))" begin
    # 5λ in steps of λ/21, with λ the wavelength of a 100 GHz wave in centimetres: the quotient
    # (tend - tbegin)/Δt is 104.99999999999999, and a float range `tbegin:Δt:tend` holds 104 steps.
    λ = 2π / (2π * 100e9 / 2.99792458e10)
    prob = Tests.ExponentialGrowth.odeproblem(; tbegin = 0.0, tend = 5λ, Δt = λ / 21)
    sol = GeometricSolution(prob)
    @test ntime(sol) == 105
    @test isapprox(timesteps(sol)[end], 5λ; rtol = 8eps())

    ens = Tests.ExponentialGrowth.odeensemble(; tbegin = 0.0, tend = 5λ, Δt = λ / 21)
    esol = EnsembleSolution(ens)
    @test ntime(esol) == 105
    @test all(s -> ntime(s) == 105, esol)
end

@testset "$(rpad("Time of the stored states",80))" begin
    odeproblem(n) = Tests.ExponentialGrowth.odeproblem(; tbegin = 0.0, tend = n * 0.1, Δt = 0.1)

    for step in (1, nstep)
        sol = GeometricSolution(odeproblem(100), step)
        @test all(n -> sol[n].t == sol.t[n] == timesteps(sol)[n * step], eachindex(sol.t))
    end

    # A stored state of this problem takes 448 bytes, and a loop over the states that dispatches at
    # run time adds about 256 bytes per state. The bound is halfway between; the lower bound is the
    # positive control, because a state cannot be stored without an allocation.
    bytes = min_allocated(GeometricSolution, odeproblem(1100)) -
            min_allocated(GeometricSolution, odeproblem(100))
    @test 0 < bytes / 1000 < 576
end

@testset "$(rpad("Solution inference",80))" begin
    infers(f, args...) = isconcretetype(only(Base.return_types(f, map(typeof, args))))

    ode = Tests.ExponentialGrowth.odeproblem()
    pode = PODEProblem((v, t, q, p, params) -> (v[1] = p[1]),
        (f, t, q, p, params) -> (f[1] = -q[1]), (0.0, 1.0), 0.1, [1.0], [0.0])

    for prob in (ode, pode)
        # The constructor adds no uninferred step of its own: its type is inferred exactly when the
        # type of `initialstate` is, which depends on the version of GeometricBase.
        @test infers(GeometricSolution, prob) == infers(initialstate, prob)
        @test infers(GeometricSolution, prob, 2) == infers(initialstate, prob)

        # The type does not depend on the number of steps.
        @test typeof(GeometricSolution(prob)) == typeof(GeometricSolution(prob, 5))
        @test typeof(GeometricSolution(TimeSeries(3, 0.1), prob)) ==
              typeof(GeometricSolution(TimeSeries(7, 0.1), prob))

        states = [initialstate(prob) for _ in 1:3]
        data = @inferred GeometricSolutions._dataseries(states)
        @test keys(data) == keys(states[1])
        @test all(k -> all(i -> data[k][i - 1] === parent(states[i][k]), 1:3), keys(data))
    end

    # The components of the periodicity follow the solution: a missing one is null, others drop.
    period = @inferred GeometricSolutions._periodicity((t = 1, q = 2), (p = 3, q = 4))
    @test period === (t = NullPeriodicity(), q = 4)
end

@testset "$(rpad("Stored initial state",80))" begin
    prob = Tests.ExponentialGrowth.odeproblem()
    q₀ = copy(parent(initialstate(prob).q))
    sol = GeometricSolution(prob)

    @test sol[0].q == q₀
    @test all(n -> all(iszero, sol[n].q), 1:nstore(sol))

    # The values of a state share no array with the problem, nor with those of another state.
    sol[0].q .= 7
    @test initialstate(prob).q == q₀
    @test all(iszero, sol[1].q)
    @test sol.q[0] === parent(sol[0].q)
end

@testset "$(rpad("Solution type aliases",80))" begin
    ode = Tests.ExponentialGrowth.odeproblem()
    pode = PODEProblem((v, t, q, p, params) -> (v[1] = p[1]),
        (f, t, q, p, params) -> (f[1] = -q[1]), (0.0, 1.0), 0.1, [1.0], [0.0])

    # Each alias constrains the problem slot of `GeometricSolution`.
    @test GeometricSolution(ode) isa SolutionODE
    @test GeometricSolution(pode) isa SolutionPODE
    @test !(GeometricSolution(ode) isa SolutionPODE)
    @test !(GeometricSolution(pode) isa SolutionODE)
    @test !(GeometricSolution(pode) isa
            Union{SolutionDAE, SolutionPDAE, SolutionSDE, SolutionPSDE})

    # Each alias is a subtype, so a method on it is more specific than one on `GeometricSolution`.
    @test all(A -> A <: GeometricSolution,
        (SolutionODE, SolutionDAE, SolutionSDE, SolutionPODE, SolutionPDAE, SolutionPSDE))
end

@testset "$(rpad("Ensemble Solution",80))" begin
    probs = Tests.ExponentialGrowth.odeensemble()

    esol1 = EnsembleSolution(probs)
    esol2 = EnsembleSolution(probs, nstep)

    @test esol1.t == esol2.t

    @test ntime(esol1) == ntime(esol1.t)
    @test timesteps(esol1) == collect(initialtime(probs):timestep(probs):finaltime(probs))

    @test ntime(esol2) == ntime(esol2.t)
    @test timesteps(esol2) == collect(initialtime(probs):timestep(probs):finaltime(probs))

    @test esol1[1] == solution(esol1, 1)
    @test esol1[begin] == solution(esol1, 1)
    @test esol1[:] == solution(esol1, :)

    sols = (solution(esol1, 1), solution(esol1, 2), solution(esol1, 3))

    for sol in esol1
        @test sol ∈ sols
    end

    sols = EnsembleSolution(probs)
    for (sol, prob) in zip(sols.s, probs)
        for n in eachtimestep(sol)
            Tests.ExponentialGrowth.solution(
                sol[n].q, sol[n].t, sol[0].q, sol[0].t, parameters(prob))
        end
    end

    @test relative_maximum_error(sols, sols).q == 0

    @test arrays(sols).q == hcat((arrays(sols[n]).q for n in eachsample(sols))...)
end
