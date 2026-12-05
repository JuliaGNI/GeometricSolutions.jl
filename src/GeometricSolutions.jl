module GeometricSolutions

using GeometricBase
using GeometricEquations
using LinearAlgebra: norm
using Test

using OffsetArrays: OffsetArray, OffsetVector

import GeometricBase: AbstractSolution
import GeometricBase: initialstate, initialtime, finaltime, timespan
import GeometricBase: eachtimestep, timestep, timesteps, variables

export AbstractSolution
export arrtype, nstore, ntime
export initialtime, finaltime, timespan
export eachtimestep, timestep, timesteps
export maximum_error, relative_maximum_error, relative_norm_error
export states, solutions

include("utils.jl")

include("dataseries.jl")

export DataSeries, ScalarDataSeries

include("timeseries.jl")

export TimeSeries
public ntimesteps

include("retcode.jl")

export IntegrationStats, successful_retcode
public ReturnCode

include("geometric_solution.jl")

export GeometricSolution

include("ensemble_solution.jl")

export EnsembleSolution, solution

include("diagnostics.jl")

export compute_invariant, compute_invariant_error, compute_momentum_error, compute_one_form
export compute_difference, compute_error_drift, compute_relative_error

# Each alias repeats the bounds of `GeometricSolution`, so that it is a subtype of
# `GeometricSolution` and a method on the alias is more specific than one on `GeometricSolution`.
const SolutionODE{dType, tType, tsType <: TimeSeries{tType}, dsType <: NamedTuple,
    stType <: OffsetVector, probType <: Union{ODEProblem, SODEProblem, SubstepProblem},
    perType, rType <: Real} = GeometricSolution{
    dType, tType, tsType, dsType, stType, probType, perType, rType}
const SolutionDAE{dType, tType, tsType <: TimeSeries{tType}, dsType <: NamedTuple,
    stType <: OffsetVector, probType <: DAEProblem,
    perType, rType <: Real} = GeometricSolution{
    dType, tType, tsType, dsType, stType, probType, perType, rType}
const SolutionSDE{dType, tType, tsType <: TimeSeries{tType}, dsType <: NamedTuple,
    stType <: OffsetVector, probType <: SDEProblem,
    perType, rType <: Real} = GeometricSolution{
    dType, tType, tsType, dsType, stType, probType, perType, rType}
const SolutionPODE{dType, tType, tsType <: TimeSeries{tType}, dsType <: NamedTuple,
    stType <: OffsetVector,
    probType <: Union{PODEProblem, HODEProblem, IODEProblem, LODEProblem},
    perType, rType <: Real} = GeometricSolution{
    dType, tType, tsType, dsType, stType, probType, perType, rType}
const SolutionPDAE{dType, tType, tsType <: TimeSeries{tType}, dsType <: NamedTuple,
    stType <: OffsetVector,
    probType <: Union{PDAEProblem, HDAEProblem, IDAEProblem, LDAEProblem},
    perType, rType <: Real} = GeometricSolution{
    dType, tType, tsType, dsType, stType, probType, perType, rType}
const SolutionPSDE{dType, tType, tsType <: TimeSeries{tType}, dsType <: NamedTuple,
    stType <: OffsetVector, probType <: PSDEProblem,
    perType, rType <: Real} = GeometricSolution{
    dType, tType, tsType, dsType, stType, probType, perType, rType}

export SolutionODE, SolutionDAE, SolutionSDE
export SolutionPODE, SolutionPDAE, SolutionPSDE

end
