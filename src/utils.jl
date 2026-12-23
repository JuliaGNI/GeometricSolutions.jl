
# _periodicity(::AT, periodicity::AT) where {AT <: AbstractArray} = periodicity
# _periodicity(q::AbstractArray, ::NullPeriodicity) = zero(q)

# The periodicity of each component of `s`, with `NullPeriodicity()` where `periodicity` has none.
function _periodicity(s::NamedTuple, periodicity::NamedTuple)
    NamedTuple{keys(s)}(merge(map(_ -> NullPeriodicity(), s), periodicity))
end
