using GeometricBase
using GeometricSolutions
using OffsetArrays
using Random
using Test

Random.seed!(1)

dt = Float64
nt = 10

@testset "$(rpad("Dataseries with scalar data",80))" begin
    ds = DataSeries(rand(dt), nt)
    @test typeof(ds) <: DataSeries{dt, dt}
    @test typeof(ds) <: ScalarDataSeries{dt}
    @test typeof(ds) <: AbstractVector{dt}
    @test ds == DataSeries(ds)
    @test ds == DataSeries(parent(ds))
    @test ds == DataSeries(parent(parent(ds)))
    @test firstindex(ds) == 0
    @test firstindex(ds, 1) == firstindex(ds.d, 1)
    @test firstindex(ds, 2) == 1
    @test lastindex(ds) == nt
    @test lastindex(ds, 1) == lastindex(ds.d, 1)
    @test lastindex(ds, 2) == 1
    @test strides(ds) == (1,)
    @test stride(ds, 1) == 1
    @test axes(ds) == (0:nt,)
    @test axes(ds, 1) == 0:nt
    @test axes(ds, 2) == 1:1
    @test size(ds.d) == (nt + 1,)
    @test size(ds.d) == size(ds)
    @test size(ds.d, 1) == nt + 1
    @test ndims(ds) == 1
    @test eltype(ds) == dt
    @test parent(ds) == ds.d
    @test typeof(parent(ds)) <: OffsetArray
    @test ntime(ds) == nt

    @test eachindex(ds) == 0:nt
    @test eachindex(IndexLinear(), ds) == 0:nt
    @test eachindex(IndexCartesian(), ds) == CartesianIndices((0:nt,))

    for i in 0:nt
        ds[i] = i
    end

    @test parent(ds)[0] == ds[0] == parent(ds)[begin] == ds[begin]
    @test parent(ds)[nt] == ds[nt] == parent(ds)[end] == ds[end]
    @test parent(ds.d) == collect(0:nt)
    @test ds[:] == parent(ds)[:]

    @test parent(ds) == OffsetVector([i for i in 0:nt], 0:nt)

    d = [x for x in ds]
    @test d == parent(ds)
    @test Array(ds) == parent(parent(ds))'

    d = rand(nt + 1)
    ds = DataSeries(d)
    @test parent(parent(ds)) == d

    @test parent(zero(ds)) == zero(parent(ds))

    @test relative_maximum_error(DataSeries(d), ds) == 0

    ds_reset = DataSeries([1.0, 2.0, 5.0])
    @test ds_reset[begin] != ds_reset[end]
    GeometricBase.reset!(ds_reset)
    @test ds_reset[begin] == 5.0
    @test ds_reset[begin] == ds_reset[end]
    @test ds_reset[1] == 2.0

    ref_s = DataSeries([0.0, 2.0, -4.0])
    sol_s = DataSeries([0.0, 2.25, -5.0])
    @test isapprox(relative_maximum_error(sol_s, ref_s), 0.25; rtol = 8 * eps(dt))
end

@testset "$(rpad("Dataseries with vector-valued data",80))" begin
    nd = 2
    at = Vector{dt}

    ds = DataSeries(rand(dt, nd), nt)
    @test typeof(ds) <: DataSeries{dt, at}
    @test typeof(ds) <: AbstractVector{at}
    @test ds == DataSeries(ds)
    @test ds == DataSeries(parent(ds))
    @test ds == DataSeries(parent(parent(ds)))
    @test firstindex(ds) == 0
    @test firstindex(ds, 1) == firstindex(ds.d, 1)
    @test firstindex(ds, 2) == 1
    @test lastindex(ds) == nt
    @test lastindex(ds, 1) == lastindex(ds.d, 1)
    @test lastindex(ds, 2) == 1
    @test strides(ds) == (1,)
    @test stride(ds, 1) == 1
    @test axes(ds) == (0:nt,)
    @test axes(ds, 1) == 0:nt
    @test axes(ds, 2) == 1:1
    @test size(ds.d) == (nt + 1,)
    @test size(ds.d) == size(ds)
    @test size(ds.d, 1) == nt + 1
    @test ndims(ds) == 1
    @test eltype(ds) == dt
    @test arrtype(ds) == at
    @test parent(ds) == ds.d
    @test typeof(parent(ds)) <: OffsetArray
    @test ntime(ds) == nt

    @test eachindex(ds) == 0:nt
    @test eachindex(IndexLinear(), ds) == 0:nt
    @test eachindex(IndexCartesian(), ds) == CartesianIndices((0:nt,))

    for i in 0:nt
        ds[i] = [i, i^2]
    end

    @test ds[1][1] == ds[1, 1]
    @test ds[1][2] == ds[1, 2]

    @test parent(ds)[0] == ds[0] == parent(ds)[begin] == ds[begin]
    @test parent(ds)[nt] == ds[nt] == parent(ds)[end] == ds[end]
    @test ds[:] == parent(ds)[:]

    @test parent(ds) == OffsetVector([Vector{dt}([i, i^2]) for i in 0:nt], 0:nt)

    d = [x for x in ds]
    @test d == parent(ds)

    d = rand(nt + 1)
    ds = DataSeries(d)
    @test parent(parent(ds)) == d

    @test parent(zero(ds)) == zero(parent(ds))

    @test relative_maximum_error(DataSeries(d), ds) == 0

    ds_reset = DataSeries([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    @test ds_reset[begin] != ds_reset[end]
    GeometricBase.reset!(ds_reset)
    @test ds_reset[begin] == [5.0, 6.0]
    @test ds_reset[begin] == ds_reset[end]
    @test ds_reset[begin] !== ds_reset[end]
    @test ds_reset[1] == [3.0, 4.0]

    # Reference points have distinct minimum and maximum magnitudes so normalizing by
    # `maximum(abs, ref)` differs from `minimum(abs, ref)` (0.25 vs 1.0).
    ref_vec = DataSeries([[0.0, 0.0], [1.0, 4.0], [2.0, -8.0]])
    sol_vec = DataSeries([[0.0, 0.0], [1.5, 4.0], [2.0, -10.0]])
    @test isapprox(relative_maximum_error(sol_vec, ref_vec), 0.25; rtol = 8 * eps(dt))
end
