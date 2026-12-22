using Revise
using Test
using TMItransient
using TMI 
using Statistics
#using Statistics
# using ExponentialUtilities
# using LinearAlgebra

@testset "TMItransient.jl" begin
    TMIversion = "modern_90x45x33_GH10_GH12"
    #TMIversion = "modern_90x45x33_unpub12"

    @testset "step_response" begin
        τ_capture= collect(0.01:0.01:0.05)
        D_global = step_response(TMIversion, τ_capture);
        D_natl = step_response(TMIversion, τ_capture, region=:NATL)

        tol = 1e-6   # expv has no per-step error control, allow small numerical noise
        wet = D_global.γ.wet
        G = reduce(hcat, [D_global.tracer[k][wet] for k in eachindex(D_global.times)]) # n × T
        N = reduce(hcat, [D_natl.tracer[k][wet]   for k in eachindex(D_natl.times)])

        # times are saved correctly
        @test D_global.times == Float64.(τ_capture)
        @test D_natl.times == Float64.(τ_capture)

        # D elements are bounded by 0 and 1 (land is excluded by using wet points)
        @test !any(isnan, G) && !any(isnan, N)
        @test all(-tol .≤ G .≤ 1 + tol)
        @test all(-tol .≤ N .≤ 1 + tol)

        # time series at every wet point is monotonically increasing
        @test all(diff(G, dims = 2) .≥ -tol)
        @test all(diff(N, dims = 2) .≥ -tol)

        # D_global is everywhere larger or equal to D_natl
        @test all(G .- N .≥ -tol)

        # diagnostic version: only func(field) is saved at the capture times
        times, gsum = step_response(TMIversion, τ_capture) do c
            sum(c.tracer[c.γ.wet])
        end
        @test times == D_global.times
        @test length(gsum) == length(τ_capture)
        @test gsum ≈ [sum(D_global.tracer[k][wet]) for k in eachindex(D_global.times)]

        # EvolvingField convenience methods
        @testset "EvolvingField methods" begin
            @test length(D_global) == length(τ_capture)
            fld = Field(D_global, 2)
            @test fld isa TMI.Field
            @test fld.tracer === D_global.tracer[2]
            @test fld.γ === D_global.γ && fld.name == D_global.name && fld.units == D_global.units
            @test D_global[end].tracer === D_global.tracer[end]
            @test length(collect(D_global)) == length(D_global.times)
            sub = D_global[2:3]
            @test sub isa EvolvingField && sub.times == D_global.times[2:3]
            @test_throws BoundsError Field(D_global, length(D_global) + 1)

            str = sprint(show, MIME("text/plain"), D_global)
            @test occursin("start time=$(first(D_global.times))", str)
            @test occursin("to final time=$(last(D_global.times))", str)
        end

        # volume-weighted global mean using TMI's Statistics.mean(::Field) extension
        @testset "volume-weighted global mean" begin
            times, gmean = step_response(c -> mean(c), TMIversion, τ_capture)
            @test times == D_global.times
            @test gmean ≈ [mean(Field(D_global, k)) for k in eachindex(D_global.times)]
            @test all(0 .≤ gmean .≤ 1)
            @test all(diff(gmean) .≥ 0)
        end

        # check that global sum of D is increasing through time.
        # should monotonically increase
        D_global_sum = [sum(D_global.tracer[t][D_global.γ.wet])
                       for t in eachindex(D_global.times)]
        D_natl_sum = [sum(D_natl.tracer[t][D_natl.γ.wet])
                       for t in eachindex(D_natl.times)]
        @test sum(diff(D_global_sum) .≥ 0) == length(D_global.times) - 1
        @test sum(diff(D_natl_sum) .≥ 0) == length(D_natl.times) - 1
    end

end

