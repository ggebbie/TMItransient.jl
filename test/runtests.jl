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

    @testset "impulse_response" begin
        # scalar: analytic step response D = 1 - exp(-t) has impulse response exp(-t)
        τ = collect(0.0:0.01:5.0)
        τ_mid, G = impulse_response(τ, 1 .- exp.(-τ))
        @test length(G) == length(τ) - 1
        @test τ_mid ≈ (τ[1:end-1] .+ τ[2:end]) ./ 2
        @test maximum(abs.(G .- exp.(-τ_mid))) < 1e-4
        # vector-valued steps (one vector per time)
        Dv = [[1 - exp(-t), 2 * (1 - exp(-t))] for t in τ]
        _, Gv = impulse_response(τ, Dv)
        @test Gv[10] ≈ [G[10], 2 * G[10]]
        # interpolating method
        τ_out = collect(0.0:0.1:4.0)
        τ_out_mid, G_out = impulse_response(τ, 1 .- exp.(-τ), τ_out)
        @test length(G_out) == length(τ_out) - 1
        @test maximum(abs.(G_out .- exp.(-τ_out_mid))) < 0.03   # 0.1-year averaging of exp(-t)

        # EvolvingField: include 0.0 so the first interval is kept
        τ_capture = [0.0, 0.1, 0.2, 0.5, 1.0]
        D = step_response(TMIversion, τ_capture)
        G = impulse_response(D)
        @test G isa EvolvingField
        @test length(G) == length(D) - 1
        @test G.times ≈ [0.05, 0.15, 0.35, 0.75]
        @test G.name == :impulse_response && G.γ === D.γ
        @test endswith(G.units, "yr⁻¹") && occursin(D.longname, G.longname)

        wet = D.γ.wet
        Δτ = diff(D.times)
        Gm = reduce(hcat, [G.tracer[k][wet] for k in eachindex(G.times)])
        Dm = reduce(hcat, [D.tracer[k][wet] for k in eachindex(D.times)])
        tol = 1e-6
        # telescoping: sum of G*Δτ is the total change in D
        @test maximum(abs.(Gm * Δτ .- (Dm[:, end] .- Dm[:, 1]))) < tol
        # a step response is monotonic, so the impulse response is non-negative
        @test all(Gm .≥ -tol)
        # land stays NaN
        @test all(isnan, G.tracer[1][.!wet])

        # linearity: mean of the impulse-response field = impulse response of the mean
        times, gmean = step_response(c -> mean(c), TMIversion, τ_capture)
        τ_mid, Gmean = impulse_response(times, gmean)
        @test τ_mid ≈ G.times
        @test Gmean ≈ [mean(Field(G, k)) for k in eachindex(G.times)]


        # same arguments as step_response: impulse_response(TMIversion, τ_capture)
        @test_throws ArgumentError impulse_response(TMIversion, [0.0, 1.0, 2.0])   # zero not allowed
        @test_throws ArgumentError impulse_response(TMIversion, [-1.0, 1.0])
        @test_throws ArgumentError impulse_response(TMIversion, Float64[])
        τ_c = [0.1, 0.2, 0.5, 1.0]
        τ, edges = TMItransient.impulse_edges(vcat(τ_c, 0.2))   # unsorted/duplicate safe
        @test τ == τ_c
        @test edges ≈ [0.0, 0.15, 0.35, 0.75, 1.25]
        Gc = impulse_response(TMIversion, τ_c)
        @test Gc isa EvolvingField && Gc.times == τ_c && length(Gc) == length(τ_c)
        # equals differencing the step response at the cell edges
        Gref = impulse_response(step_response(TMIversion, edges))
        @test all(Gc.tracer[k][D.γ.wet] ≈ Gref.tracer[k][D.γ.wet] for k in 1:length(τ_c))
        @test all(all(≥(-1e-6), Gc.tracer[k][D.γ.wet]) for k in 1:length(τ_c))
        # diagnostic version
        tg, gmean_c = impulse_response(c -> mean(c), TMIversion, τ_c)
        @test tg == τ_c
        @test gmean_c ≈ [mean(Field(Gc, k)) for k in 1:length(τ_c)]

        @test_throws ArgumentError impulse_response(D[1:1])
    end

    @testset "observer (vector-valued diagnostics)" begin
        import Random
        Random.seed!(1)
        γ = config(TMIversion, compute_lu = false)[3]
        locs = [TMI.wetlocation(γ) for _ in 1:3]
        τ_c = [0.1, 0.2, 0.5, 1.0]

        # vector output at each time: one value per location
        times, y = step_response(observer(locs), TMIversion, τ_c)
        @test times == τ_c
        @test length(y) == length(τ_c) && all(length(v) == length(locs) for v in y)
        @test all(all(-1e-6 .≤ v .≤ 1 + 1e-6) for v in y)
        # step response at a point is non-decreasing
        @test all(all(y[k+1] .- y[k] .≥ -1e-6) for k in 1:length(y)-1)

        # agrees with observing the saved EvolvingField (copy: TMI.observe edits NaN in place)
        D = step_response(TMIversion, τ_c)
        y2 = [TMI.observe(TMI.Field(copy(D.tracer[k]), D.γ, D.name, D.longname, D.units), locs, D.γ)
              for k in eachindex(D.times)]
        @test y ≈ y2

        # impulse response with vector output: one value per location, at τ_capture
        tg, g = impulse_response(observer(locs), TMIversion, τ_c)
        @test tg == τ_c
        @test length(g) == length(τ_c) && all(length(v) == length(locs) for v in g)
        @test all(all(≥(-1e-6), v) for v in g)
    end

end

