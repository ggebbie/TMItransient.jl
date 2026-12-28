using Revise
using Test
using TMItransient
using TMI 
using Statistics
using OrdinaryDiffEqBDF   # loads the TMItransientODE extension (alg = :qndf)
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

    @testset "age statistics" begin
        # core routine on an analytic step response D = xss (1 - exp(-t/τ)): t_p = -τ log(1 - p)
        τ_e = [0.5, 2.0, 10.0]
        xss = [1.0, 0.5, 0.8]
        times = vcat(0.0, exp.(range(log(0.01), log(100.0); length = 4000)))
        X = [xss[i] * (1 - exp(-t / τ_e[i])) for i in 1:3, t in times]
        for p in (0.1, 0.5, 0.9)
            @test TMItransient.arrival_time(times, X, xss, p) ≈ -τ_e .* log(1 - p)  rtol = 1e-3
        end
        # NaN conventions: tiny steady state, never reached, surface point already at steady state
        Xc = vcat(X, reshape(fill(0.3, length(times)), 1, :), reshape(0.3 .* (1 .- exp.(-times ./ 1e4)), 1, :),
                  reshape(fill(1e-9, length(times)), 1, :))
        xc = vcat(xss, 0.3, 0.3, 1e-9)
        tc = TMItransient.arrival_time(times, Xc, xc, 0.5)
        @test tc[4] == 0.0          # at steady state from t = 0
        @test isnan(tc[5])          # not reached within the record
        @test isnan(tc[6])          # steady state below xmin
        @test_throws ArgumentError TMItransient.arrival_time(times, X, xss, 1.5)

        # TMI step response: t10 ≤ t50 ≤ t90, surface at 0, interpolation brackets the target
        τ_a = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
        stats = age_statistics(TMIversion, τ_a)
        @test keys(stats) == (:t10, :t50, :t90)
        @test stats.t10 isa TMI.Field && stats.t10.name == :t10 && stats.t10.units == "yr"
        wet = stats.t10.γ.wet
        t10, t50, t90 = (stats[k].tracer[wet] for k in (:t10, :t50, :t90))
        @test count(==(0.0), t10) > 0                      # surface points are at steady state at t = 0
        @test count(x -> x > 0, filter(!isnan, t10)) > 0   # interior points have arrival times
        both = .!isnan.(t10) .& .!isnan.(t50)
        @test all(t10[both] .≤ t50[both])
        both = .!isnan.(t50) .& .!isnan.(t90)
        @test all(t50[both] .≤ t90[both])
        @test all(isnan, stats.t10.tracer[.!wet])          # land stays NaN
        # D at the interpolated time is the target (check the bracket from the saved response)
        D = step_response(TMIversion, vcat(0.0, τ_a))
        xs = TMI.watermassdistribution(TMIversion, TMI.config(TMIversion)[2], :GLOBAL, D.γ)
        Xd = reduce(hcat, [D.tracer[k][wet] for k in eachindex(D.times)])
        xv = xs.tracer[wet]
        # bracket: D(t_before) ≤ 0.5 xss ≤ D(t_after) at sampled points
        idx = findall(x -> !isnan(x) && x > 0, t50)
        for i in idx[1:min(end, 50)]
            ka = findfirst(≥(t50[i] - 1e-12), D.times)          # first sample at or after the crossing
            @test Xd[i, ka] ≥ 0.5 * xv[i] - 1e-6
            @test Xd[i, ka-1] ≤ 0.5 * xv[i] + 1e-6
        end
    end

    @testset "mean_age_from_impulse" begin
        # exponential transit-time distribution with mean λ: D = 1 - exp(-t/λ), G = exp(-t/λ)/λ
        λ = 50.0
        τ_m = 10 .^ range(-2, log10(5000.0); length = 200)
        τs, edges = TMItransient.impulse_edges(τ_m)
        Gm = diff(1 .- exp.(-edges ./ λ)) ./ diff(edges)
        @test TMItransient.mean_age_from_impulse(τ_m, Gm, 1.0) ≈ λ rtol = 1e-2
        # xf normalizes: total weight 0.4 (a regional source) gives the same mean age
        @test TMItransient.mean_age_from_impulse(τ_m, 0.4 .* Gm, 0.4) ≈ λ rtol = 1e-2

        # truncated record: the missing water is assumed to arrive at the end of the record,
        # a lower bound, so the result is below the truth but above the uncorrected sum
        keep = τ_m .≤ 100
        τt, et = TMItransient.impulse_edges(τ_m[keep])
        Gt = diff(1 .- exp.(-et ./ λ)) ./ diff(et)
        m1 = sum(diff(et) .* ((et[1:end-1] .+ et[2:end]) ./ 2) .* Gt)
        a_cor = TMItransient.mean_age_from_impulse(τt, Gt, 1.0)
        @test m1 < a_cor ≤ λ
        @test a_cor ≈ m1 + exp(-last(et) / λ) * last(et)  rtol = 1e-2

        # surface-like point: all water arrived at t = 0 (D0 = xf), no impulse response afterwards
        @test TMItransient.mean_age_from_impulse(τt, zero.(Gt), 1.0; D0 = 1.0) == 0.0
        # vector-valued G, and input checks
        Gvec = [[g, 2g] for g in Gm]
        @test TMItransient.mean_age_from_impulse(τ_m, Gvec, [1.0, 2.0]) ≈ [λ, λ] rtol = 1e-2
        @test_throws DimensionMismatch TMItransient.mean_age_from_impulse(τ_m, Gm[1:end-1], 1.0)
        @test_throws ArgumentError TMItransient.mean_age_from_impulse(reverse(τ_m), reverse(Gm), 1.0)

        # EvolvingField method on synthetic impulse responses; one point is a "surface" point
        γ = config(TMIversion, compute_lu = false)[3]
        τ_f = 10 .^ range(-1, log10(2000.0); length = 40)
        _, ef = TMItransient.impulse_edges(τ_f)
        gcell = diff(1 .- exp.(-ef ./ λ)) ./ diff(ef)
        wet = γ.wet
        iwet = findall(wet)
        tracers = map(gcell) do g
            a = fill(NaN, size(wet)); a[wet] .= g; a[iwet[1]] = 0.0; a
        end
        G = EvolvingField(tracers, γ, τ_f, :impulse_response, "synthetic", "yr⁻¹")
        xfld = TMI.Field(ifelse.(wet, 1.0, NaN), γ, :xf, "steady state", "none")
        D0a  = ifelse.(wet, 0.0, NaN); D0a[iwet[1]] = 1.0
        D0fld = TMI.Field(D0a, γ, :D0, "initial", "none")
        m_cor = TMItransient.mean_age_from_impulse(G, xfld; D0 = D0fld)
        @test m_cor isa TMI.Field && m_cor.name == :mean_age && m_cor.units == "yr"
        @test m_cor.tracer[iwet[2]] ≈ TMItransient.mean_age_from_impulse(τ_f, gcell, 1.0)
        @test m_cor.tracer[iwet[1]] == 0.0                       # surface point has age zero
        @test all(isnan, m_cor.tracer[.!wet])                    # land stays NaN
        # no water from the source region (xf below xmin) gives NaN
        xlow = TMI.Field(ifelse.(wet, 1.0, NaN), γ, :xf, "steady state", "none"); xlow.tracer[iwet[3]] = 1e-9
        @test isnan(TMItransient.mean_age_from_impulse(G, xlow).tracer[iwet[3]])
    end

    @testset "vintage_distribution" begin
        tmodern = 2025
        # input checks happen before the expensive calculation
        @test_throws ArgumentError vintage_distribution(TMIversion, 2020, 2015; tmodern = tmodern)  # t₀ ≥ tf
        @test_throws ArgumentError vintage_distribution(TMIversion, 2020, 2030; tmodern = tmodern)  # after tmodern

        # one step response, saved at lags 0, 0.4, 0.5, 0.6 and 1 year, shared by the checks below
        D = step_response(TMIversion, [0.0, 0.4, 0.5, 0.6, 1.0])
        wet = D.γ.wet
        D0, D04, D05, D06, D1 = (D.tracer[k][wet] for k in 1:5)

        # a vintage is the difference of the step response at the two lags
        g = vintage_distribution(D, 2024, 2024.5; tmodern = tmodern)     # lags 0.5 and 1
        @test g isa TMI.Field && g.name == :vintage
        @test g.tracer[wet] ≈ D1 .- D05
        @test all(-1e-6 .≤ g.tracer[wet] .≤ 1 + 1e-6)
        @test all(isnan, g.tracer[.!wet])
        # the one-call version (runs its own step response with only two lags captured) agrees
        g_one = vintage_distribution(TMIversion, 2024, 2024.5; tmodern = tmodern)
        @test g_one.tracer[wet] ≈ g.tracer[wet]

        # interpolation between saved times is linear: lag 0.45 is halfway between 0.4 and 0.5
        gi = vintage_distribution(D, 2024, 2024.55; tmodern = tmodern)
        @test gi.tracer[wet] ≈ D1 .- (D04 .+ D05) ./ 2
        @test_throws ArgumentError vintage_distribution(D, 2000, 2020; tmodern = tmodern)  # lag 25 not saved

        # the vintages partition the water: [-Inf, 2024] + [2024, 2024.5] + [2024.5, 2025] = xf - D(0),
        # where D(0) = xf at the surface and mixed layer (already at steady state at t = 0) and 0 elsewhere
        g_old = vintage_distribution(TMIversion, -Inf, 2024; tmodern = tmodern)
        g_new = vintage_distribution(D, 2024.5, 2025; tmodern = tmodern)  # lags 0 and 0.5
        @test g_new.tracer[wet] ≈ D05 .- D0
        @test all(-1e-6 .≤ g_old.tracer[wet] .≤ 1 + 1e-6)
        total = g_old.tracer[wet] .+ g.tracer[wet] .+ g_new.tracer[wet]
        @test total ≈ 1 .- D0  atol = 1e-5          # xf = 1 for the global region
        @test any(D0 .== 0) && any(D0 .== 1)         # both interior and surface points are exercised
        @test_throws ArgumentError vintage_distribution(D, -Inf, 2024; tmodern = tmodern)  # needs xf
    end


    @testset "alg = :qndf (OrdinaryDiffEq extension)" begin
        @test Base.get_extension(TMItransient, :TMItransientODE) !== nothing

        τ_capture = [0.0, 0.1, 0.5, 1.0]
        D_exp  = step_response(TMIversion, τ_capture; region = :NATL)
        D_qndf = step_response(TMIversion, τ_capture; region = :NATL, alg = :qndf)

        @test D_qndf.times == D_exp.times
        wet = D_exp.γ.wet
        for k in eachindex(τ_capture)
            a = D_exp.tracer[k][wet]
            b = D_qndf.tracer[k][wet]
            # solvers agree to within the QNDF tolerance
            @test maximum(abs.(a .- b)) < 1e-3 * max(1.0, maximum(a))
        end

        # diagnostic variant
        t, g_exp  = step_response(c -> mean(c.tracer[c.γ.wet]), TMIversion, τ_capture; region = :NATL)
        t, g_qndf = step_response(c -> mean(c.tracer[c.γ.wet]), TMIversion, τ_capture; region = :NATL, alg = :qndf)
        @test g_qndf ≈ g_exp rtol = 1e-3 atol = 1e-6

        # unknown algorithms give an informative error
        @test_throws ErrorException step_response(TMIversion, τ_capture; alg = :not_an_alg)
    end
end

