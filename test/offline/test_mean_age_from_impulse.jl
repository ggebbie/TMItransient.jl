# Offline test (not part of runtests.jl): the impulse response needed here takes
# several minutes. Compares TMItransient.mean_age_from_impulse with TMI.meanage.
#
# Run from the package root with the test environment:
#   julia --project=. test/offline/test_mean_age_from_impulse.jl
using Test, Statistics
using TMI, TMItransient

TMIversion = "modern_90x45x33_GH10_GH12"
A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = true)
wet = γ.wet

# reference: ideal/mean age from the equilibrium inversion
a_tmi = TMI.meanage(TMIversion, Alu, γ)
interior = wet .& γ.interior
println("TMI.meanage: global mean ", mean(a_tmi), " yr, max ", maximum(a_tmi.tracer[wet]))

# transient: log-spaced capture times that run well past the mean age
tmax = 5000.0
τ_capture = 10 .^ range(-2, log10(tmax); length = 100)
println("computing mean age at ", length(τ_capture), " times up to ", tmax, " yr ...")
t_run = @elapsed a_mean = TMItransient.mean_age_from_impulse(TMIversion, τ_capture)
println("took ", round(t_run / 60, digits = 1), " min")

# compare at interior points, with a floor on the denominator so young water
# does not dominate the relative error (as in the older mean-age test)
atol = 10.0
function report(name, a)
    ok = interior .& .!isnan.(a.tracer)
    x, y = a.tracer[ok], a_tmi.tracer[ok]
    err = 100 .* abs.(x .- y) ./ max.(abs.(y), atol)
    println(name, ": median |error| ", round(median(err), digits = 2), " %, 95th percentile ",
        round(quantile(err, 0.95), digits = 2), " %, max ", round(maximum(err), digits = 2),
        " %, mean over compared points ", round(mean(x), digits = 1), " yr (TMI ", round(mean(y), digits = 1), " yr)")
    return err
end
err = report("mean age from impulse", a_mean)

@testset "mean age from impulse response vs TMI.meanage" begin
    # thresholds set from the first full run of an earlier version (median ≈ 0.1 %, 95th ≈ 0.5 %)
    @test median(err) < 1     # percent
    @test quantile(err, 0.95) < 3
    # the surface and mixed layer are at steady state from t = 0: mean age zero
    surf = wet .& .!γ.interior
    @test all(a_mean.tracer[surf] .== 0.0)
end
