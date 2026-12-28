# Visual test of vintage planviews.
# Re-make the vintage maps from Jenkins et al. 2024 (Nature Geoscience) with
# TMItransient.vintage_distribution and plot them for comparison with the original figures.
# Code adapted from github.com/ggebbie/NobleGasRelic.
#
# Run from this directory:
#   julia --project=. vintage_visual_test.jl
#
# Output: plots/*.png (this script) next to plots_NobleGasRelic/*.png (original figures,
# only available at depth = 3500 m). For the 4x4 version the file names match the originals, so
# the two can be compared side by side. The 2x2 version uses the prefix TMI_2x2_GH11_GH12.

using TMI
using TMItransient
using GeoPythonPlot   # loads the TMI plotting extension (planviewplot)
using OrdinaryDiffEqBDF  # loads the TMItransient extension that provides alg = :qndf
using DrWatson        # savename, dict_list

# choose one TMI version (the file names of the plots follow the choice, so both can share plots/)
const TMIversion = "modern_90x45x33_GH10_GH12"   # 4x4 degree grid, GH10 + GH12 (as TMI_4x4_2012)
#const TMIversion = "modern_180x90x33_GH11_GH12"   # 2x2 degree grid, GH11 + GH12
const plotprefix = TMIversion == "modern_90x45x33_GH10_GH12" ? "TMI_4x4_2012" : "TMI_2x2_GH11_GH12"
# choose the time-stepping algorithm of step_response (plots go to plots/ or plots_qndf/)
const alg = :exp      # matrix exponential (expv)
#const alg = :qndf    # QNDF stiff solver, from the OrdinaryDiffEqBDF extension

const t_today = 2022                             # calendar year, goal: reproduce Jenkins, do not update

# vintages: calendar years (CE) between which the water left the surface; each interval is 500 years
vintages = [
    :MOD    => (1800, t_today),
    :LIA    => (1300, 1800),
    :MCA    => (800, 1300),
    :DACP   => (300, 800),
    :RWP    => (-200, 300),
    :preRWP => (-Inf, -200),
]

longname = Dict(
    :MOD    => "Modern Warming",
    :LIA    => "Little Ice Age",
    :MCA    => "Medieval Climate Anomaly",
    :DACP   => "Dark Ages Cold Period",
    :RWP    => "Roman Warm Period",
    :preRWP => "Pre-Roman Warm Period",
)

# label such as "Little Ice Age (1300, 1800) CE"
longnamelabel = Dict(v => longname[v] * " " * string(t) * " CE" for (v, t) in vintages)

depths = 2000:500:4000            # m
lims = vcat(collect(0:5:50), 100) # contour levels of percent of water in the vintage

plotdir = joinpath(@__DIR__, alg == :exp ? "plots" : "plots_" * string(alg))
mkpath(plotdir)

# --- calculation: one step response gives every vintage -----------------------------
# the lag of a calendar year t is t_today - t, so the lags needed are the interval edges
edges = sort(unique(t_today .- [t for (_, (t0, tf)) in vintages for t in (t0, tf) if isfinite(t)]))
println("Step response at lags (yr) ", edges, " with alg = ", alg)
t_step = @elapsed D = step_response(TMIversion, edges; region = :GLOBAL, alg = alg)
println("step_response took ", round(t_step, digits = 1), " s (alg = ", alg, ", ", TMIversion,
        "; includes compilation on the first call)")

# steady state, needed for the oldest vintage (t0 = -Inf)
A, Alu, γ, TMIfile, L, B = TMI.config(TMIversion; compute_lu = true)
xf = TMI.watermassdistribution(TMIversion, Alu, :GLOBAL, γ)

g = Dict{Symbol,TMI.Field}()
for (v, (t0, tf)) in vintages
    g[v] = vintage_distribution(D, t0, tf; tmodern = t_today, xf = xf)
end

# --- numeric checks -----------------------------------------------------------------
wet = γ.wet
total = sum(g[v].tracer for (v, _) in vintages)
frac_min = minimum(minimum(filter(!isnan, g[v].tracer[wet])) for (v, _) in vintages)
frac_max = maximum(maximum(filter(!isnan, g[v].tracer[wet])) for (v, _) in vintages)
println("fractions range from ", frac_min, " to ", frac_max)

# the vintages partition the water: they sum to the steady state minus the field at lag 0
# (1 in the interior, 0 at the surface and mixed layer, which are at steady state from t = 0)
println("max |sum of vintages - (xf - D(0))| = ", maximum(abs.((total .- (xf.tracer .- D.tracer[1]))[wet])))

# --- planviews ----------------------------------------------------------------------
params = Dict("vintage" => first.(vintages), "depth" => collect(depths))
for d in dict_list(params)
    v = d["vintage"]
    depth = d["depth"]
    fname = joinpath(plotdir, savename(plotprefix, d, "png"; accesses = ["vintage", "depth"]))
    tlabel = "Vintage: " * longnamelabel[v] * ", depth=" * string(depth) * "m"
    println(fname)
    percent = TMI.Field(100 .* g[v].tracer, g[v].γ, v, longnamelabel[v], "[%]")   # colorbar label
    GeoPythonPlot.planviewplot(percent, depth, lims; titlelabel = tlabel, fname = fname, cenlon = -160.0)

    # With the current matplotlib/cartopy the axes title set inside planviewplot is not drawn
    # in the saved PNG, so add the title to the (still open) figure and save again.
    fig = GeoPythonPlot.gcf()
    fig.suptitle(tlabel, fontsize = 10)
    fig.savefig(fname)
end
