# Re-make vintage maps from Jenkins et al. 2024 Nature Geoscience
# plot the maps to figure for visual inspection
# code adapted from github.com/ggebbie/NobleGasRelic

#=
Calculate vintage percentages as seen in planviews and Pacific sections
=# 
using Revise
using NobleGasRelic
using DrWatson
using Unitful

#= define the vintages

This information is used in multiple scripts
=#
const TMIversion = "TMI_4x4x33" # relax if run with other versions

# related to units
ENV["UNITFUL_FANCY_EXPONENTS"] = true
const yr = u"yr"
const m = u"m"
const mbar = u"mbar"

const t_today = 2022yr # calendar year, goal: reproduce Jenkins, do not update

# each interval is 500 years
define_vintages(t_today) =  OrderedDict(:MOD => (1800yr, t_today),
                :LIA => (1300yr,1800yr),
                :MCA => (800yr,1300yr),
                :DACP => (300yr,800yr),
                #:DACP2 => (550,650),
                 :RWP => (-200yr,300yr),
                 :preRWP => ((-Inf)yr,-200yr))

vintages_longnames() = Dict(:MOD => "Modern Warming",
                :LIA => "Little Ice Age",
                :MCA => "Medieval Climate Anomaly",
                :DACP => "Dark Ages Cold Period",
                #:DACP2 => "Dark Ages Cold Period (strict)",
                :RWP => "Roman Warm Period",
                :preRWP => "Pre-Roman Warm Period")

function vintages_longnameslabel(longname,tinterval)

    # add dates to longname
    longnamelabel = Dict{Symbol,String}()
    for (kk,vv) in longname
        longnamelabel[kk] = longname[kk]*" "*string(tinterval[kk])*" CE"
    end

    return longnamelabel
end

function vintages_calculate(params)
        
    @unpack vintage, tinterval, longnamelabel = params 

    
    # this function caches the relevant matfile
    Δ,τ = read_stepresponse()

    println("Size of age distribution ",size(Δ))
    println("Size of age axis ",size(τ))
    println("Time interval of interest ",first(tinterval[vintage])," ",last(tinterval[vintage]))

    # units not tested upstream
    g = vintagedistribution(ustrip(first(tinterval[vintage])),ustrip(last(tinterval[vintage])),Δ,τ,interp="linear")

    # save Grid if not already existing: only needed for NetCDF files, not jld2
    #~isfile(datadir("Grid.jld2")) && jldsave(datadir("Grid.jld2");g.γ)
     
    # get the meta-data correct on the output.
    gvintage = Field(g.tracer,g.γ,vintage,longnamelabel[vintage],"seawater mass fraction []")
    # save g to file if it hasn't been done before.
    #if isapprox(depth,2000) # kludge to not write twice
    println("writing vintage ",vintage," ",longnamelabel[vintage])
    !isdir(DrWatson.datadir()) && mkdir(DrWatson.datadir())
            writefield(DrWatson.datadir("vintages_TMI_4x4_2012.nc"),gvintage)

    # write in Julia native format also
    fname = DrWatson.datadir(string(vintage)*"_TMI_4x4_2012.jld2")
    jldsave(fname;gvintage)

end

function vintages_planview(params)

    @unpack vintage, depth, tinterval, longnamelabel = params

    # read vintages here
    fname = DrWatson.datadir(string(vintage)*"_TMI_4x4_2012.jld2")
    g = load(fname)["gvintage"]
    
    froot = plotsdir(savename("TMI_4x4_2012",params,"png",accesses=["vintage","depth"]))
    println(froot)

    tlabel = "Vintage: "* longnamelabel[vintage] * ", depth="*string(depth)*"m"
    println(tlabel)
    #fname = "vintage_"*string(v)*"_"*string(depth)*"m.png"

    lims = vcat(collect(0:5:50),100)
    # Plan view plots
    plotfname = plotsdir("vintage.png")

    #GGplot.planviewplotcartopy(100g, depth, lims, titlelabel=tlabel)
    GGplot.planviewplotcartopy(100g, depth, lims, titlelabel=tlabel,fname=plotfname,cenlon=-160.0) 
    mv(plotsdir("vintage.png"),plotsdir(froot),force=true)

end

# each interval is 500 years
tinterval = define_vintages(t_today)

longname = vintages_longnames()

# add dates to longname
longnamelabel = vintages_longnameslabel(longname,tinterval)

vintage = collect(keys(tinterval))

depth = collect(2000:500:4000)m

# if NetCDF file doesn't exist, use this as a proxy that calculations haven't been done.
# in reality, only jld2 files are actually needed
!isfile(datadir("vintages_TMI_4x4_2012.nc")) && include(scriptsdir("vintages_calculate.jl"))

# planviews
params = @strdict vintage depth tinterval longnamelabel
dicts = dict_list(params)

map(vintages_planview,dicts)
