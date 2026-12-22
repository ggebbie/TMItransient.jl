
"""
    function vintagedistribution(t₀,tf,Δ,τ,tmodern=2022,interp="linear")

    percentage of water in the modern ocean
    from a vintage defined by the calendar year interval
    t₀ [cal yr CE] => tf [cal yr CE]

# Arguments
- `t₀`: Starting calendar year of vintage, e.g., 1450 CE
- `tf`: final calendar year of vintage, e.g., 1850 CE
- `Δ::Vector{Field}`: Step function response
- `τ = Vector{Float64}`: time lags associated with step response
- `tmodern=2022`: modern calendar year
- `interp=linear`: or can be "spline"
# Output
- `g::Field`: 3D distribution of vintage contribution

# Warning
- should be a way to make Δ argument more general (more types)
"""
function vintage_distribution(TMIversion::String,
    t₀,
    tf;
    τ=vcat(0:0.01:1.0,1.01:0.1:10,11:4000),
    τdirichlet=0.05,
    τmixedlayer=0.1,
    tmodern=2025,
    alg=:exponential)

    Ltot = circulation_matrix_with_surface_forcing(TMIversion,
        τmixedlayer,
        τdirichlet)

    # need to handle time stamps here?
    return globalmean_stepresponse(Ltot, τ, γ)
end

function vintage_distribution(t₀, tf, Δ, τ; tmodern=2025, interp="linear")

    τ₀ = tmodern - t₀ # transfer starting cal year to equivalent lag
    τf = tmodern - tf # end year

    # get interpolation object
    if interp == "linear"
        itp = linear_interpolation(τ, Δ)
    elseif interp == "spline"
        println("warning: not implemented yet for type Field")
        itp = interpolate(τ, Δ, FritschCarlsonMonotonicInterpolation())
    end
    
    if isinf(t₀)
        # we know that CDF(τ=Inf) = 1.
        # return g = ones(Δ[1].γ) - interp_linear(τf)
        return g = ones(Δ[1].γ) - itp(τf)
    else
        #return g = interp_linear(τ₀) - interp_linear(τf)
        # println("mean last delta ", mean(last(Δ)))
        # println("mean first delta ", mean(first(Δ)))
        
        # println("end ", mean(itp(τf)))
        # println("begin ", mean(itp(τ₀)))
        # println("end ", mean(itp(τf)))
        # println("begin ", τ₀)
        # println(τ)
        # println("end ", τf)
        return g = itp(τ₀) - itp(τf)
    end
end

# default to vintages defined by GLOBAL sea surface
function vintage_distribution(TMIversion,
    γ::TMI.Grid,
    L,
    B,
    t₀,
    tf;
    tmodern= 2025,
    region = "GLOBAL")

    τ₀ = tmodern - t₀ # transfer starting cal year to equivalent lag
    #τf = tmodern - tf # end year

    b = TMI.surfaceregion(TMIversion,region)
    #c₀ = B * vec(b)

    # exponential ODE solver, so give default timestepping with good time grid.
    # needs to start at zero with small time step
    # insert t₀ in order
    #τsimulate = vcat(0:0.1:10,11:10000)
    τsimulate = vcat(0:0.01:1.0,1.01:0.1:10,11:4000)

    # this code is explicitly made for exponential solver
    println("tau simulate ",τsimulate)
    Δ, τ = step_response(TMIversion,
        b,
        γ,
        L,
        B,
        τsimulate,
        alg=:exponential)
    return vintage_distribution(t₀, tf, Δ, τ, tmodern = tmodern)
end
