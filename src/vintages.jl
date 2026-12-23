# Tracer array of the evolving field `D` at time `t`: exact if `t` is one of the saved
# times, otherwise linear interpolation between the neighbouring times.
function tracer_at_time(D::EvolvingField, t)
    τ = D.times
    (first(τ) - sqrt(eps(Float64)) <= t <= last(τ) + sqrt(eps(Float64))) ||
        throw(ArgumentError("time $t is outside the saved times $(first(τ)) to $(last(τ))"))
    k = searchsortedfirst(τ, t - sqrt(eps(Float64)))   # first saved time ≥ t (within round-off)
    k = min(k, length(τ))
    isapprox(τ[k], t; atol = sqrt(eps(Float64))) && return D.tracer[k]
    w = (t - τ[k-1]) / (τ[k] - τ[k-1])
    return (1 - w) .* D.tracer[k-1] .+ w .* D.tracer[k]
end

# lags (years before `tmodern`) of the vintage that left the surface between calendar years t₀ and tf
function vintage_lags(t₀, tf, tmodern)
    t₀ < tf || throw(ArgumentError("need t₀ < tf (calendar years), got $t₀ and $tf"))
    tf <= tmodern || throw(ArgumentError("tf = $tf is after tmodern = $tmodern"))
    return Float64(tmodern - tf), Float64(tmodern - t₀)    # (τf, τ₀), τ₀ = Inf if t₀ = -Inf
end

"""
    vintage_distribution(D::EvolvingField, t₀, tf; tmodern = 2025, xf = nothing)

Fraction of the water at each point that left the source region's surface
during the calendar years `t₀` to `tf` (CE), from a step response `D`. A vintage
is a range of ages: water that left the surface in `[t₀, tf]` has, in
`tmodern`, an age between `tmodern - tf` and `tmodern - t₀`, so its fraction is
the difference of the step response between those two lags,
`D(tmodern - t₀) - D(tmodern - tf)`.

`D` must have saved times covering the lags (linear interpolation is used
between saved times). Use `t₀ = -Inf` for all water older than `tf`: this needs
the steady state `xf` (a `Field`), since the fraction is `xf - D(tmodern - tf)`.
Returns a `TMI.Field`.
"""
function vintage_distribution(D::EvolvingField, t₀, tf; tmodern = 2025, xf = nothing)
    τf, τ₀ = vintage_lags(t₀, tf, tmodern)
    if isinf(τ₀)
        isnothing(xf) && throw(ArgumentError("t₀ = -Inf requires the steady state xf"))
        tracer = xf.tracer .- tracer_at_time(D, τf)
    else
        tracer = tracer_at_time(D, τ₀) .- tracer_at_time(D, τf)
    end
    return TMI.Field(tracer, D.γ, :vintage,
        "fraction of water in the $t₀ to $tf CE vintage from " * D.longname, "none")
end

"""
    vintage_distribution(TMIversion, t₀, tf; tmodern = 2025, region = :GLOBAL, τ_sim)

Fraction of the water at each point that left the surface of `region` during
the calendar years `t₀` to `tf` CE, as seen in the year `tmodern`. Only the two
lags `tmodern - tf` and `tmodern - t₀` are captured from `step_response`; the
vintage is the difference of the step response between them. Use `t₀ = -Inf`
for everything older than `tf`. The surface and mixed layer are at steady
state from `t = 0`, so their fraction is 0 for any vintage with `tf < tmodern`.
"""
function vintage_distribution(TMIversion::AbstractString, t₀, tf;
                              tmodern = 2025,
                              τ_sim = exp.(range(log(1.0), log(4001.0); length = 100)) .- 1.0,
                              region = :GLOBAL)
    τf, τ₀ = vintage_lags(t₀, tf, tmodern)
    lags = isinf(τ₀) ? [τf] : [τf, τ₀]
    xf, xv, i_interior, dx_dict, tcap = _step_response(TMIversion, lags, τ_sim, region, nothing)
    D = _evolving_field(xf, xv, i_interior, dx_dict, tcap)
    return vintage_distribution(D, t₀, tf; tmodern = tmodern, xf = xf)
end
