"""
    mean_age_from_impulse(τ, G, xf; D0 = 0)

Mean age from an impulse response `G` saved at the capture times `τ`, as
returned by `impulse_response(TMIversion, τ_capture)`, and the steady state
`xf` (the final value of the step response). Each `G[k]` is the average impulse
response over the cell around `τ[k]` (cell edges from `impulse_edges`), and can
be a scalar or a vector (with `xf` and `D0` matching).

With `Δτ[k]` the cell width and `t[k]` the cell midpoint, the part of the
water that has arrived by the end of the record is `m0 = Σₖ G[k] Δτ[k]` and its
age moment is `m1 = Σₖ G[k] Δτ[k] t[k]`. The water that has not arrived,
`xf - D0 - m0`, is assumed to arrive at the end of the record, `tend`. Real
arrivals are later, so this correction is a lower bound. The mean age is

    (m1 + (xf - D0 - m0) tend) / xf

where dividing by `xf` makes it the mean age of the water that comes from the
source region (`xf = 1` for the global step response). `D0` is the step response
at `t = 0`, water that arrives with age 0: 0 in the interior and `xf` at the
surface, which then has mean age 0. The remaining water is never negative
(numerical overshoot is clipped).
"""
function mean_age_from_impulse(τ::AbstractVector, G::AbstractVector, xf; D0 = 0)
    length(τ) == length(G) || throw(DimensionMismatch("τ and G must have the same length"))
    τs, edges = impulse_edges(τ)
    τs == τ || throw(ArgumentError("τ must be sorted and unique"))
    Δτ   = diff(edges)
    tmid = (edges[1:end-1] .+ edges[2:end]) ./ 2
    m1 = sum((Δτ[k] * tmid[k]) .* G[k] for k in eachindex(G))
    m0 = sum(Δτ[k] .* G[k] for k in eachindex(G))
    return (m1 .+ max.(xf .- D0 .- m0, 0) .* last(edges)) ./ xf
end

"""
    mean_age_from_impulse(G::EvolvingField, xf::Field; D0 = nothing, xmin = 1e-6)

Mean age `Field` (years) from an impulse response `G` computed by
`impulse_response(TMIversion, τ_capture)` (so `G.times` are the capture times)
and the steady-state `Field` `xf`. `D0` is the step response `Field` at `t = 0`
(zero if not given). Points where `xf < xmin` (no water from the source region)
and land are `NaN`. See the vector method for the definition.
"""
function mean_age_from_impulse(G::EvolvingField, xf::TMI.Field; D0 = nothing, xmin = 1e-6)
    τ, _ = impulse_edges(G.times)
    τ == G.times || throw(ArgumentError("G.times must be sorted and unique"))
    wet = G.γ.wet
    Gw  = [G.tracer[k][wet] for k in eachindex(G.times)]
    xfw = xf.tracer[wet]
    D0w = isnothing(D0) ? 0.0 : D0.tracer[wet]
    a = mean_age_from_impulse(G.times, Gw, xfw; D0 = D0w)
    a = ifelse.(xfw .>= xmin, a, NaN)
    tracer = fill(NaN, size(G.tracer[1]))
    tracer[wet] = a
    return TMI.Field(tracer, G.γ, :mean_age, "mean age from impulse response", "yr")
end

"""
    mean_age_from_impulse(TMIversion, τ_capture; xmin = 1e-6, τ_sim, region)

Compute the step response and steady state for `region`, difference it into
`impulse_response(TMIversion, τ_capture)`, and return the mean age `Field`
(see the vector method for the definition). `τ_capture` must be positive and
should run long compared with the mean age. The surface, which is at steady
state from `t = 0`, has mean age 0.
"""
function mean_age_from_impulse(TMIversion::AbstractString, τ_capture;
                               xmin = 1e-6,
                               τ_sim = exp.(range(log(1.0), log(4001.0); length = 100)) .- 1.0,
                               region = :GLOBAL)
    τ, edges = impulse_edges(τ_capture)
    xf, xv, i_interior, dx_dict, tcap = _step_response(TMIversion, edges, τ_sim, region, nothing)
    D  = _evolving_field(xf, xv, i_interior, dx_dict, tcap)
    G0 = impulse_response(D)
    G  = EvolvingField(G0.tracer, G0.γ, τ, G0.name, G0.longname, G0.units)
    D0 = TMI.Field(D.tracer[1], D.γ, D.name, D.longname, D.units)
    return mean_age_from_impulse(G, xf; D0 = D0, xmin = xmin)
end
