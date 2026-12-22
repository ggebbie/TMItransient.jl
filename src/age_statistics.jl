"""
    arrival_time(times, X, xss, p; xmin = 1e-6)

Time at which each row of the step response `X` first reaches `p * xss`.
`X` is `n × T` (one row per point, one column per entry of `times`) and `xss`
is the length-`n` steady state. The time is found by linear interpolation
between the two samples that bracket the crossing (first crossing is used).

Returns a length-`n` vector of times, with `NaN` where
- the steady state is below `xmin` (the step response there is dominated by
  numerical noise) or is not finite,
- the threshold is never reached by `times[end]`, or
- the threshold is already exceeded at the first sample and `times[1] > 0`
  (the arrival is earlier than the record). If `times[1] == 0` the arrival time is 0.
"""
function arrival_time(times::AbstractVector, X::AbstractMatrix, xss::AbstractVector, p::Real;
                      xmin = 1e-6)
    n, T = size(X)
    length(times) == T || throw(DimensionMismatch("size(X, 2) must equal length(times)"))
    length(xss) == n   || throw(DimensionMismatch("size(X, 1) must equal length(xss)"))
    0 < p <= 1 || throw(ArgumentError("fraction p must satisfy 0 < p ≤ 1"))

    t = fill(NaN, n)
    for i in 1:n
        s = xss[i]
        (isfinite(s) && s >= xmin) || continue
        target = p * s
        k = findfirst(j -> X[i, j] >= target, 1:T)
        isnothing(k) && continue
        if k == 1
            times[1] == 0 && (t[i] = 0.0)
        else
            x0, x1 = X[i, k-1], X[i, k]
            t[i] = times[k-1] + (target - x0) * (times[k] - times[k-1]) / (x1 - x0)
        end
    end
    return t
end

"""
    arrival_time(D::EvolvingField, xss::Field, p; xmin = 1e-6)

Field of arrival times (years) at which the step response `D` first reaches
`p * xss`, where `xss` is the steady-state field. Land stays `NaN`.
Include `0.0` in the times of `D` so surface points, which are at steady state
from the start, get an arrival time of 0.
"""
function arrival_time(D::EvolvingField, xss::TMI.Field, p::Real; xmin = 1e-6)
    wet = D.γ.wet
    X = reduce(hcat, [D.tracer[k][wet] for k in eachindex(D.times)])
    tw = arrival_time(D.times, X, xss.tracer[wet], p; xmin = xmin)
    tracer = fill(NaN, size(xss.tracer))
    tracer[wet] = tw
    pct = round(Int, 100p)
    return TMI.Field(tracer, D.γ, Symbol("t", pct), "$(pct)% arrival time of " * D.longname, "yr")
end

"""
    age_statistics(D::EvolvingField, xss::Field; fractions = (0.1, 0.5, 0.9), xmin = 1e-6)

Arrival-time statistics of the step response `D` relative to its steady state
`xss`. Returns a `NamedTuple` of `Field`s, by default
`(t10, t50, t90)`: the times at which `D` reaches 10%, 50% (the median age) and
90% (the equilibration time) of the steady-state value, found by linear
interpolation between capture times. See `arrival_time` for the `NaN` conventions.
"""
function age_statistics(D::EvolvingField, xss::TMI.Field;
                        fractions = (0.1, 0.5, 0.9), xmin = 1e-6)
    names = Tuple(Symbol("t", round(Int, 100p)) for p in fractions)
    fields = Tuple(arrival_time(D, xss, p; xmin = xmin) for p in fractions)
    return NamedTuple{names}(fields)
end

"""
    age_statistics(TMIversion, τ_capture; fractions = (0.1, 0.5, 0.9), xmin = 1e-6, τ_sim, region)

Compute the step response of `region` at `τ_capture` (with `0.0` added), then
the arrival-time statistics `(t10, t50, t90)` against the steady state. The
statistics are only found where the step response reaches the threshold by the
last capture time (otherwise `NaN`), so use `τ_capture` that run to equilibrium,
ideally log-spaced since interpolation is linear between capture times.
"""
function age_statistics(TMIversion, τ_capture;
                        fractions = (0.1, 0.5, 0.9), xmin = 1e-6,
                        τ_sim = exp.(range(log(1.0), log(4001.0); length = 100)) .- 1.0,
                        region = :GLOBAL)
    τ = vcat(0.0, Float64.(τ_capture))
    xf, xv, i_interior, dx_dict, tcap = _step_response(TMIversion, τ, τ_sim, region, nothing)
    D = _evolving_field(xf, xv, i_interior, dx_dict, tcap)
    return age_statistics(D, xf; fractions = fractions, xmin = xmin)
end
