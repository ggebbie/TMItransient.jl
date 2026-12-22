
"""
    function age_distribution

    age distribution refers to distribution over lags, not space
    sometimes called a transit time distribution
"""
function age_distribution(loc)

    Δloc,τ = step_response(loc)
    tg, g = delta_response(Δloc,τ)
    return g
end
