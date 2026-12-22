"""
    function stepresponse

    calculate the response to "turning on" some region
    can compute some statistics on output by providing a function to f 

    # Arguments
    - TMIversion
    - b: BoundaryCondition
    - γ
    - L
    - B
    - τ: evenly spaced vector
    - f: some function f(u) where u is a vector of all wet points 
"""
function step_response_exponential(L,
                                  τ,
                                  τ_simulate,
                                  eval_func;
                                  args = ())
    
    !all(diff(τ) .> 0) && error("τ not monotonically increasing")
    !all(diff(τ_simulate) .> 0) && error("τ_simulate not monotonically increasing")
    
    τ2 = collect(τ)

    # require the first time to be zero, prepend it if necessary
    !iszero(first(τ2)) && pushfirst!(τ2, zero(eltype(τ2)))

    # initialize dye
    c = ones(size(L,1)) # initial conditions
    D = [1.0 .- eval_func(c,args...)]
    
    for i in eachindex(τ2)
        if i > 1
            Δt = τ2[i] - τ2[i-1]
            c =  expv(Δt, L, c)
            #println(" max tracer ",maximum(ctmp))
            #println(" mean tracer ",mean(ctmp))
            push!(D, 1.0 .- eval_func(c,args...))
        end
    end
    return D, τ2
end
