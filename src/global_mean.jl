
"""
    function globalmean_stepresponse(TMIversion, γ, L, B, τ; alg=:exponential)

calculate the global mean response to "turning on" some region

wrapper for multiple algorithms
"""
function globalmean_stepresponse(TMIversion, region, γ, L, B, τ; alg=:exponential)
    if alg == :exponential
        return globalmean_stepresponse_exponential(TMIversion, region, γ, L, B, τ)
    elseif alg == :qndf
        error("not yet implemented")
        #return globalmean_stepresponse_qndf(TMIversion, γ,L,B,τ)
    end 
end

"""
    function globalmean_stepresponse_exponential

calculate the global mean response to "turning on" some region

use ExponentialUtilities.jl

 Instead of computing the matrix function first and then computing the matrix-vector product, the common alternative is to construct a Krylov subspaceK_m(A,b) and then approximate the matrix-phi-vector product.
"""
function globalmean_stepresponse_exponential(TMIversion, region, γ, L, B, τ)
    # region = "GLOBAL"
    func = mean 
    b = TMI.surfaceregion(TMIversion, region)
    #c₀ = B * vec(b) 
    return stepresponse_exponential(TMIversion, b, γ, L, B, τ, eval_func = func)
end
function globalmean_stepresponse_exponential_old(TMIversion,region,γ,L,B,τ)

    b = TMI.surfaceregion(TMIversion,region)
    c₀ = B* vec(b)

    # better to grab input type somehow, instead of assuming Float64
    Dmean = Float64[] # [0.0]; # for time 0
    
    c = c₀ # zeros(γ)
    vfield = cellvolume(γ)
    vtmp = vfield.tracer[wet(vfield)]
    global v = vtmp./sum(vtmp) # weights for mean
    for i in eachindex(τ)
        if i == 1
            Δt = τ[1]
        else
            Δt = τ[i] - τ[i-1]
        end
        c =  expv(Δt, L, c)
        push!(Dmean, sum(c.*v))
    end
    return Dmean
end


function globalmean_stepresponse_exponential(L, τ, γ)
    w = TMItransient.volumeweights(γ)
    return stepresponse_exponential(L, τ; eval_func = dot, args = (Ref(w)))
end

function globalmean_stepresponse(L, τ, γ; alg=:exponential)
    if alg == :exponential
        return globalmean_stepresponse_exponential(L, τ, γ)
    else
        error("not implemented")
    end
end

function globalmean_impulseresponse(L, τimpulse, τsimulate, γ; alg=:exponential)
    if alg == :exponential
        D, τd =  globalmean_stepresponse_exponential(L, τsimulate, γ)
        return impulseresponse(D, τd, τimpulse) 
    else
        error("not implemented")
    end
end

"""
    function globalmean_impulseresponse

    Ḡ: satisfied ∫₀^∞ Ḡ(τ) dτ = 1

    Does leapfrog satisfy normalization?
"""
function globalmean_impulseresponse(TMIversion::String;
                                    # region::String;
                                    τimpulse=0:4000,
                                    τsimulate=vcat(0:0.01:1.0,1.01:0.1:10,11:4000),
                                    τdirichlet=0.05,
                                    τmixedlayer=0.1,
                                    alg=:exponential)

    D, τ2 = globalmean_stepresponse(TMIversion,
                                    # region,
                                    τ=τsimulate,
                                    τdirichlet=τdirichlet,
                                    τmixedlayer=τmixedlayer,
                                    alg=alg)

    return impulseresponse(D, τ2, τimpulse)
end
