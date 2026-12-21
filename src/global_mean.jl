
"""
    function globalmean_rampresponse

calculate the global mean response to a ramp (linearly increasing value) in some region
"""
function globalmean_rampresponse(TMIversion, region, γ, L, B, τ)

    # assume evenly spaced (uniform) time spacing
    # Δτ = diff(τ)[1]
    c₀ = vec(zeros(γ)) # preallocate initial condition Field
    #q = vec(ones(γ)) # preallocate initial condition Field
    b = TMI.surfaceregion(TMIversion,region)
    q = B*vec(b)
    #qfunc = t -> q
    pfixed = [L,q,B.rowval]
    f(du,u,p,t) = constant_forcing!(du, u, pfixed) #avoid allocation
    #f(du,u,p,t) = mul!(du,  u, p[1] ) #avoid allocation
    func = ODEFunction(f, jac_prototype = L) #jac_prototype for sparse array

    # make sure it starts at t=0 even if not saved there
    tspan = (0*first(τ),last(τ))
    #prob = ODEProblem(constant_forcing!, c₀, tspan, q) # Field type
    prob = ODEProblem(func, c₀, tspan) # Field type

    # possible algs:
    # QNDF, TRBDF2, FBDF, CVODE_BDF, lsoda, ImplicitEuler
    integrator = init(prob, QNDF())

    # better to grab input type somehow, instead of assuming Float64
    Dmean = Float64[] # [0.0]; # for time 0

    solfld = zeros(γ)
    for (u, t) in TimeChoiceIterator(integrator, τ)
        solfld.tracer[wet(solfld)] = u
        push!(Dmean,mean(solfld))
    end

    return Dmean
end

"""
    function globalmean_stepresponse_with_restoring

calculate the global mean response to an ocean restored to a step function
"""
function globalmean_stepresponse_with_restoring(TMIversion, region, γ, Lrestore, B, τ, τrestore)

    # assume evenly spaced (uniform) time spacing
    # Δτ = diff(τ)[1]
    c₀ = vec(zeros(γ)) # preallocate initial condition Field
    b = TMI.surfaceregion(TMIversion,region)
    θtarget = B*vec(b)

    # reset L in mixed layer or surface
    # for i in B.rowval
    #     L[i,i] = -1.0 / τrestore
    # end

    dutarget = (1.0/τrestore) * θtarget # set overriding and restoring boundary condition at right location.
    pfixed = (Lrestore, dutarget)

    jac_sparsity = ADTypes.jacobian_sparsity(
        (du,u) -> restored_forcing_test!(du, u , pfixed, 0.0), du, u, detector)

    #f(du,u,p,t) = restored_forcing!(du, u, Lrestore, dutarget) #avoid allocation
    #f(u,p,t) = restored_forcing(u, p, t) # take on some allocation
    #f(du,u,p,t) = mul!(du,  u, p[1] ) #avoid allocation
    f(du,u,p,t) = restored_forcing!(du, u, p, t) #avoid allocation

    #func = ODEFunction(f, jac = jacobian) #jac_prototype for sparse array
    func = ODEFunction(f, jac_prototype = float.(jac_sparsity)) #jac_prototype for sparse array
    println("func defined")
    
    # make sure it starts at t=0 even if not saved there
    tspan = (0*first(τ),last(τ))
    #prob = ODEProblem(constant_forcing!, c₀, tspan, q) # Field type
    prob = ODEProblem(func, c₀, tspan, pfixed) # Field type
    # prob = ODEProblem(func, c₀, tspan) # Field type

    # possible algs:
    # QNDF, TRBDF2, FBDF, CVODE_BDF, lsoda, ImplicitEuler
    integrator = init(prob, QNDF())
    #integrator = init(prob, TRBDF2())

    # better to grab input type somehow, instead of assuming Float64
    Dmean = Float64[] # [0.0]; # for time 0

    solfld = zeros(γ)
    for (u, t) in TimeChoiceIterator(integrator, τ)
        #solfld.tracer[wet(solfld)] = u
        #push!(Dmean,mean(solfld))
    end

    return Dmean
end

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

# top-level algorithm
function globalmean_stepresponse(TMIversion::String;
                                 # region::String;
                                 τ=vcat(0:0.01:1.0,1.01:0.1:10,11:4000),
                                 τdirichlet=0.05,
                                 τmixedlayer=0.1,
                                 alg=:exponential)

    A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = false);
    
    Lmix = mixedlayermatrix(A, γ, τmixedlayer)
    Ldir = dirichletmatrix(γ, τdirichlet)
    Ltot = L + Lmix + Ldir

    # b = TMI.surfaceregion(TMIversion, region)

    if alg == :exponential
        return globalmean_stepresponse_exponential(Ltot, τ, γ)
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
