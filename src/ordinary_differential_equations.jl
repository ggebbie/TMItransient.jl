
# """
#     function globalmean_stepresponse_qndf

# calculate the global mean response to "turning on" some region
# """
# function globalmean_stepresponse_qndf(TMIversion,region,γ,L,B,τ)

#     # assume evenly spaced (uniform) time spacing
#     # Δτ = diff(τ)[1]
#     b = TMI.surfaceregion(TMIversion,region)
#     c₀ = zeros(γ) # preallocate initial condition Field
#     c₀ = B* vec(b)
#     f(du,u,p,t) = mul!(du, L, u) #avoid allocation
#     func = ODEFunction(f, jac_prototype = L) #jac_prototype for sparse array
#     # make sure it starts at t=0 even if not saved there
#     tspan = (0*first(τ),last(τ))
#     prob = ODEProblem(func, c₀, tspan) # Field type

#     # possible algs:
#     # QNDF, TRBDF2, FBDF, CVODE_BDF, lsoda, ImplicitEuler
#     #integrator = init(prob,QNDF())
#     integrator = init(prob,QNDF1())
#     #integrator = init(prob,SSPSDIRK2())

#     # better to grab input type somehow, instead of assuming Float64
#     Dmean = Float64[] # [0.0]; # for time 0

#     solfld = zeros(γ)
#     for (u,t) in TimeChoiceIterator(integrator,τ)
#         solfld.tracer[wet(solfld)] = u
#         push!(Dmean,mean(solfld))
#     end

#     # Philosophy: would prefer to not mess with output.
#     #set first element to zero if lag is zero
#     #if iszero(τ[1])
#     #    Dmean[1] = 0.0
#     #end
    
#     return Dmean
# end

function constant_forcing!(du,u,p)
    # parameter 1: circulation matrix
    # parameter 2: 3d forcing
    # parameter 3: where to override existing value and apply forcing
    mul!(du, p[1], u) #avoid allocation
    #println("1 ",maximum(du))
    du[p[3]] .= p[2][p[3]] # set overriding boundary condition at right location. 
    println("max(u) ",maximum(u))
end

#restored_forcing(u,p,t) = muladd(p[1],u,p[2])
function restored_forcing(u,p,t)
    println("maxu ",maximum(u))
    return muladd(p[1],u,p[2])
end
function restored_forcing!(du, u,p,t)
    println("maxu ",maximum(u))
    println(p[1][1,:])
    du[1:end] = muladd(p[1],u,p[2])
end
# function restored_forcing!(du, u, Lrestore, dutarget)
#     println("maxu ",maximum(u))
#     #println(p[1][1,:])
#     println(Lrestore[1,:])
#     du[1:end] = muladd(Lrestore,u,dutarget)
# end

# function restored_forcing!(du,u,p,t)
#     # parameter 1: circulation matrix
#     # parameter 2: du target value
#     println("L1 b4 ",p[1][1,:])
    
#     mul!(du, p[1], u) #avoid allocation
#     # parameter 4 : restoring rate (yr^-1)
#     #du[p[3]] .= p[2][p[3]] # set overriding boundary condition at right location.

#     #du[p[3]] .= -(1/p[4]) * (u[p[3]] - p[2][p[3]]) # set overriding and restoring boundary condition at right location. 
#     du += p[2]
#     println("maxu ",maximum(u))

#     println("L1 aft ",p[1][1,:])
# end

"""
    function varying!(du, u, p, t)

ODE function for varying boundary cond
Sets up dc/dt = L*C + B*f to be solved 
# Arguments
- `du`: dc/dt (must have this name for DifferentialEquations.jl to work
- `u`: C, what we are solving for 
- `p`: parameters for diffeq - must hold specified vars  
- `t`: time we are solving for (automatically determined by DE.jl)
# Output
- `du`: numerical value of LC+Bf, vector of size 74064 for 4°
"""
function varying!(du, u, p, t)
    #println("changes")
    #load parameters 
    Csfc,surface_ind,τ,L,B,li,LC,BF,Cb = p
    #println("time = ", t)
    
    #generate Cb - interpolated surface boundary condition  
    li_t = convert(Float16, li[t])
    csfc_floor = @view Csfc[Int(floor(li_t)), :]
    csfc_ceil = @view Csfc[Int(ceil(li_t)), :]
    frac = ceil(li_t) - li_t
    Cb .= frac.*csfc_floor .+ (1-frac).*csfc_ceil
    
    #use PreallocationTools.jl to handle Dual type in u 
    LC = get_tmp(LC, first(u)*t) 
    BF = get_tmp(BF, first(u)*t) 

    #Figure out what u is at surface 
    u_sfc = @view u[surface_ind]

    #Inplace math to make faster 
    mul!(LC, L, u) 
    mul!(BF, B, -(u_sfc.-Cb)./τ) 
    @. du = LC + BF 
    nothing
end

"""
    function setupODE(γ, u0,tsfc, dsfc,bc,L, t_int)
    Setup ODEFunction for LC+Bf 
# Arguments
- `γ`: from TMI 
- `u0`: initial condition
- `tsfc`: time that surface conditions are specfiied at 
- `dsfc`: 
- `bc`:4D array that we will take the surface behavior from to use as forcing
- `L`:from TMI 
- `t_int`: an integer in 1:length(tsfc) with how many timesteps we want to take
# Output
- `func`: ODEFunction object
"""

function setupODE(γ, u0,tsfc,dsfc,bc,L,B,t_int) 
    #Timespan that diffeq solver will solve for, must be within tsfc 
    tspan = (tsfc[begin], tsfc[t_int])

    #Get surface boundary conditions from Theta_anom_OPT 
    Csfc = zeros((length(tsfc), length(dsfc)))
    [Csfc[i,:] = bc[i,:,:,1][γ.wet[:,:,1]] for i ∈ 1:length(tsfc)]

    #more parameters for diffeq solver 
    τ = 1 / 12 #monthly restoring timescale
    #li = LinearInterpolation(tsfc, 1:length(tsfc))
    li = linear_interpolation(tsfc, 1:length(tsfc))

    #Instantiate arrays that the diffeq solver will reallocate
    LC = PreallocationTools.dualcache(similar(u0)) #for PreallocationTools.jl
    BF = PreallocationTools.dualcache(similar(u0)) #for PreallocationTools.jl 
    Cb = similar(Csfc[1,:])
    surface_ind = findall(x-> x[3] == 1, γ.I) #Find which points in γ.I are on the surface
    #setup ODEproblem and return 
    
    f(du, u, p, t) = varying!(du, u, p, t) #diffeq function to solve
    jacobian(u,p,t) = L 
    func = ODEFunction(f, jac = jacobian, jac_prototype = L) #jac_prototype for sparse array
    p = (Csfc, surface_ind, τ, L, B, li, LC, BF, Cb) 
    return func, p, tspan
end

"""
    function setupODE(γ, u0,tsfc, dsfc,bc,L, t_int)
    Setup ODEFunction for LC+Bf with no Jacobian 
"""
function setupODE_nojac(γ, u0,tsfc,dsfc,bc,L,B,t_int) 
    #Timespan that diffeq solver will solve for, must be within tsfc 
    tspan = (tsfc[begin], tsfc[t_int])

    #Get surface boundary conditions from Theta_anom_OPT 
    Csfc = zeros((length(tsfc), length(dsfc)))
    [Csfc[i,:] = bc[i,:,:,1][γ.wet[:,:,1]] for i ∈ 1:length(tsfc)]

    #more parameters for diffeq solver 
    τ = 1 / 12 #monthly restoring timescale
    li = linear_interpolation(tsfc, 1:length(tsfc))

    #Instantiate arrays that the diffeq solver will reallocate
    LC = PreallocationTools.dualcache(similar(u0)) #for PreallocationTools.jl
    BF = PreallocationTools.dualcache(similar(u0)) #for PreallocationTools.jl 
    Cb = similar(Csfc[1,:])
    surface_ind = findall(x-> x[3] == 1, γ.I) #Find which points in γ.I are on the surface
    #setup ODEproblem and return 
    
    f(du, u, p, t) = varying!(du, u, p, t) #diffeq function to solve
    #jacobian(u,p,t) = L 
    func = ODEFunction(f)#, jac = jacobian, jac_prototype = L) #jac_prototype for sparse array
    p = (Csfc, surface_ind, τ, L, B, li, LC, BF, Cb) 
    return func, p, tspan
end

"""
    function  s_array(sol, γ)
    Converts from DE.jl output to time x lat x lon x depth 
"""
function s_array(sol, γ)
    sol_array = zeros((length(sol.t),size(γ.wet)[1],size(γ.wet)[2],size(γ.wet)[3]))
    [sol_array[i,:,:,:] = vec2fld(sol.u[i],γ.I) for i ∈ 1:length(sol.t)]
    return sol_array
end

"""
    function ces_ncwrite(γ,time,sol_array)
    Write .nc file output for commonerasim.jl 
# Arguments
- `γ`: 
- `time`: vector of time values 
- `sol_array`: solution array in form time x lat x lon x depth - must match γ + time 
# Output
- saves .nc file titled "ces_output.nc" in data array 
"""
function ces_ncwrite(γ,time,sol_array, filepath)
    file = filepath * "/ces_output.nc"
    ds = NCDataset(file,"c")

    #define dimensions 
    defDim(ds,"lon", size(γ.lon)[1])
    defDim(ds,"lat",size(γ.lat)[1])
    defDim(ds,"depth",size(γ.depth)[1])
    defDim(ds,"time",size(time)[1])

    #write theta output variable 
    v = defVar(ds,"theta",Float64, ("time","lon","lat","depth"))
    v[:,:,:,:] = sol_array

    #write dimensions as variables (this might not be kosher...) 
    vlon = defVar(ds,"lon",Float64, ("lon",))
    vlon[:] = γ.lon
    vlat = defVar(ds,"lat",Float64,("lat",))
    vlat[:] = γ.lat
    vtime = defVar(ds,"time",Float64,("time",))
    vtime[:] = time
    vdepth = defVar(ds,"depth",Float64,("depth",))
    vdepth[:] = γ.depth

    v.attrib["title"] = "output of commonerasim.jl" 
    v.attrib["units"] = "potential temperature anomaly"
    close(ds)
end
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

# Try to compute without using MATLAB file
function vintagedistribution_qndf(TMIversion,γ::TMI.Grid,L,B,t₀,tf; tmodern= 2025)

    τ₀ = tmodern - t₀ # transfer starting cal year to equivalent lag
    τf = tmodern - tf # end year

    #  Δτ = diff(τ)[1]

    # vintages defined relative to GLOBAL surface
    b = TMI.surfaceregion(TMIversion,"GLOBAL")
    
    #c₀ = zeros(γ) # preallocate initial condition Field
    c₀ = B* vec(b)
    f(du,u,p,t) = mul!(du, L, u) #avoid allocation
    func = ODEFunction(f, jac_prototype = L) #jac_prototype for sparse array
    tspan = (0.0,τ₀)
    prob = ODEProblem(func, c₀, tspan) # Field type

    # possible algs:
    # QNDF, TRBDF2, FBDF, CVODE_BDF, lsoda, ImplicitEuler
    u = solve(prob,QNDF(),saveat=(τf,τ₀))

    g = zeros(γ)
    g.tracer[wet(g)] = u[2] - u[1]

    return g

    # ### old version
    
    # # get interpolation object
    # if interp == "linear"
    #     itp = linear_interpolation(τ, Δ)
    # elseif interp == "spline"
    #     println("warning: not implemented yet for type Field")
    #     itp = interpolate(τ, Δ, FritschCarlsonMonotonicInterpolation())
    # end
    
    # if isinf(t₀)
    #     # we know that CDF(τ=Inf) = 1.
    #     # return g = ones(Δ[1].γ) - interp_linear(τf)
    #     return g = ones(Δ[1].γ) - itp(τf)
    # else
    #     #return g = interp_linear(τ₀) - interp_linear(τf)
    #     return g = itp(τ₀) - itp(τf)
    # end
end
