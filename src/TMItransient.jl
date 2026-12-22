module TMItransient

#using OrdinaryDiffEq
using PreallocationTools
using LinearAlgebra
using NCDatasets
using TMI
using Interpolations
using Statistics
using ExponentialUtilities
#using SparseConnectivityTracer, ADTypes

# export readopt, ces_ncwrite,

export steady_state,
    varying!,
    setupODE, setupODE_nojac, s_array,
    vintage_distribution, age_distribution,
    EvolvingField,
    #globalmean_rampresponse,
    globalmean_stepresponse,
    observe_stepresponse,
    #globalmean_stepresponse_with_restoring,
    globalmean_impulseresponse,
    observe_impulseresponse,
    step_response,  delta_response, impulse_response

export datadir, plotsdir, srcdir
#  read_stepresponse, 
#  deltaresponse, taudeltaresponse,
#  stability_check,

"""
    struct EvolvingField

    This structure permits the grid to be 
    automatically passed to functions with
    the evolving tracer field.

    This structure assumes the Tracer type to be 
    three-dimensional with an additional vector dimension for time.

    tracer::Vector{Array{T,3}}
    γ::Grid
    name::Symbol
    longname::String
    units::String
"""
struct EvolvingField{T}
    tracer::Vector{Array{T,3}}
    γ::Grid
    times::AbstractVector
    name::Symbol
    longname::String
    units::String
end

"""
    Field(ef::EvolvingField, i::Integer)

Return the `TMI.Field` at time index `i`, with the metadata (`γ`, `name`,
`longname`, `units`) of `ef` and `tracer = ef.tracer[i]`. The tracer array is
shared with `ef` (not copied), so mutating it also changes `ef`.
"""
function TMI.Field(ef::EvolvingField, i::Integer)
    checkbounds(ef.tracer, i)
    return Field(ef.tracer[i], ef.γ, ef.name, ef.longname, ef.units)
end

function Base.show(io::IO, mime::MIME"text/plain", ef::EvolvingField)
    summary(io, ef); println(io)
    isempty(ef.times) && return
    println(io, "start time=", first(ef.times))
    show(io, mime, ef[1])
    println(io)
    println(io, "to final time=", last(ef.times))
    show(io, mime, ef[end])
end

# make an EvolvingField behave like a time-indexed collection of Fields
Base.length(ef::EvolvingField) = length(ef.times)
Base.size(ef::EvolvingField) = (length(ef),)
Base.firstindex(ef::EvolvingField) = 1
Base.lastindex(ef::EvolvingField) = length(ef)
Base.getindex(ef::EvolvingField, i::Integer) = Field(ef, i)
Base.getindex(ef::EvolvingField, I::AbstractVector{<:Integer}) =
    EvolvingField(ef.tracer[I], ef.γ, ef.times[I], ef.name, ef.longname, ef.units)
Base.iterate(ef::EvolvingField, i::Int = 1) = i > length(ef) ? nothing : (Field(ef, i), i + 1)

# Define these paths by hand so that we don't
# have to use DrWatson
pkgdir() = dirname(dirname(pathof(TMItransient)))
pkgdir(args...) = joinpath(pkgdir(), args...)

datadir() = joinpath(pkgdir(),"data")
datadir(args...) = joinpath(datadir(), args...)

plotsdir() = joinpath(pkgdir(),"plots")
plotsdir(args...) = joinpath(plotsdir(), args...)

srcdir() = joinpath(pkgdir(),"src")
srcdir(args...) = joinpath(srcdir(), args...)

""" 
    function gooddata
    a useful one-liner
"""
goodtime = x -> (typeof(x) <: Number && !isnan(x))

function circulation_matrix_with_surface_forcing(TMIversion,
    τmixedlayer,
    τdirichlet)
    
    A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = false);
    Lmix = mixedlayermatrix(A, γ, τmixedlayer)
    Ldir = dirichletmatrix(γ, τdirichlet)
    return L + Lmix + Ldir
end

"""
    steady_state(TMIversion, region)

For a given dyed region (`region`) and a water-mass matrix from `TMIversion`, compute the steady-state.
"""
function steady_state(TMIversion, region)
    
    A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = true);
    return watermassdistribution(TMIversion, Alu, region, γ)
    # b = TMI.surfaceregion(TMIversion, region)
    # return steadyinversion(Alu,b,γ)
end

"""
    nonsingular_subset(A; tol = sqrt(eps(real(float(eltype(A))))))

Drop rows of `A` that are all (near) zero, and the columns with the same indices.
Returns the square submatrix `Asub`, the kept indices `keep`, and the dropped indices `drop`.
"""
function nonsingular_subset(A::AbstractMatrix;
    tol = eps(real(float(eltype(A)))))

    n, m = size(A)
    n == m || throw(DimensionMismatch("A must be square"))

    # 1. rows whose largest |entry| is at most tol (relative to the largest entry in A)
    scale   = maximum(abs, A)
    rowmax  = vec(maximum(abs, A; dims = 2))
    zerorow = rowmax .<= tol * scale

    # 2. keep track of indices
    drop = findall(zerorow)
    keep = findall(.!zerorow)

    # println(keep)
    # println(length(keep))
    
    # 3. remove those rows AND the same-numbered columns
    Asub = A[keep, keep]

    # 4. checks: square, and factorizable
    size(Asub, 1) == size(Asub, 2) || error("submatrix is not square")
    F = lu(Asub; check = false)
    issuccess(F) || error("submatrix is still singular (LU failed)")

    return Asub, keep, drop
end

"""
    function step_response

calculate the response to "turning on" some region

# Arguments
- TMIversion: TMI solution version
- τ_capture: output times for saved variables

# Optional
- τ_sim: manually-calibrated simulation time grid for TMI.
- region: sets important boundary condition, TMI provides a list

Returns an `EvolvingField` with the full field saved at each `τ_capture`.
"""
function step_response(TMIversion,
                       τ_capture;
                       τ_sim = exp.(range(log(1.0), log(4001.0); length = 100)) .- 1.0,
                       region=:GLOBAL)

    xf, xv, i_interior, dx_dict, tcap = _step_response(TMIversion, τ_capture, τ_sim, region, nothing)

    # duplicate the steady state xf at each capture time
    # (land stays NaN, surface/mixed-layer points stay at their steady values)
    D = EvolvingField([copy(xf.tracer) for _ in tcap],
        xf.γ, tcap, xf.name, xf.longname, xf.units)

    # at interior points, x(t) = xf + dx(t)
    for (k, t) in enumerate(tcap)
        x = copy(xv)                      # wet-point vector of the steady state
        x[i_interior] .+= dx_dict[t]
        D.tracer[k][xf.γ.wet] = x
    end

    return D
end

"""
    function step_response(func, TMIversion, τ_capture; τ_sim, region)

Same as `step_response`, but a diagnostic `func(c::TMI.Field)` is run on the
full field `c` at each `τ_capture` time and only its output is saved (the
full fields are never stored, which saves memory for long capture lists).
`c` is a fresh `Field`, so `func` may keep it.

Returns `(times, values)`, where `values[k] = func(field at times[k])`.
Works with `do` blocks:

    times, gmean = step_response(TMIversion, 1:100) do c
        mean(c.tracer[c.γ.wet])
    end
"""
function step_response(func::Function,
                       TMIversion,
                       τ_capture;
                       τ_sim = exp.(range(log(1.0), log(4001.0); length = 100)) .- 1.0,
                       region=:GLOBAL)

    _, _, _, out, tcap = _step_response(TMIversion, τ_capture, τ_sim, region, func)
    return tcap, [out[t] for t in tcap]
end

# Shared solver. If `func` is nothing, returns the interior anomalies dx(t) (Dict by time);
# otherwise returns func(field(t)) (Dict by time).
function _step_response(TMIversion, τ_capture, τ_sim, region, func)

    #=     3. Steady-state shift: often the simplest

    If A is nonsingular, set x_ss = -(A \ b). Then x(t) = x_ss + exp(tA)(x₀ − x_ss). You need one sparse LU factorization and then only expv. This is usually the fastest and best-conditioned route when A is invertible. With TMI-style transport matrices plus boundary conditions, A often is invertible, but check that yours is. If it's singular (mass-conserving, no restoring), use phiv.
    =#
    
    A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = true);

    # final x value, jump to equilibrium
    # this is the steady-state solution
    xf = watermassdistribution(TMIversion, Alu, region, γ)
    
    # calculate subset of circulation matrix L
    # L_interior = matrix for interior points
    # i_interior = index of interior points
    # i_surface = index of surface and mixed-layer (non-interior) points
    L_interior, i_interior, i_surface = TMItransient.nonsingular_subset(L)

    # check for A and L consistency
    xv = vec(xf)
    r  = L[i_interior, :] * xv        # should be ≈ 0
    if norm(r) / norm(xv) < 1e-8
        println("L and A consistent")
    else
        error("L and A inconsistent")
    end

    # now define new varable relative to equilibrium
    # make it a Vector for speed/performance
    # this is initial x minus x at steady state
    # Note: the initial x is zero in the interior
    dx0 = vec(zeros(γ)-xf)[i_interior]

    maximum(τ_capture) > maximum(τ_sim) && println("warning: last step is long: ",
        maximum(τ_capture) - maximum(τ_sim))

    # τ_all = sort!(unique!(vcat(τ_sim, τ_capture))) # capture times are now grid points
    # field at a capture time: x(t) = xf + dx(t) at interior points
    function to_field(dx)
        x = copy(xv)
        x[i_interior] .+= dx
        c = Field(copy(xf.tracer), xf.γ, xf.name, xf.longname, xf.units)
        c.tracer[xf.γ.wet] = x
        return c
    end
    post = isnothing(func) ? copy : dx -> func(to_field(dx))

    out = simulate_capture(L_interior, dx0, τ_sim, τ_capture; m = 300, tol = 1e-6, post = post)

    # capture times, in the same sorted/unique form used as keys of `out`
    tcap = sort!(unique(Float64.(τ_capture)))

    return xf, xv, i_interior, out, tcap
end

# `post(w)` is applied to the state at each capture time and its result is stored
function simulate_capture(A, v, τ_sim, τ_capture; m = 300, tol = 1e-6, post = copy)
    τ_capture = sort!(unique(Float64.(τ_capture)))
    tend      = last(τ_capture)

    # step grid: sim times plus capture times, truncated at the last capture time
    τ_all = sort!(unique!(vcat(Float64.(τ_sim), τ_capture)))
    filter!(t -> 0 < t <= tend, τ_all)           # last(τ_all) == tend by construction

    cap = Set(τ_capture)
    out = Dict{Float64,Any}()
    0.0 in cap && (out[0.0] = post(v))           # t = 0 is just the initial vector

    w     = copy(v)
    tprev = 0.0
    for t in τ_all
        w     = expv(t - tprev, A, w; m = m, tol = tol)
        tprev = t
        t in cap && (out[t] = post(w))
    end

    @assert length(out) == length(τ_capture)
    return out
end


# function simulate_capture(L, x, τ_all, τ_capture; m = 100, tol = 1e-6)
#     cap  = Set(τ_capture)
#     out  = Dict{Float64,Vector{Float64}}()
#     w    = copy(x)
#     tprev = 0.0
#     for t in τ_all                       # sorted, > 0
#         w = expv(t - tprev, L, w; m = m, tol = tol)   # exact for constant A
#         tprev = t
#         t in cap && (out[t] = copy(w))
#     end
#     return out
# end

"""
    function deltaresponse

Take CDF and turn it into PDF
"""
function delta_response(Δ,τΔ)

    # hard coded annual resolution, easy because don't have to normalize
    τmax = maximum(τΔ)
    tgedge = 0:floor(τmax)
    tg = 0.5:floor(τmax)

    #    interp_linear = linear_interpolation(τΔ, Δ)
    # Δhires = interp_linear(tgedge)

    itp = interpolate(τΔ, Δ, FritschCarlsonMonotonicInterpolation())
    Δhires = itp.(tgedge)
    g = diff(Δhires)
        
    return tg, g
end

return_self(x) = x 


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
    impulse_response(τ, D)

Impulse response from a step response `D(τ)`, by finite differences:
`G[k] = (D[k+1] - D[k]) / (τ[k+1] - τ[k])`, placed at the midpoint times
`τ_mid[k] = (τ[k] + τ[k+1]) / 2`. Returns `(τ_mid, G)`, one element shorter
than the input. `D` can be any vector whose elements support subtraction and
division by a number (scalars or vectors).

The times are returned first so the output of `step_response(func, ...)`,
which is `(times, values)`, can be splatted: `impulse_response(step_response(f, v, τ)...)`.

Note: `G` is the average over each interval, so its resolution is set by the
spacing of `τ`. Include `0.0` in the times of the step response, or the first
interval (from the initial condition to `τ[1]`) is lost.
"""
function impulse_response(τ::AbstractVector, D::AbstractVector)
    length(τ) == length(D) || throw(DimensionMismatch("τ and D must have the same length"))
    ihi = 2:length(D)
    ilo = 1:(length(D)-1)
    G = (D[ihi] .- D[ilo]) ./ (τ[ihi] .- τ[ilo])
    τ_mid = (τ[ihi] .+ τ[ilo]) ./ 2
    return τ_mid, G
end

"""
    impulse_response(τ_input, D, τ_output)

Linearly interpolate the step response `D(τ_input)` to `τ_output`, then
return `impulse_response(τ_output, D_interpolated)`.
"""
function impulse_response(τ_input::AbstractVector, D_input::AbstractVector, τ_output::AbstractVector)
    # FritschCarlsonMonotonic not currently working with Vectors
    # itp = interpolate(τ_input, D_input, FritschCarlsonMonotonicInterpolation())
    itp = linear_interpolation(τ_input, D_input)
    D = itp.(τ_output)
    return impulse_response(τ_output, D)
end

"""
    impulse_response(ef::EvolvingField)

Impulse response of a step response `ef` (see `step_response`), as an
`EvolvingField` with one fewer time index. Times are the midpoints of
consecutive times in `ef`; each tracer is the finite difference
`(ef.tracer[k+1] - ef.tracer[k]) / (times[k+1] - times[k])`. Land (`NaN`)
stays `NaN`. Times are assumed to be in years, so the units gain a `yr⁻¹`.

Include `0.0` in the capture times of `step_response`, or the first interval
(from the initial condition to the first capture time) is lost.
"""
function impulse_response(ef::EvolvingField)
    n = length(ef)
    n >= 2 || throw(ArgumentError("need at least two times to form an impulse response"))
    τ = ef.times
    τ_mid = (τ[2:end] .+ τ[1:end-1]) ./ 2
    G = [(ef.tracer[k+1] .- ef.tracer[k]) ./ (τ[k+1] - τ[k]) for k in 1:n-1]
    return EvolvingField(G, ef.γ, τ_mid, :impulse_response,
        "impulse response of " * ef.longname, ef.units * " yr⁻¹")
end

# Sorted, unique capture times and the cell edges used to difference a step response.
# Edges: 0, then midpoints between consecutive capture times, then a final edge
# mirrored about the last capture time. Each capture time lies inside its cell.
function impulse_edges(τ_capture)
    τ = sort!(unique(Float64.(τ_capture)))
    isempty(τ) && throw(ArgumentError("τ_capture is empty"))
    first(τ) > 0 || throw(ArgumentError(
        "τ_capture must be strictly positive (found $(first(τ))): the impulse response " *
        "is a delta function at t = 0 for surface points. Use times > 0; the step " *
        "response at t = 0 is added automatically."))
    edges = Vector{Float64}(undef, length(τ) + 1)
    edges[1] = 0.0
    for k in 1:length(τ)-1
        edges[k+1] = (τ[k] + τ[k+1]) / 2
    end
    edges[end] = 2τ[end] - edges[end-1]
    return τ, edges
end

"""
    impulse_response(TMIversion, τ_capture; τ_sim, region)

Impulse response of a region, as an `EvolvingField` saved at `τ_capture`.
It is computed from `step_response` by finite differences over cells that
surround each capture time: the step response is evaluated at the edges
`0`, the midpoints between consecutive `τ_capture`, and a final edge past the
last time, and `G[k]` is the average impulse response over cell `k`, saved at
`τ_capture[k]`. The first cell starts at `t = 0`, which is added automatically.

`τ_capture` must be strictly positive (an `ArgumentError` is thrown otherwise):
at `t = 0` the response of surface points is a delta function. Values are cell
averages, so resolution is set by the spacing of `τ_capture`.

Keywords are the same as for `step_response`: `τ_sim` and `region`.
"""
function impulse_response(TMIversion, τ_capture; kwargs...)
    τ, edges = impulse_edges(τ_capture)       # validate before the expensive calculation
    D = step_response(TMIversion, edges; kwargs...)
    G = impulse_response(D)                    # times at cell midpoints
    return EvolvingField(G.tracer, G.γ, τ, G.name, G.longname, G.units)
end

"""
    impulse_response(func, TMIversion, τ_capture; τ_sim, region)

As `impulse_response(TMIversion, τ_capture)`, but a diagnostic `func(c::TMI.Field)` is
run on the step response at each cell edge and only its output is differenced and saved
(see `step_response(func, ...)`). Returns `(times, values)` with `times == τ_capture`.
"""
function impulse_response(func::Function, TMIversion, τ_capture; kwargs...)
    τ, edges = impulse_edges(τ_capture)
    tedge, D = step_response(func, TMIversion, edges; kwargs...)
    _, G = impulse_response(tedge, D)
    return τ, G
end

#function observe_stepresponse_exponential(L::T{Tf,Ti}, τ, locs, γ) where T where Tf where Ti
function observe_stepresponse_exponential(L, τ, locs, γ)
    nfield = size(L, 1)
    nobs = length(locs)
    w = Vector(undef,nobs)
    #w = Vector{SparseVector{Tf,Ti}}(undef,nobs)
    for i in eachindex(locs)
      w[i] = interpweights(locs[i], γ)[γ.wet]
    end
    return stepresponse_exponential(L, τ; eval_func = observe_fast, args = (Ref(w)))
end

function observe_fast(c::Vector, w::Vector)
    y = Vector{eltype(c)}(undef, length(w))
    for i in eachindex(w)
        y[i] = dot(c,w[i])
    end
    return y
end

function observe_stepresponse(L, τ, locs, γ; alg=:exponential)
    if alg == :exponential
        return observe_stepresponse_exponential(L, τ, locs, γ)
    else
        error("not implemented")
    end
end

function observe_stepresponse(L, τ, τs, locs, γ; alg=:exponential)
    if alg == :exponential

        # don't need to simulate for too long, shorten τs

        iend = findlast(x -> x < τ[end], τs)
        τshort = τs[begin:iend+1] # need one extra value for interpolation
        
        DS, τS = observe_stepresponse_exponential(L, τshort, locs, γ)

        # interpolate onto desired temporal grid
        itp = linear_interpolation(τS, DS)
        return itp.(τ), τ
    else
        error("not implemented")
    end
end

function observe_impulseresponse(L, τi, τs, locs, γ; alg = :exponential)
    D, τd = observe_stepresponse(L, τs, locs, γ; alg=alg)
    return impulse_response(τd, D, τi)
end


# function global_stepresponse_exponential(L, τ; eval_func = return_self, args = ())
  
#     !all(diff(τ) .> 0) && error("τ not monotonically increasing")
    
#     c = zeros(γ)
#     D = [eval_func(c,args...)]

#     # apply boundary conditions
#     c.tracer[γ.wet] = B*vec(b)

#     τ2 = collect(τ)
#     !iszero(first(τ2)) && pushfirst!(τ2, zero(eltype(τ2)))
    
#     for i in eachindex(τ2)
#         if i > 1
#             Δt = τ2[i] - τ2[i-1]
#             ctmp =  expv(Δt, L, vec(c))
#             #println(" max tracer ",maximum(ctmp))
#             #println(" mean tracer ",mean(ctmp))
#             c.tracer[γ.wet] = ctmp
#             push!(D, eval_func(c,args...))
#         end
#     end
#     return D, τ2
# end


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


# top-level algorithm
function globalmean_stepresponse(TMIversion::String;
                                 # region::String;
                                 τ=vcat(0:0.01:1.0,1.01:0.1:10,11:4000),
                                 τdirichlet=0.05,
                                 τmixedlayer=0.1,
                                 alg=:exponential)

    Ltot = circulation_matrix_with_surface_forcing(TMIversion,
        τmixedlayer,
        τdirichlet)

    if alg == :exponential
        return globalmean_stepresponse_exponential(Ltot, τ, γ)
    else
        error("not implemented")
    end
end

include("ordinary_differential_equations.jl")
include("exponential_utilities.jl")
include("vintages.jl")
include("age_distribution.jl")

end # module
