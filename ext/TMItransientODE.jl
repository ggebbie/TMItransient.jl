module TMItransientODE

# Optional extension: `alg = :qndf` for `TMItransient.step_response`.
# Loaded by `using OrdinaryDiffEqBDF` (or `using OrdinaryDiffEq`, which loads it).

using TMItransient
using OrdinaryDiffEqBDF
using LinearAlgebra: mul!

"""
    simulate_capture_ode(Val(:qndf), A, v, τ_capture; post = copy, reltol, abstol)

Solve `dw/dt = A w`, `w(0) = v`, with the adaptive, variable-order QNDF stiff solver
(sparse `A` is used as the Jacobian). The state `post(w)` is saved at each `τ_capture`
time; the solver chooses its own time steps, so `τ_sim` plays no role.
"""
function TMItransient.simulate_capture_ode(::Val{:qndf}, A, v, τ_capture;
                                           post = copy, reltol = 1e-6, abstol = 1e-9)

    τ_capture = sort!(unique(Float64.(τ_capture)))
    tend = last(τ_capture)

    f!(du, u, p, t) = mul!(du, A, u)                      # no allocation
    # The system is linear, so the exact Jacobian is A. It must be supplied: with only a
    # `jac_prototype` the solvers form the Jacobian numerically and return garbage here.
    jac!(J, u, p, t) = (copyto!(J, A); nothing)
    prob = ODEProblem(ODEFunction(f!; jac = jac!, jac_prototype = copy(A)), Float64.(v), (0.0, tend))
    integrator = init(prob, QNDF(); reltol, abstol, save_everystep = false)

    out = Dict{Float64,Any}()
    for t in τ_capture
        if t > integrator.t
            add_tstop!(integrator, t)
            while integrator.t < t
                step!(integrator)
            end
        end
        out[t] = post(integrator(t))       # interpolates if the solver stepped past t
    end

    @assert length(out) == length(τ_capture)
    return out
end

end # module
