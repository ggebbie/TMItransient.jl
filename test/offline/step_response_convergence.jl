# Offline test (not part of runtests.jl): convergence of the steady-state-shift step
# response with the Krylov size `m` and the tolerance `tol`, on a 100-step grid.
# It takes about 8 minutes (the reference run alone is about 3 minutes).
#
# The results are in the README ("Convergence test: tolerance and Krylov size").
# Run from the package root:
#   julia --project=. test/offline/step_response_convergence.jl
#
# Reports (does not assert) the maximum difference, in the shifted field dx = x - xf,
# from a reference run with m = 400 and tol = 1e-10, plus the 2-norm of the reference
# (which should decay monotonically).
using TMItransient, TMI, LinearAlgebra

TMIversion = "modern_90x45x33_GH10_GH12"
A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = true)
xf = watermassdistribution(TMIversion, Alu, :GLOBAL, γ)
L_interior, i_interior, i_surface = TMItransient.nonsingular_subset(L)
dx0 = vec(zeros(γ) - xf)[i_interior]      # initial anomaly: zero in the interior

τ_capture = [1.0, 10.0, 100.0, 500.0, 1000.0, 2000.0, 4000.0]
grid(n, tmax) = exp.(range(log(1.0), log(tmax + 1); length = n)) .- 1.0   # log-spaced simulation times

function run(n, m, tol)
    t = @elapsed(d = TMItransient.simulate_capture(L_interior, dx0, grid(n, 4000.0), τ_capture;
                                                   m = m, tol = tol))
    return d, t
end

ref, t_ref = run(100, 400, 1e-10)
println("reference m=400 tol=1e-10: ", round(t_ref, digits = 1), " s"); flush(stdout)
println("norm(dx) of the reference at τ_capture = ", τ_capture, ":")
println("  ", join([round(norm(ref[τ]), sigdigits = 3) for τ in τ_capture], " ")); flush(stdout)
println("columns: max|difference vs reference| at the same τ_capture")

for (m, tol) in [(200, 1e-6), (200, 1e-8), (200, 1e-10), (300, 1e-10)]
    d, t = run(100, m, tol)
    errs = [norm(d[τ] - ref[τ], Inf) for τ in τ_capture]
    println("m=$m tol=$tol time=", round(t, digits = 1), " s  ", join(round.(errs, sigdigits = 2), " "))
    flush(stdout)
end
