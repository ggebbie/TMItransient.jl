# Offline test (not part of runtests.jl): accuracy of the steady-state-shift step
# response against the number of simulation steps, Krylov size `m` and `tol`.
# It takes about 15 minutes (the base run alone is about 2.5 minutes).
#
# The results are in the README ("Accuracy of the steady-state-shift step response").
# Run from the package root:
#   julia --project=. test/offline/step_response_accuracy.jl
#
# Reports (does not assert) the maximum difference, in the shifted field dx = x - xf,
# from a base run (500 steps, m = 100, tol = 1e-6) at several capture times.
using TMItransient, TMI, LinearAlgebra

TMIversion = "modern_90x45x33_GH10_GH12"
A, Alu, γ, TMIfile, L, B = config(TMIversion, compute_lu = true)
xf = watermassdistribution(TMIversion, Alu, :GLOBAL, γ)
L_interior, i_interior, i_surface = TMItransient.nonsingular_subset(L)
dx0 = vec(zeros(γ) - xf)[i_interior]      # initial anomaly: zero in the interior
println("n interior = ", length(i_interior)); flush(stdout)

τ_capture = [1.0, 10.0, 100.0, 500.0, 1000.0, 2000.0, 4000.0]
grid(n, tmax) = exp.(range(log(1.0), log(tmax + 1); length = n)) .- 1.0   # log-spaced simulation times

function run(n, m, tol)
    t = @elapsed(d = TMItransient.simulate_capture(L_interior, dx0, grid(n, 4000.0), τ_capture;
                                                   m = m, tol = tol))
    return d, t
end

base, t_base = run(500, 100, 1e-6)
println("base n=500 m=100 tol=1e-6: ", round(t_base, digits = 1), " s"); flush(stdout)
println("columns: max|difference vs base| at τ_capture = ", τ_capture)

for (n, m, tol) in [(1500, 100, 1e-8), (500, 200, 1e-8), (100, 100, 1e-6), (100, 200, 1e-6)]
    d, t = run(n, m, tol)
    errs = [norm(d[τ] - base[τ], Inf) for τ in τ_capture]
    println("n=$n m=$m tol=$tol time=", round(t, digits = 1), " s  ", join(round.(errs, sigdigits = 2), " "))
    flush(stdout)
end
