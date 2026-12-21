# offline complete test for mean age
# mean age takes 3+ minutes and is too long for online.
# an abbreviated test is still included online just to see if it runs.
# Here, the test really makes sense when run to equilibrium.
using Revise
using Test
using TMItransient
using TMI
    

# compare g, g2 at N random points
N = 2
# get random locations that are wet (ocean)
locs = [wetlocation(γ) for i in 1:N]

#test: is the integral of ĝ equivalent to the output of the `meanage` function? (eqtn 2 of GH 2012) 
τs = vcat(0:0.01:1.0,1.01:0.1:10,11:4000)
τi = 0:4000

@time G, τG = observe_impulseresponse(
    Ltot, τi, τs, locs, γ, alg = :exponential)

# # QNDF: 90 seconds for 100, 98 seconds for 2000, 106 for 10k 
# # exponential: 167 sec for 4k

# uses locs from top-level scope
a_obs = observe(meanage(TMIversion, Alu, γ), locs, γ)
println("Equilbrium inversion for mean age at sites ",a_obs)
g = hcat(G...)
a = [cumsum(g[i, :] .* τG)[end] for i in 1:2]
acorrection = [(1 - sum(g[i,:])) * τG[end] for i in 1:2]
println("Transiently simulated mean age at sites ",a + acorrection)
atol = 10
denom = abs.(a + acorrection + a_obs)./2
replace!(x -> x< atol ? atol : x, denom)
relative_error = 100*abs.(a + acorrection - a_obs)./denom
@test all(relative_error .< 5) # relative error less than 5 percent?
println("percent relative error ",relative_error)
