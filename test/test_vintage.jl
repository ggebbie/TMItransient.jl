# very long test, do it offline

# offline complete test for vintage
# Online takes 3+ minutes and is too long for online.
# an abbreviated test is still included online just to see if it runs.
# Here, the test really makes sense when run to equilibrium.
using Revise
using Test
using TMItransient
using TMI

TMIversion = "modern_90x45x33_GH10_GH12"
#TMIversion = "modern_90x45x33_unpub12"

#useful for explicit functions
A, Alu, γ, TMIfile, L, B = config(TMIversion);
Lmix = mixedlayermatrix(A, γ, 0.05)
Ldir = dirichletmatrix(γ, 0.1)
Ltot = L + Lmix + Ldir

# compare g, g2 at N random points
N = 2

# get random locations that are wet (ocean)
locs = [wetlocation(γ) for i in 1:N]

#test: is the integral of ĝ equivalent to the output of the `meanage` function? (eqtn 2 of GH 2012) 
τs = vcat(0:0.01:1.0,1.01:0.1:10,11:4000)
τd = 0:4000

# compute step response as it's fundamental and other quantities can be derived.
@time D, τD = observe_stepresponse(
    Ltot, τd, τs, locs, γ, alg = :exponential)

vint =  zeros(length(locs))
for j in  eachindex(locs)
    Δ  = [D[i][j]  for  i  in  eachindex(D)]
    vint[j] = vintagedistribution(2015,2020,Δ,τD)
end

@test maximum(vint) ≤ 1.0

G, τG = impulseresponse(D, τD)
g = hcat(G...)
@test minimum(g) ≥ 0.0 # fails for MATLAB

g2 = vintagedistribution(TMIversion, γ, L, B, 2015, 2020)
@test maximum(g2) ≤ 1.0
#@test minimum(g) ≥ 0.0 # fails for Julia

y1 = observe(g,locs,γ)
y2 = observe(g2,locs,γ)

# formerly calculates relative difference between MATLAB and Julia computations
# now calculates relative difference between direct and indirect computations
for tt in 1:N
    @test 100*abs(y1[tt] - y2[tt])/(y1[tt] + y2[tt]) < 1.0 # percent
end
