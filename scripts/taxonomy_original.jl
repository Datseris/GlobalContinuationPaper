# Model obtained from Fig 2C of the paper, from
# https://github.com/GuimAguade/A-taxonomy-of-MSS-in-complex-ecological-communities/blob/main/F2_heterogeneity.py
# translated to Julia and DynamicalSystems.jl
using DrWatson
@quickactivate "GlobalContinuationPaper"
using DynamicalSystems
include(srcdir("theme.jl"))

using Random
using LinearAlgebra
using Distributions
using OrdinaryDiffEqTsit5

mutable struct GenericEcosystemParams
    A::Matrix{Float64}
    B::Matrix{Float64}
    d::Vector{Float64}
    g::Vector{Float64}
    tmp1::Vector{Float64}
    tmp2::Vector{Float64}
    tmp3::Vector{Float64}
end

function eqs!(du, u, p::GenericEcosystemParams, t)
    @. p.tmp1 = u / (p.g + u)
    mul!(p.tmp2, p.A, p.tmp1)
    mul!(p.tmp3, p.B, u)
    @. du = u * p.tmp2 - p.d * u - u * p.tmp3
    EPS = 10.0^-20       # Threshold of extinction
    for i in eachindex(du)
        du[i] = u[i] < EPS ? 0.0 : du[i]
    end
    return nothing
end

reps = 100          # Number of initial conditions
SP = 20              # Number of species in the initial species pool

# Intraspecies parameters: d, g, Aii
meand = 0.1
meang = 1.0
meanAii = 0.5
meanBii = 0.1
vard = varg = varAii = varBii = 1.1

# Intra-species arrays:
d = rand(LogNormal(log(meand), log(vard)), SP)
g = rand(LogNormal(log(meang), log(varg)), SP)
Aii = rand(LogNormal(log(meanAii), log(varAii)), SP)
Bii = rand(LogNormal(log(meanBii), log(varBii)), SP)

var = 1.0000001 # log nearly 0
var = 1.15

# Admit weak interaction strengths that will become more and more heterogeneous
meanA = 0.1
meanB = 0.025
A = rand(LogNormal(log(meanA), log(var)), SP, SP)
B = rand(LogNormal(log(meanB), log(var)), SP, SP)
@inbounds for k in 1:SP
    A[k, k] = Aii[k]
    B[k, k] = Bii[k]
end

# Generate initial conditions
dirich = Dirichlet(fill(1.0, SP))
u0s = map(1:reps) do _
    vals = rand(dirich)
    width = rand() * SP
    x0 = vals .* width
end

# solve both via solve or via step
T = 10000.0
p = GenericEcosystemParams(A, B, d, g, zeros(SP), zeros(SP), zeros(SP))
ds = CoupledODEs(eqs!, zeros(SP), p)

endstates = map(u0s) do u0
    reinit!(ds, u0)
    step!(ds, T)
    # count(>(0.01), current_state(ds))
    copy(current_state(ds))
end

fig, ax, hmap = heatmap(stack(endstates))
ax.xlabel = "species"
ax.ylabel = "initial #"
Colorbar(fig[1,2], hmap; label = "abundancy")
fig