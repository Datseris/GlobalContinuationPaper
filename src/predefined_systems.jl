using Random
using LinearAlgebra
using Distributions

###########################################################################################
# Taxonomy
###########################################################################################
mutable struct TaxonomyParams
    A::Matrix{Float64}
    B::Matrix{Float64}
    d::Vector{Float64}
    g::Vector{Float64}
    tmp1::Vector{Float64}
    tmp2::Vector{Float64}
    tmp3::Vector{Float64}
end

function taxonomy_rule!(du, u, p::TaxonomyParams, t)
    @. p.tmp1 = u / (p.g + u)
    mul!(p.tmp2, p.A, p.tmp1)
    mul!(p.tmp3, p.B, u)
    @. du = u * p.tmp2 - p.d * u - u * p.tmp3
    EPS = eps(eltype(u))
    for i in eachindex(du)
        du[i] = u[i] < EPS ? 0.0 : du[i]
    end
    return nothing
end

function taxonomy(;SP = 20, kw...)
    A, B, d, g = taxonomy_generate_params(; SP, kw...)
    p = TaxonomyParams(A, B, d, g, zeros(SP), zeros(SP), zeros(SP))
    return CoupledODEs(taxonomy_rule!, zeros(SP), p)
end

function taxonomy_generate_params(;
        SP,
        meanAii = 0.5,
        meanBii = 0.1,
        meanA = 0.1,
        meanB = 0.025,
        meand = 0.1,
        meang = 1.0,
        deterministic = false,
        var = deterministic ? 1.0 : 1.15,
        vard = var,
        varg = var,
        varAii = var,
        varBii = var,
        varA = var,
        varB = var,
    )

    d = rand(LogNormal(log(meand), log(vard)), SP)
    g = rand(LogNormal(log(meang), log(varg)), SP)
    Aii = rand(LogNormal(log(meanAii), log(varAii)), SP)
    Bii = rand(LogNormal(log(meanBii), log(varBii)), SP)
    A = rand(LogNormal(log(meanA), log(varA)), SP, SP)
    B = rand(LogNormal(log(meanB), log(varB)), SP, SP)

    if deterministic
        for i in 1:SP
            d[i] = (1 + (i - SP/2)/SP)*meand
            g[i] = (1 + (i - SP/2)/SP)*meang
            Aii[i] = (1 + (i - SP/2)/SP)*meanAii
            Bii[i] = (1 + (i - SP/2)/SP)*meanBii
            for j in 1:SP
                j == i && continue
                A[i, j] = meanA
                B[i, j] = meanB
            end
        end
    end

    @inbounds for k in 1:SP
        A[k, k] = Aii[k]
        B[k, k] = Bii[k]
    end

    return A, B, d, g
end


###########################################################################################
# Power grid
###########################################################################################
# Model made from https://www.nature.com/articles/s41467-020-14417-7 with
# the help of ChatGPT-5.3-Codex
using Statistics: mean

mutable struct PowerGridParameters
    P::Vector{Float64}
    D::Float64
    K0::Float64
    K::Vector{Vector{Float64}}
    α::Float64
    sinα::Float64
    neighbors::Vector{Vector{Int}}
end

function power_grid!(du, u, p::PowerGridParameters, t)
    N = length(p.P)
    φ = @view u[1:N]
    ω = @view u[N+1:2N]
    dφ = @view du[1:N]
    dω = @view du[N+1:2N]

    @inbounds dφ .= ω
    @inbounds for i in 1:N
        coupling = 0.0
        js = p.neighbors[i]
        Ks = p.K[i]

        for k in eachindex(js)
            j = js[k]
            coupling += p.K0 * Ks[k] * (p.sinα + sin(φ[i] - φ[j] - p.α))
        end
        dω[i] = p.P[i] - p.D*ω[i] - coupling
    end
    return nothing
end

function power_grid(grid = :ring; N = 236, P0 = 1.0, K0 = 6.0, α0 = 0.24, D = 0.1)
    if grid == :ring
        neighbors, K = ring_neighbors(N)
    elseif grid == :sweden
        neighbors, K = sparse_sweden_grid_neighbors(; N)
    end

    P = [isodd(i) ? P0 : -P0 for i in 1:N]
    P .-= mean(P)

    p = PowerGridParameters(
        P, D, K0, K, α0, sin(α0), neighbors,
    )

    u0 = vcat(0.0 .* randn(N), zeros(N))
    ds = CoupledODEs(power_grid!, u0, p)
    return ds
end

function ring_neighbors(N)
    neighbors = [Int[] for _ in 1:N]
    K = [Float64[] for _ in 1:N]
    for i in 1:N
        for j in (
                mod1(i-2, N),
                mod1(i-1, N),
                mod1(i+1, N),
                mod1(i+2, N)
            )
            push!(neighbors[i], j)
            push!(K[i], 1.0)
        end
    end
    return neighbors, K
end


# ============================================================
# Scandinavian-like sparse transmission grid made by ChatGPT
#
# Inspired by:
#   n = 236 nodes
#   m = 320 edges
#   mean degree ≈ 2.7
#
# This is NOT the exact ENTSO-E topology from the paper,
# but a geographically embedded sparse transmission graph
# with similar structural properties.
# ============================================================
function sparse_sweden_grid_neighbors(; N = 236, M = 320, seed = 42)
    max_edges = N * (N - 1) ÷ 2
    M <= max_edges || error("M = $M exceeds the maximum number of undirected edges ($max_edges) for N = $N")
    Random.seed!(seed)

    # Build sparse transmission-like graph using
    # Random geographic embedding
    # Strategy:
    # 1. Start with minimum spanning structure
    #    to ensure connectivity.
    # 2. Add mostly short-distance edges.
    # 3. Occasionally add longer redundancy links.

    coords = rand(N, 2)
    function euclidean(i, j)
        dx = coords[i,1] - coords[j,1]
        dy = coords[i,2] - coords[j,2]
        return sqrt(dx^2 + dy^2)
    end

    neighbors = [Int[] for _ in 1:N]
    K = [Float64[] for _ in 1:N]
    has_edge = falses(N, N)

    function add_undirected_edge!(i, j)
        if i == j || has_edge[i, j]
            return false
        end
        kij = exp(-3 * euclidean(i, j))
        push!(neighbors[i], j)
        push!(K[i], kij)
        push!(neighbors[j], i)
        push!(K[j], kij)
        has_edge[i, j] = true
        has_edge[j, i] = true
        return true
    end

    edge_count = 0

    # Step 1: minimum spanning structure
    for i in 1:N
        dmin = Inf
        nearest = 0
        for j in 1:N
            i == j && continue
            d = euclidean(i, j)
            if d < dmin
                dmin = d
                nearest = j
            end
        end
        edge_count += add_undirected_edge!(i, nearest) ? 1 : 0
    end

    # Step 2: add additional sparse edges
    while edge_count < M
        i = rand(1:N)

        # distance-biased target selection
        candidates = Int[]
        weights = Float64[]
        total_weight = 0.0

        for j in 1:N
            if i != j && !has_edge[i, j]
                d = euclidean(i, j)
                # mostly local edges
                # occasional long-range links
                w = exp(-8 * d) + 0.02
                push!(candidates, j)
                push!(weights, w)
                total_weight += w
            end
        end

        isempty(candidates) && continue

        threshold = rand() * total_weight
        cumulative = 0.0
        choice_idx = length(candidates)
        @inbounds for idx in eachindex(weights)
            cumulative += weights[idx]
            if cumulative >= threshold
                choice_idx = idx
                break
            end
        end
        j = candidates[choice_idx]

        edge_count += add_undirected_edge!(i, j) ? 1 : 0
    end
    return neighbors, K
end


function powergrid_perturbations(u_sync, npert = 1000)
    # Following the paper:
    # Δω_i ∈ [-10, 10]
    # Δφ_i ∈ [-π, π]
    # applied to one randomly chosen node
    # around the synchronized state `u_sync`
    perturbations = Vector{typeof(u_sync)}(undef, npert)
    Random.seed!(1)
    for k in 1:npert
        u = copy(u_sync)
        # choose perturbed node
        i = rand(1:N)
        # phase perturbation
        u[i] += rand(-π:0.001:π)
        # frequency perturbation
        u[N+i] += rand()*20 - 10
        perturbations[k] = u
    end
    push!(perturbations, copy(u_sync))
    return perturbations
end

function powergrid_featurize_group(N;
        D = 0.1,
        P0 = 1.0,
        sync_tol_multiplier = 1e-2,
        solitary_tol = 1e-2
    )

    type_to_values = Dict(
        :Sync => SVector(1),
        :Other => SVector(2),
        :ExoticOneSolitary => SVector(3),
        :OneSolitary => SVector(4),
        :ExoticComposite => SVector(5),
        :Composite => SVector(6),
    )
    templates = sort!(collect(values(type_to_values)))
    label_to_type = Dict(Int(only(v)) => k for (k, v) in type_to_values)

    P = [isodd(i) ? P0 : -P0 for i in 1:N]
    P .-= mean(P)

    function featurizer(traj, tvec)
        ω_traj = traj[:, N+1:2N]
        ω_mean_asymptotic = only(mean(ω_traj; dims=1))
        sync_freq = median(ω_mean_asymptotic)
        ω_lc = P ./ D # as in paper; uncoupled limit-cycle frequency

        solitary = Int[]
        exotic = Int[]
        for i in 1:N
            if abs(ω_mean_asymptotic[i] - sync_freq) > solitary_tol
                push!(solitary, i)
                if sign(ω_mean_asymptotic[i]) != sign(ω_lc[i])
                    push!(exotic, i)
                end
            end
        end

        nsol = length(solitary)
        nex = length(exotic)
        sync_tol = sync_tol_multiplier * maximum(abs.(ω_mean_asymptotic))

        type = if nsol == 0
            maximum(abs.(ω_mean_asymptotic .- sync_freq)) < sync_tol ? :Sync : :Other
        elseif nsol == 1
            nex == 1 ? :ExoticOneSolitary : :OneSolitary
        else
            nex > 0 ? :ExoticComposite : :Composite
        end
        return type_to_values[type]
    end

    gconfig = GroupViaNearestFeature(templates; use_svector = false)

    return featurizer, gconfig, label_to_type
end