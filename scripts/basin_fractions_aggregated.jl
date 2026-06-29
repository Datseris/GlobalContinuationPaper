using DrWatson
@quickactivate "GlobalContinuationPaper"
using DynamicalSystems
include(srcdir("theme.jl"))
include(joinpath(@__DIR__, "competitiondynamics.jl"))

# Define competition dynamics model
N = samples_per_parameter = 1000
P = total_parameter_values = 101

ds = competition_dynamics("extra")

# This dynamical system needs a special grid that becomes denser towards zero, because
xg = range(0, 60; length = 100)
power = 0.25
transformation(x) = x^(power)
xgt = range(0, xg[end]^(power); length = length(xg)) .^ (1/power)
grid = ntuple(x -> xg, 8)
gridt = ntuple(x -> xgt, 8)
pidx = :D
prange = range(0.2, 0.3; length = P)
pcurve = [Dict(pidx => p) for p in prange]
set_parameter!(ds, pidx, prange[1])
sampler, = statespace_sampler(grid, rand(Int))

# Instead of using an uneven grid I can also use a projected dynamical system.
# which would be faster...?

# Test trajectories

# I've noticed that some trajectories have immensely long convergence times, like 1000 or more.
# The typical oscillation period is rather small in contrast, about 10-20.
D = 0.3
set_parameter!(ds, :D, D)
set_parameter!(ds, :ms, fill(D, dimension(ds) - 3))

N = 12
fig, axs = axesgrid(N, 1; size = (figwidth, figheight*4), sharex = true, titles = "Test initial conditions for D = $(D)", sharey = true, ylabels = L"g(x)")

T = 2000

for i in 1:N
    u0 = sampler()
    X, t = trajectory(ds, T, u0; Ttr = 0, Δt = 1)
    for j in 1:dimension(ds)
        # lines!(axs[i], transformation.(X[:, j]); linewidth = 2)
        lines!(axs[i], X[:, j]; linewidth = 3)
    end
end
xlims!(axs[end], 0, T)
# ylims!.(axs, 0, 3)
fig

# %% Continuation
reset_mapper!(bmap)
bmap = AttractorsViaRecurrences(ds, gridt;
    consecutive_recurrences = 300, consecutive_attractor_steps = 10,
    Ttr = 200,
    Δt = 1.0,
)
fs = basins_fractions(bmap, sampler; N = 100)
attractors = extract_attractors(bmap)

# plot attractors
fig = Figure()

for i in keys(attractors)
    ax = Axis3(fig[1, i])
    lines!(ax, X[:, 1:3]; linewidth = 1, color = Cycled(i))
end

fig

# %% Drwatson version with seeding


# inputs
acsm
pcurve
ics = sampler

# keywords
prefix = "multistability_quantification"
filename = config -> savename(config; sigdigits = 8)
path = datadir("competition_dynamics")
kw = NamedTuple()

# starting setup:
accumulator = acsm.bmap
prev_attractors = Dict()
fractions_cont = Dict[]
attractors_cont = Dict[]
quantifiers_cont = Dict[]

using ProgressMeter

# @showprogress showspeed=true for p in pcurve
for p in pcurve
    # closure function re-defined all the time for produce_or_load
    function continuation_step(p::Dict)
        set_parameters!(Attractors.referenced_dynamical_system(accumulator), p)
        reset_mapper!(accumulator)
        fs = if Attractors.allows_mapper_u0(accumulator)
            Attractors.seed_attractors_to_fractions_individual(accumulator, prev_attractors, ics, N, acsm.seeding)
        else
            Attractors.seed_attractors_to_fractions_grouped(accumulator, prev_attractors, ics, N, acsm.seeding, p)
        end
        attractors = deepcopy(extract_attractors(accumulator))
        quantifiers = finalize_accumulator()
        data = @dict attractors fs quantifiers p
        return merge(data, p)
    end

    data = produce_or_load(continuation_step, p, path; filename, verbose = false, kw...)
    prev_attractors = data[:attractors]
    push!(attractors_cont, prev_attractors)
    push!(fractions_cont, data[:fs])
    push!(quantifiers_cont, data[:quantifiers])
end

# matching now
rmaps = match_sequentially!(
    attractors_cont, acsm.matcher; pcurve, ds = referenced_dynamical_system(bmap)
)
match_sequentially!(fractions_cont, rmaps)
for i in 2:length(pcurve)
    for dict in values(quantifiers_cont[i])
        swap_dict_keys!(dict, rmaps[i - 1])
    end
end
transposed = accumulator_continuation_output(quantifiers_cont)

return transposed, attractors_cont



# %% save

data = @dict(fractions_curves, attractors_info, pidx, prange)
wsave(datadir("competition_dynamics.jld2"), data)

# %% load

data = load()
@unpack fractions_curves, attractors_info, pidx, prange = data


# %%