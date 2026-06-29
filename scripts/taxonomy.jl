# Model obtained from Fig 2C of the paper, from
# https://github.com/GuimAguade/A-taxonomy-of-MSS-in-complex-ecological-communities/blob/main/F2_heterogeneity.py
# translated to Julia and DynamicalSystems.jl
using DrWatson
@quickactivate "GlobalContinuationPaper"
using DynamicalSystems, ProgressMeter
include(srcdir("theme.jl"))
include(srcdir("predefined_systems.jl"))

reps = 1000    # Number of initial conditions

# Must break symmetry somehow
SP = 6

# oh this looks great, let's change the `meand` and `meanAii`, which do make
# sense as external parameters!!! Do `meanAii` 0.5:1.5 and `meand` 0.05:0.15
meanAii = 0.5
meand = 0.15
ds = taxonomy(; SP, deterministic = true, meanAii, meand)

# Generate initial conditions
dirich = Dirichlet(fill(1.0, SP))
u0s = map(1:reps) do _
    vals = rand(dirich)
    width = rand() * SP
    x0 = vals .* width
end

# solve both via solve or via step
T = 1000.0 # one can easily reduce this from 10000.0 in original paper to 1000

endstates = @showprogress map(u0s) do u0
    reinit!(ds, u0)
    step!(ds, T)
    # count(>(0.01), current_state(ds))
    copy(current_state(ds))
end

fig, axs = axesgrid(3, 1; size = (figwidth/2, 2figheight), sharex = true, xlabels = "species", ylabels = ["initial #", "survival %", "<abundancy>"])
hmap = heatmap!(axs[1], stack(endstates))

# add survivor proportion
survival_prop = vec(mean(stack(endstates) .> 0.01, dims=2))
scatterlines!(axs[2], 1:SP, survival_prop)
ylims!(axs[2], 0, 1)

scatterlines!(axs[3], 1:SP, vec(mean(stack(endstates); dims = 2)); color = Cycled(2),)
ylims!(axs[3], 0, nothing)

Colorbar(fig[0,:], hmap; label = L"abundancy, \; \bar{d} = %$(meand), \bar{a} = %$(meanAii)", vertical = false)
xlims!(axs[end], 0.5, SP+0.5)
display(fig)

wsave(plotsdir("taxonomy", "example_simulation.png"), fig)


# %% Attractor bmap
# grid = Tuple([range(0, 12; length = 21) for _ in 1:SP])
# bmap = AttractorsViaRecurrences(ds, grid; Ttr = 50, consecutive_recurrences = 1000)
# fs = basins_fractions(bmap, u0s)[1] # extreeeeme multistability even for only 6 species

featurizer(A, t) = A[end]
gconfig = GroupViaPairwiseComparison(; rescale_features = false)
bmap = AttractorsViaFeaturizing(ds, featurizer, gconfig; Ttr = 1000, T = 0, Δt = 1)
fs = basins_fractions(bmap, u0s)[1] # extreeeeme multistability even for only 6 species

# %% Continuation and aggregation
include(srcdir("hilbert_pcurve.jl"))
# Okay, so we now make continuation over meanAii and meand
# Then we aggregate per species for some randomly chosen species.
# We can also present two heatmap plots: number of attractors and total average abundance

# First step is to make the hilbert curve for meanA/d:
exponent = 6
config = @strdict exponent SP

function dataf(config)
    @unpack exponent = config

    pcurve_spec = [:meanAii => (0.5, 1.5, 2^exponent), :meand => (0.05, 0.15, 2^exponent)]
    pcurve_setup = hilbert_pcurve(pcurve_spec)

    # now use this to cast it into an actual parameter curve for the A matrix and d vector
    pcurve = map(pcurve_setup) do params
        # params is dictionary mapping parameter names to values
        A, B, d, g = taxonomy_generate_params(; SP, params...)
        return Dict(:A => A, :d => d)
    end

    # and we are done!!! Time for proper continuation
    ascm = AttractorSeedContinueMatch(bmap)
    fractions_cont, attractors_cont = global_continuation(ascm, pcurve, u0s)
    @strdict exponent fractions_cont attractors_cont pcurve_setup SP
end

data = produce_or_load(dataf, config, datadir("hilbert_continuation"); prefix = "multispecies")[1]

@unpack fractions_cont, attractors_cont, pcurve_setup = data


# %% Heatmaps

fig, axs = axesgrid(3, 2; size = (figwidth/2, 3figheight), sharey = true, sharex = true, xlabels = L"\bar{d}", ylabels = L"\bar{a}")

coords = [Point2f(p[:meand], p[:meanAii]) for p in pcurve_setup]
x = getindex.(pcurve_setup, :meand)
y = getindex.(pcurve_setup, :meanAii)

# panel one is the number of attractors
heatmap!(axs[1], x, y, length.(fractions_cont); colormap = :navia)
axs[1].title = "# of attractors"

# prior
axs[3].title = "prior"

gaussian(A, d) = exp(-(A - 1)^2/(0.1) - (d - 0.1)^2/0.0025)

drange = sort!(unique(x))
Arange = sort!(unique(y))
prior = gaussian.(Arange, drange')
prior ./= sum(prior)
posterior = copy(prior)

function recast_to_matrix(alive_fraction, x, y) # needed later in bayesian inference
    result = zeros(length(Arange), length(drange))
    for k in eachindex(alive_fraction)
        i = findfirst(isequal(x[k]), drange)
        j = findfirst(isequal(y[k]), Arange)
        result[i, j] = alive_fraction[k]
    end
    return result
end


distribution_max = 0.001
heatmap!(axs[3], drange, Arange, prior; colormap = :lajolla, colorrange = (0,distribution_max))

# updated via bayesian inference
axs[6].title = "posterior"

# species x/y/z aggregated fraction
chosen_species = [2, 3, 6]
axes_idxs = [2, 4, 5]

for i in 1:3
    s = chosen_species[i]
    ax = axs[axes_idxs[i]]
    ax.title = "alive fraction, i = $(s)"
    isextinct(A) = SVector(float(A[end, s] < 0.001)) # extinction threshold
    gconfig_extinct = GroupViaPairwiseComparison(; threshold = 0.5, rescale_features = false)

    aggregated_fractions, aggregated_info = aggregate_attractor_fractions(
        fractions_cont, attractors_cont, isextinct, gconfig_extinct,
    )

    # all good but now we have to find the key of extinct and get alive probability...
    extinction_idx = findfirst(p -> only(p) > 0.5, aggregated_info)
    alive_idx = extinction_idx == 1 ? 2 : 1
    # note that alive attractor may not exist at all, hence the `get` usage
    alive_fraction = get.(aggregated_fractions, alive_idx, 0)

    heatmap!(ax, x, y, alive_fraction; colormap = :devon, colorrange = (0, 1))

    # recast alive fraction to matrix form
    alive_prob = recast_to_matrix(alive_fraction, x, y)

    # Bayesian inference update
    posterior .= alive_prob .* prior
    posterior ./= sum(posterior)
    prior .= posterior # update for the next observed species.
end

heatmap!(axs[6], drange, Arange, posterior; colormap = :lajolla, colorrange = (0,distribution_max))


# final decor stuff
label_axes!(axs; transpose = true, add_box = true)

# colorbars
attractors_range = extrema(length.(fractions_cont))
cb = Colorbar(fig[1,3]; colormap =  :navia, colorrange = attractors_range)
cb.ticks = range(attractors_range...; step = 20)
Colorbar(fig[2,3]; colormap = :devon, colorrange = (0, 1))
cb = Colorbar(fig[3,3]; colormap = :lajolla, colorrange = (0,distribution_max))
cb.ticks = ([0, distribution_max], ["0", "a.u."])

fig


# %%

wsave(papersdir("parameter_inference.png"), fig)

# %% horizontally formatted plot
fig, axs = axesgrid(2, 3; figure_padding = 5, size = (2figwidth/3, 1.75figheight), sharey = true, sharex = true, xlabels = L"\bar{d}", ylabels = L"\bar{a}")

# panel one is the number of attractors
heatmap!(axs[2], x, y, length.(fractions_cont); colormap = :navia)
axs[2].title = "# of attractors"

# prior
prior = gaussian.(Arange, drange')
prior ./= sum(prior)
posterior = copy(prior)

axs[4].title = "prior"
heatmap!(axs[4], drange, Arange, prior; colormap = :lajolla, colorrange = (0,distribution_max))

# updated via bayesian inference
axs[6].title = "posterior"

axes_idxs = [1, 3, 5]

for i in 1:3
    s = chosen_species[i]
    ax = axs[axes_idxs[i]]
    ax.title = "alive fraction, i = $(s)"
    isextinct(A) = SVector(float(A[end, s] < 0.001)) # extinction threshold
    gconfig_extinct = GroupViaPairwiseComparison(; threshold = 0.5, rescale_features = false)

    aggregated_fractions, aggregated_info = aggregate_attractor_fractions(
        fractions_cont, attractors_cont, isextinct, gconfig_extinct,
    )

    # all good but now we have to find the key of extinct and get alive probability...
    extinction_idx = findfirst(p -> only(p) > 0.5, aggregated_info)
    alive_idx = extinction_idx == 1 ? 2 : 1
    # note that alive attractor may not exist at all, hence the `get` usage
    alive_fraction = get.(aggregated_fractions, alive_idx, 0)

    heatmap!(ax, x, y, alive_fraction; colormap = :devon, colorrange = (0, 1))

    # recast alive fraction to matrix form
    alive_prob = recast_to_matrix(alive_fraction, x, y)

    # Bayesian inference update
    posterior .= alive_prob .* prior
    posterior ./= sum(posterior)
    prior .= posterior # update for the next observed species.
end

heatmap!(axs[6], drange, Arange, posterior; colormap = :lajolla, colorrange = (0,distribution_max))


# final decor stuff
# colorbars
# attractors_range = extrema(length.(fractions_cont))
textbox!(axs[2], "min: 3, max: 63")
# cb = Colorbar(fig[1,3]; colormap =  :navia, colorrange = attractors_range)
# cb.ticks = range(attractors_range...; step = 20)
Colorbar(fig[1,4]; colormap = :devon, colorrange = (0, 1))
cb = Colorbar(fig[2,4]; colormap = :lajolla, colorrange = (0,distribution_max))
cb.ticks = ([0, distribution_max], ["0", "a.u."])

rowgap!(fig.layout, 5)

paper_fig_title!(fig, "parameter Bayesian inference\nusing aggregated basin fraction")
# wsave(papersdir("parameter_inference_horizontal.png"), fig)
# negate_remove_bg(papersdir("parameter_inference_horizontal.png"))

display(fig)