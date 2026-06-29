using DrWatson
@quickactivate "GlobalContinuationPaper"
include(srcdir("theme.jl"))
include(srcdir("predefined_systems.jl"))
using DynamicalSystems

D = 0.1
P0 = 1.0
α0 = 0.2
ds = power_grid(:ring; D, P0, α0)
N = dimension(ds)÷2

traj, tvec = trajectory(ds, 1000.0; Δt = 1, container = Vector)

# Extract frequencies
u_sync = traj[end]
ω_traj = traj[:, N+1:2N]
ω_end = ω_traj[end]
deviations = abs.(ω_end .- mean(ω_end))

ics = powergrid_perturbations(u_sync, 100)
featurizer, gconfig, label_to_type = powergrid_featurize_group(N; D, P0)

bmap = AttractorsViaFeaturizing(ds, featurizer, gconfig; Ttr = 200)
features = extract_features(bmap, ics)
labels = group_features(features, gconfig)
fs = basins_fractions(labels)
fs = Dict(label_to_type[l] => v for (l, v) in fs)

# fantastic. We get pretty much spot-on results as in Fig. 3b of the paper!

# %% Now to do the continuation!
# We actually want to simplify the continuation substantially:
# we do not want any matching, and we also do not want seeding.

include(srcdir("drwatson_global_continuation.jl"))
accumulator = StabilityMeasuresAccumulator(bmap)
matcher = DontMatch()
ascm = AttractorSeedContinueMatch(accumulator, matcher; seeding = A -> [], )
pcurve = [Dict(:α => v) for v in 0:0.025:0.3]
path = datadir("power_grid")
quantifiers_cont, attractors_cont = drwatson_global_continuation(ascm, pcurve, ics; path)


# %% plotty
pvalues = getindex.(pcurve, :α)
fig = plot_continuation_curves(quantifiers_cont["basin_fraction"], pvalues; labels = label_to_type,
axislegend_kwargs = (backgroundcolor = (:white, 0.75),))
ax = content(fig[1,1])
resize!(fig, figwidth÷2, figheight)
ax.xlabel = L"\alpha"
ax.xlabelpadding = -10
ax.ylabel = "ASBS [≈ basin %]"
# paper_fig_title!(fig, "lossy power grid with complex global bifurcations")
display(fig)
wsave(papersdir("lossy_network.png"), fig)
