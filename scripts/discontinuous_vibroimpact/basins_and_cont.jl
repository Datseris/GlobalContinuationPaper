using DrWatson
@quickactivate "GlobalContinuationPaper"
include(srcdir("theme.jl"))
using Attractors
include("vibroimpact_def.jl")

ds = vibroimpact()
proj_var = [2, 3]
Tidx = 1 # index of period parameter
period = current_parameter(ds, Tidx)

# %% Test coexisting attractors first
x0_1 = [0.14, 0.01, 0.17, 0.0]
x0_2 = [-0.291398234484174, 0.138215082622575, -0.291398234484174, 0.0]
x0_3 = [-0.292496465841382, 0.200707505249419, -0.292496465841382, 0.0]

fig = Figure(size = (figwidth÷2, figheight))
ax = Axis(fig[1,1])
for (i, u) in enumerate([x0_1, x0_2, x0_3])
    reinit!(ds, u)
    X, t = trajectory(ds, 10period; Δt = period/100, Ttr = 10000period, save_idxs = [2,3])
    lines!(ax, X; linestyle = :solid, linewidth = 1, color = COLORS[i])
end

display(fig)

# %%
function vibroimpact_ics(N = 101)
    N = 101
    Xg = range(-1.0, 1.0, length = N)
    Yg = range(-2.0, 2.0, length = N)
    Zg = 0.0:0.0
    grid = (Zg, Xg, Yg, Zg)
    return ics_from_grid(grid)
end

function featurizer(A, t)
    x, y = A[:, 2], A[:, 3]
    return SVector(minimum(x), maximum(y))
end

ics = vibroimapct_ics()
threshold = 0.05
gconfig = GroupViaPairwiseComparison(; threshold, rescale_features = false)
bmap = AttractorsViaFeaturizing(ds, featurizer, gconfig;
    T = 10period, Ttr = 100period, Δt = period/100,
)

fs, labels = basins_fractions(bmap, ics)
attractors = extract_attractors(bmap)

# %% plot

fig = Figure()

axf = Axis(fig[1,0]; title = "features", xlabel = "Xmin", ylabel = "Vmax")
ax = Axis(fig[1,1]; title = "attractors", xlabel = "X", ylabel = "V" )

fatt = Dict(k => featurizer(A, 0) for (k, A) in attractors)

for k in sort(collect(keys(attractors)))
    scatterlines!(ax, attractors[k][:, proj_var]; color = Cycled(k), alpha = 0.5)
    scatter!(axf, fatt[k]; color = Cycled(k))
end
poly!(axf, Circle(Point2f(fatt[1]), threshold); color = (:red, 0.25), strokecolor = :red)

axb = Axis(fig[1,2]; title = "basins", xlabel = "X", ylabel = "V")
b = reshape(Int.(labels), length(Xg), length(Yg))
ukeys = sort!(unique(b))
cmap = cgrad([COLORS[k] for k in ukeys], length(ukeys); categorical = true)
heatmap!(axb, Xg, Yg, b;
    colormap = cmap,
    colorrange = (ukeys[1] - 0.5, ukeys[end] + 0.5),
)

display(fig)

# wsave(plotsdir("vibroimpact_basins"), fig)

# %% continuation
include(srcdir("drwatson_global_continuation.jl"))
ics = vibroimpact_ics(101)
periods = (71.8:0.05:73) ./ 19.4935886896179 # from Fig.5(b), in dimensionless.
featdist = (A, B) -> Euclidean()(featurizer(A, 0), featurizer(B, 0))
matcher = MatchBySSSetDistance(; distance = featdist)
ascm = AttractorSeedContinueMatch(StabilityMeasuresAccumulator(bmap), matcher)
pcurve = [Dict(Tidx => v) for v in periods]
path = datadir("vibroimpact")

quantifiers_cont, attractors_cont = drwatson_global_continuation(ascm, pcurve, ics; path)

# %% Plot fractions and attractors

fig = Figure(size = (figwidth÷2, 2figheight))

# plot attractors at quadstable regime
axa = Axis(fig[1,1]; xlabel = L"$x$ (mm)", ylabel = L"$v$ (mm/s)")
attractors = attractors_cont[10]
for k in sort(collect(keys(attractors)))
    x = attractors[k][:, 2]*7.45991837541
    y = attractors[k][:, 3]*382.685738074646
    scatterlines!(axa, x, y; color = Cycled(k), alpha = 0.5)
end
axa.xlabelpadding = -5
axa.ylabelpadding = -10

axs = axesgrid!(fig[2,1], 3, 1; sharex = true, xlabels = L"$T$ (ms)", ylabels = ["log(b%)", L"x_{min}", L"y_{max}",])

logbasin = map(d -> Dict(k => log(v) for (k, v) in d), quantifiers_cont["basin_fraction"])

tperiods = periods .* 19.4935886896179

plot_continuation_curves!(axs[1], logbasin, tperiods, add_legend = false)

plot_attractors_curves!(axs[2], attractors_cont, A -> minimum(A[:, 2])*7.45991837541, tperiods; add_legend = false)
plot_attractors_curves!(axs[3], attractors_cont, A -> maximum(A[:, 3])*382.685738074646, tperiods; add_legend = false)
axs[2].yticks = 0:0.4:0.8
label_axes!([axa, axs...])

display(fig)

wsave(papersdir("vibroimpact.png"), fig)
