using DrWatson
@quickactivate "GlobalContinuationPaper"
include(srcdir("theme.jl"))
include(srcdir("hilbert_pcurve.jl"))
using Attractors
using Statistics: mean


# Apply now to the predator prey! First create the basins
function predator_prey_hollingIII_alle(u, p, t)
    @unpack A, B, C, D, E = p
    x, y = u
    common = x^2/(A*x^2 + B*x + 1)
    dx = x*(1 - x)*(x - E) - common*y
    dy = y*(C*common - D)
    return SVector(dx, dy)
end

p0 = Dict("A" => 2.0551, "B" => −2.6, "C" => 0.4, "D" => 1.0, "E" => 0.4)
diffeq = (abstol = 1e-9, rtol = 1e-9)
u0 = SVector(0.5, 0.5)
ppha = CoupledODEs(predator_prey_hollingIII_alle, u0, deepcopy(p0); diffeq)

const xmax = 1.0 # define them as constants for faster code!
const ymax = 0.05
gridlen = 101
xg = range(0.001, xmax; length = gridlen)
yg = range(0.001, ymax; length = gridlen)
grid = (xg, yg)
plotgrid = (range(0, xmax; length = gridlen), range(0, ymax; length = gridlen))

using Statistics: mean, std
function featurizer_ppha(A, t)
    return SVector(mean(A[:, 1]), mean(A[:, 2])/ymax)
end
gconfig = GroupViaPairwiseComparison(; rescale_features = false, threshold = 0.25)
bmap = AttractorsViaFeaturizing(ppha, featurizer_ppha, gconfig; Ttr = 1000, T = 200.0, Δt = 1.0)

basinsplot, attractorsplot = basins_of_attraction(bmap, grid; show_progress = false)
attractorsplot = deepcopy(attractorsplot)

fig = heatmap_basins_attractors(plotgrid, basinsplot, attractorsplot;
    sckwargs = (strokewidth = 1.5, markersize = 20, strokecolor = :white, overdraw = true),
    add_legend = true,
)

ax = content(fig[1,1])

resize!(fig, figwidth÷3, figheight)

fig


# %% Perform the actual magic! First the sparse version:
gridlen = 11
xg = range(0.01, 1.1; length = gridlen)
yg = range(0.001, 0.1; length = gridlen)
ics = [[x, y] for x in xg for y in yg]

pcurve_spec = ["C" => (0.35, 0.45, 2^7), "E" => (0.3, 0.5, 2^7)]
pcurve_sparse = hilbert_pcurve(pcurve_spec)

matcher = MatchBySSSetDistance(use_vanished = false)
gca = AttractorSeedContinueMatch(bmap)

fractions_cont_sparse, attractors_cont_sparse = global_continuation(gca, pcurve_sparse, ics)

# %% Perform a higher density continuation
filename = datadir("hilbert_continuation", "predprey_dense.jld2")

function ppha_set_distance(A, B)
    a = mean(A)
    b = mean(B)
    return ppha_distance(a, b)
end
ppha_distance(a, b = [0, 0]) = sqrt((a[1]-b[1])^2 + ((a[2] - b[2])/ymax)^2)

if !(isfile(filename))
    pcurve_spec = ["C" => (0.35, 0.45, 2^6), "E" => (0.3, 0.5, 2^6)]
    pcurve = hilbert_pcurve(pcurve_spec)

    accumulator = StabilityMeasuresAccumulator(bmap; distance = ppha_set_distance)
    matcher = MatchBySSSetDistance(use_vanished = true)
    gca = AttractorSeedContinueMatch(accumulator)
    quantifiers_cont, attractors_cont = global_continuation(gca, pcurve, ics);

    data = @strdict pcurve quantifiers_cont attractors_cont
    wsave(filename, data)
else
    data = wload(filename)
    @unpack pcurve, quantifiers_cont, attractors_cont = data
end 

    
#! for 2^7 points each parameter: 135.574 s (18651245813 allocations: 431.43 GiB
#! for 2^6 points each parameter:  33.733 s (4665232230 allocations: 107.91 GiB)
#! for 2^4 points each parameter: 2.359 s (292442605 allocations: 6.77 GiB)
# %% Compose final figure
fractions_cont = quantifiers_cont["basin_fraction"]
mcs_cont = quantifiers_cont["minimal_critical_shock_magnitude"]

# panel 1: basins
fig = Figure(figure_padding = 5, size = (figwidth, figheight))

ax = Axis(fig[1,1])
heatmap_basins_attractors!(ax, plotgrid, basinsplot, attractorsplot;
    sckwargs = (strokewidth = 1.5, markersize = 15, strokecolor = :white, overdraw = true),
    add_legend = false,
)

ax.title = "a: basins of attraction"
ax.xlabel = "prey population (a.u.)"
ax.ylabel = "predator pop. (a.u.)"
ax.yticks = ([0, 0.025, 0.05], string.([0, 0.5, 1.0]))
axislegend(ax, L"A_j"; position = :lt, backgroundcolor = (:white, 0.9), patchlabelgap = -5)

# overplot minimal critical shock
set_parameters!(ppha, p0)
mfsmapper = AttractorsViaProximity(ppha, attractorsplot)
center = mean(attractorsplot[3])
search_area = [(-xmax, xmax), (-ymax, ymax)]
mcsalgo = MCSBlackBoxOptim(guess = [-0.1, 0])
mcs = minimal_critical_shock(mfsmapper, center, search_area, mcsalgo; metric = ppha_distance)
arrows2d!(ax, [center], [mcs]; color = :red)

# Panel 2: hilbert
using Statistics: std
xstd(A) = std(A[:, 1])
function limit_cycle_color(attractors)
    return max(xstd.(values(attractors))...)
end
function has_coexistence(attractors)
    any(A -> mean(A[:, 1]) * mean(A[:, 2]) > 1e-6,
    values(attractors))
end

color = [limit_cycle_color(a) for a in attractors_cont_sparse]
color[color .< 0.01] .= 0
marker = [MARKERS[has_coexistence(a) + 2] for a in attractors_cont_sparse]
coords = [Point2f(p["C"], p["E"]) for p in pcurve_sparse]

ax2 = Axis(fig[1,2])
lines!(ax2, coords; linewidth = 1.0, color = :black, linestyle = :dash, )
scatter!(ax2, coords; strokewidth = 1.0, colorrange = (0.001, 0.16), strokecolor = :black, marker, color,  markersize = 15, lowclip = (:white, 1))

ax2.xlabel = "parameter C"
ax2.ylabel = "parameter E"
ax2.title = "b: hilbert continuation"

ax2.xgridvisible = false
ax2.ygridvisible = false
# scatter!(ax2, 0.4, 0.4; marker = :rect, color = :blue)

leg = Legend(fig[1,2],
    [MarkerElement(color = :black, markersize = 15, marker = MARKERS[i]) for i in 2:3],
    ["no", "yes"], L"has $A_3$"; halign = :left, valign = :top, nbanks = 1, tellwidth = false,
    margin = (6, 6, 6, 6), backgroundcolor = (:white, 0.9), patchlabelgap = -5,
)

# Panel 3: heatmap of any property (here same as panel 2 color)
color = [limit_cycle_color(a) for a in attractors_cont]
color[color .< 0.01] .= 0

# we need to do some reshaping now!
# NOTE: THIS WONT WORK IF I RERUN THE CODE, NO PCURVE CONTAINS DICTS!!!
p1coords = [p[1][2] for p in pcurve]
p2coords = [p[2][2] for p in pcurve]

ax3 = Axis(fig[1,3])
heatmap!(ax3, p1coords, p2coords, color; colorrange = (0.001, 0.16), lowclip = (:white, 0))
ax3.xlabel = "parameter C"
ax3.title = "c: limit cycle x st.dev."
ax3.xgridvisible = false
ax3.ygridvisible = false

# cb = Colorbar(fig[1,4]; colorrange = (0, 0.16), label = "limit cycle x-std", lowclip = (:white, 0))
# cb.ticks = 0:0.04:0.16

# middle inner right
cb = Colorbar(fig[1, 3]; colorrange = (0, 0.16), lowclip = (:white, 1),
    labelpadding = 5,
    tellheight = false, tellwidth = false, ticklabelsize = 16,
    width = Relative(0.8), height = 10,
    halign = :center, valign = 0.95, vertical = false,
    flipaxis = false
)

ax4 = Axis(fig[1, 4])

function mcs_of_coexistence(mcs::Dict)
    kk = sort!(collect(keys(mcs)))
    i = findall(>(2), kk)
    isempty(i) && return NaN
    return mean(mcs[kk[j]] for j in i)
end

quantifier_color = mcs_of_coexistence.(mcs_cont)
hmap = heatmap!(ax4, p1coords, p2coords, quantifier_color; colormap = :grays, )
ax4.xlabel = "parameter C"
ax4.title = "d: MCS for A₃"

cb2 = Colorbar(fig[1, 4], hmap;
    labelpadding = 5,
    tellheight = false, tellwidth = false, ticklabelsize = 16,
    width = Relative(0.8), height = 10,
    halign = :center, valign = 0.95, vertical = false,
    flipaxis = false
)
cb2.ticklabelcolor = :black
cb2.ticks = 0.1:0.2:0.9

# paper_fig_title!(fig, "multidimensional parameter continuation and parameter region identification/segmentation"; height = 20)
resize_to_layout!(fig)

display(fig)

# %% save

wsave(papersdir("hilbert_continuation.png"), fig)
negate_remove_bg(papersdir("hilbert_continuation.png"))

# %% easy processing
function has_coexistence(attractors)
    return any(A -> mean(A[:, 1]) * mean(A[:, 2]) > 1e-6,
        values(attractors))
end
pidxs = findall(has_coexistence, attractors_cont_sparse)

# %% Aggregate global continuation

featurizer(A) = Int[has_coexistence(A)] # must be vec.
templates = Dict(1 => [1], 2 => [0])
gconfig =  GroupViaNearestFeature(templates)


agg_attractors_cont, centroids_cont, members_cont = aggregate_continuation(
    attractors_cont_sparse, featurizer, gconfig
)

measures_cont = stability_measures_along_continuation(
    ppha, agg_attractors_cont, pcurve_sparse, ics;
    ε = 0.05, finite_time = 100.0, show_progress = false
)

# for plotting
labels = Dict(1 => "coexist", 2 => "nocoex")
