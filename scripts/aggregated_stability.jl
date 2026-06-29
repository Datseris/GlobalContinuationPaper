using DrWatson
@quickactivate "GlobalContinuationPaper"
using DynamicalSystems
using OrdinaryDiffEqVerner: Vern9
using Distributions
using LinearAlgebra: I
using Statistics: mean

include(srcdir("theme.jl"))
include(srcdir("produce_or_load_ext.jl"))

# ===========================================================================
# Population model: two-habitat system with Allee effect
# Schoenmakers & Feudel (2021), Chaos 31, 053126, Eq. (1)
#
# Ẋ₁ = r₁ X₁ (1 - X₁/K₁)(X₁ - a₁) + d(X₂ - X₁)
# Ẋ₂ = r₂ X₂ (1 - X₂/K₂)(X₂ - a₂) + d(X₁ - X₂)
#
# Bifurcation parameter: K₁ (habitat quality of habitat 1 declines as K₁ ↓)
# ===========================================================================

population_params = [
    0.9,    # 1: K₁  – carrying capacity habitat 1  (bifurcation parameter)
    0.8,    # 2: r₁  – growth rate habitat 1
    0.3,    # 3: a₁  – Allee threshold habitat 1
    0.8,    # 4: r₂  – growth rate habitat 2
    0.8,    # 5: a₂  – upper stable state of habitat 2 (a₂ > K₂: K₂ is the Allee threshold)
    0.42,   # 6: K₂  – Allee threshold of habitat 2 (unstable equilibrium of isolated habitat 2)
    0.1,    # 7: d   – migration rate
]

function population_rule(X, params, t)
    X1, X2 = X
    K1, r1, a1, r2, a2, K2, d = params
    dX1 = r1 * X1 * (1 - X1/K1) * (X1 - a1) + d * (X2 - X1)
    dX2 = r2 * X2 * (1 - X2/K2) * (X2 - a2) + d * (X1 - X2)
    return SVector(dX1, dX2)
end

function population()
    ds = CoupledODEs(
        population_rule, [0.7, 0.7], population_params;
        diffeq = (alg = Vern9(), abstol = 1e-9, reltol = 1e-9),
    )
    xg = range(-0.001, 1.0; length = 101)
    yg = range(-0.001, 1.0; length = 101)
    grid = (xg, yg)
    kw = (; ε = 0.05, Ttr = 0, Δt = 0.1,
            stop_at_Δt = true, consecutive_lost_steps = 10_000,
            distance = StrictlyMinimumDistance())
    return ds, grid, kw
end

# ===========================================================================
# Continuation configuration
# K₁ decreases from 0.94 → 0.84, representing habitat quality decline.
# ===========================================================================

pstart = 0.89
pend   = 0.91
pstep  = 0.0005
name   = :population
param  = 1          # parameter index for K₁

ds, grid, proximity = population()
ε = proximity.ε

weighting_distribution = Attractors.EverywhereUniform()
finite_time            = 500.0
recurrences = (
    consecutive_recurrences    = 1000,
    consecutive_attractor_steps = 10,
    consecutive_lost_steps      = 1000,
    attractor_locate_steps      = 1000,
)
continuation_samples = 200
resilience_samples   = 10_000

config = ContinuationConfig(;
    pstart, pend, pstep, name, param,
    weighting_distribution, finite_time, recurrences,
    continuation_samples, resilience_samples, ε,
)

# ===========================================================================
# Standard (per-attractor) global continuation
# ===========================================================================

nls_measures, attractors_cont, fractions_cont =
    pol_global_continuation(config; force = false)

# Helper: is this attractor the extinction state (X₁ ≈ 0, X₂ ≈ 0)?
function is_extinction(att; threshold = 0.02)
    pts = collect(att)
    isempty(pts) && return false
    return mean(sum(Array(p)) for p in pts) < threshold
end

# ===========================================================================
# Aggregated continuation
# ===========================================================================

biomass_featurizer = A -> SVector(Float64(is_extinction(A)))
agg_config = GroupViaPairwiseComparison(; threshold = 0.5, rescale_features = false)

function run_aggregated_continuation(
        ds, attractors_cont, pcurve, sampler;
        ε,
        proximity_kwargs = NamedTuple(),
        aggregate = true,
        weighting_distribution = Attractors.EverywhereUniform(),
        finite_time  = 500.0,
        samples_per_parameter = 10_000,
    )
    featurizer_arg   = aggregate ? biomass_featurizer : nothing
    group_config_arg = aggregate ? agg_config : nothing

    ics = [sampler() for _ in 1:samples_per_parameter]

    agg_nls = stability_measures_along_continuation(
        ds, attractors_cont, pcurve, ics;
        ε,
        proximity_mapper_options = proximity_kwargs,
        weighting_distribution,
        finite_time,
        featurizer   = featurizer_arg,
        group_config = group_config_arg,
        show_progress = true,
    )

    if aggregate
        agg_attractors_cont = map(attractors_cont) do attractors
            isempty(attractors) && return attractors
            ids    = collect(keys(attractors))
            labels = group_features([biomass_featurizer(attractors[id]) for id in ids], agg_config)
            merged = Dict{keytype(attractors), valtype(attractors)}()
            for (old_id, new_id) in zip(ids, labels)
                if haskey(merged, new_id)
                    merged[new_id] = StateSpaceSet(
                        vcat(collect(merged[new_id]), collect(attractors[old_id]))
                    )
                else
                    merged[new_id] = attractors[old_id]
                end
            end
            return merged
        end
    else
        agg_attractors_cont = attractors_cont
    end

    return agg_nls, agg_attractors_cont
end

function pol_aggregated_continuation_f(config::ContinuationConfig, aggregate::Bool)
    @unpack pstart, pend, pstep, name = config
    ds, grid, proximity = getproperty(Main, name)()
    sampler, = statespace_sampler(grid)
    pcurve = config.pcurve(pstart, pend, pstep)

    std_data, _ = produce_or_load(
        pol_global_continuation_f, config,
        datadir("aggregated_stability", "continuation");
        storepatch = false, suffix = "jld2",
    )
    @unpack attractors_cont = std_data

    proximity_kwargs = Base.structdiff(proximity, NamedTuple{(:ε,)})

    agg_nls_measures, agg_attractors_cont = run_aggregated_continuation(
        ds, attractors_cont, pcurve, sampler;
        ε                      = config.ε,
        proximity_kwargs,
        aggregate,
        weighting_distribution = config.weighting_distribution,
        finite_time            = config.finite_time,
        samples_per_parameter  = config.resilience_samples,
    )

    return @strdict agg_nls_measures agg_attractors_cont
end

function pol_aggregated_continuation(config; force = false, aggregate = true)
    folder = datadir("aggregated_stability", "continuation",
                     aggregate ? "aggregated" : "per_attractor")
    data, _ = produce_or_load(
        c -> pol_aggregated_continuation_f(c, aggregate), config, folder;
        storepatch = false, suffix = "jld2", force,
    )
    @unpack agg_nls_measures, agg_attractors_cont = data
    return agg_nls_measures, agg_attractors_cont
end

aggregate = true

if aggregate
    pcurve  = config.pcurve(pstart, pend, pstep)
    sampler, = statespace_sampler(grid)
    agg_nls_measures, agg_attractors_cont =
        pol_aggregated_continuation(config; force = false, aggregate)
else
    agg_nls_measures    = nls_measures
    agg_attractors_cont = attractors_cont
end

a2r = A -> sum(A[1])

prange = range(pstart, pend; step = pstep)

function get_basins_attractors(ds, p, grid)
    set_parameter!(ds, 1, p)
    bmap = AttractorsViaRecurrences(
        ds, grid;
        consecutive_recurrences     = 1000,
        consecutive_attractor_steps = 10,
        consecutive_lost_steps      = 100_000,
        attractor_locate_steps      = 1000,
    )
    return convergence_and_basins_of_attraction(bmap, grid)
end

# ===========================================================================
# Paper figure: basin maps (left) + aggregated stability measures (right)
# ===========================================================================

chosen_paper_measures = [
    "minimal_critical_shock_magnitude",
    "basin_stability",
    "median_convergence_time",
]

SURV_PAL = ["#7143E0", "#0A9A84"]
EXT_PAL  = "#191E44"
AGG_PAL  = "#E07143"

function id_is_extinction_local(id, atts_cont)
    for atts in atts_cont
        haskey(atts, id) || continue
        return is_extinction(atts[id])
    end
    return false
end

centroid_of(att) = [mean(pt[j] for pt in att) for j in 1:length(first(att))]

function snap_colors_from_cont(atts_snap, cont_atts_at_p, paper_colors)
    cont_surv = [(cid, cat) for (cid, cat) in cont_atts_at_p if cid != -1 && !is_extinction(cat)]
    snap_colors = Dict{Int, Any}()
    for (local_id, local_att) in atts_snap
        local_id == -1 && continue
        if is_extinction(local_att)
            snap_colors[local_id] = EXT_PAL
            continue
        end
        if isempty(cont_surv)
            snap_colors[local_id] = SURV_PAL[1]
            continue
        end
        c_local  = centroid_of(local_att)
        dists    = [sum((centroid_of(cat) .- c_local).^2) for (_, cat) in cont_surv]
        best_cid = cont_surv[argmin(dists)][1]
        snap_colors[local_id] = get(paper_colors, best_cid, SURV_PAL[1])
    end
    return snap_colors
end

paper_cont_ids = filter(!=(-1), sort(collect(unique_keys(attractors_cont))))
paper_ext_ids  = [id for id in paper_cont_ids if  id_is_extinction_local(id, attractors_cont)]
paper_surv_ids = [id for id in paper_cont_ids if !id_is_extinction_local(id, attractors_cont)]
@info "Attractor IDs — all: $paper_cont_ids  ext: $paper_ext_ids  surv: $paper_surv_ids"

paper_colors = Dict{Int, Any}()
for id in paper_ext_ids;  paper_colors[id] = EXT_PAL; end
for (i, id) in enumerate(sort(paper_surv_ids))
    paper_colors[id] = SURV_PAL[mod1(i, 2)]
end

agg_paper_ids      = filter(!=(-1), sort(collect(unique_keys(agg_attractors_cont))))
agg_paper_func_ids = [id for id in agg_paper_ids if !id_is_extinction_local(id, agg_attractors_cont)]

p_lo_paper    = first(prange)
p_mi_paper    = prange[cld(length(prange), 2)]
p_hi_paper    = last(prange)
p_snaps_paper = [p_lo_paper, p_mi_paper, p_hi_paper]

fig_paper = Figure(; size = (round(Int, figwidth * 0.43), round(Int, figwidth * 0.50)), fontsize = 12)
gl_p      = fig_paper[1, 1] = GridLayout()

basin_axs = [
    Axis(gl_p[i, 1];
        xlabel    = i == 3 ? L"X_1" : "",
        ylabel    = L"X_2",
        title     = "K₁ = $(p_snaps_paper[i])",
        titlesize = 10,
    ) for i in 1:3
]

measure_axs = [
    Axis(gl_p[i, 2];
        xlabel = i == 3 ? L"K_1" : "",
        ylabel = nls_labels[chosen_paper_measures[i]],
    ) for i in 1:3
]

colsize!(gl_p, 1, Relative(0.36))
rowgap!(gl_p, 4)
colgap!(gl_p, 8)

for i in 2:3
    linkxaxes!(basin_axs[1],   basin_axs[i])
    linkyaxes!(basin_axs[1],   basin_axs[i])
    linkxaxes!(measure_axs[1], measure_axs[i])
end
for i in 1:2
    hidexdecorations!(basin_axs[i];   ticklabels = true, ticks = false, label = true)
    hidexdecorations!(measure_axs[i]; ticklabels = true, ticks = false, label = true, grid = false)
end

COLOR_MARKER = Dict(SURV_PAL[1] => :circle, SURV_PAL[2] => :dtriangle, EXT_PAL => :rect)

ds_snap, grid_snap, _ = population()

for (i, p_val) in enumerate(p_snaps_paper)
    bs_snap, atts_snap, _ = get_basins_attractors(ds_snap, p_val, grid_snap)
    atts_snap = Dict(Int(k) => v for (k, v) in atts_snap)
    bs_snap   = map(Int, bs_snap)

    idx         = argmin(abs.(collect(prange) .- p_val))
    snap_colors = snap_colors_from_cont(atts_snap, attractors_cont[idx], paper_colors)
    snap_markers = Dict(id => get(COLOR_MARKER, snap_colors[id], :circle)
                        for id in keys(snap_colors))
    snap_labels = Dict(
        id => is_extinction(att) ? "Extinction" : "Surviving"
        for (id, att) in atts_snap if id != -1
    )

    heatmap_basins_attractors!(basin_axs[i], grid_snap, bs_snap, atts_snap;
        colors = snap_colors, markers = snap_markers, labels = snap_labels,
        add_legend = false,
    )
end

for (j, measure) in enumerate(chosen_paper_measures)
    ax = measure_axs[j]

    if haskey(nls_measures, measure)
        plot_continuation_curves!(ax, nls_measures[measure], prange;
            ukeys        = paper_surv_ids,
            colors       = paper_colors,
            add_legend   = false,
            series_kwargs = (linestyle = :dash, markersize = 0, linewidth = 2.5),
        )
        for eid in paper_ext_ids
            ext_vals = [let v = get(m, eid, NaN); isinf(v) ? NaN : v; end
                        for m in nls_measures[measure]]
            any(!isnan, ext_vals) && lines!(ax, collect(prange), ext_vals;
                color = EXT_PAL, linewidth = 2.5, linestyle = :dash,
            )
        end
    end

    if haskey(agg_nls_measures, measure)
        for fid in agg_paper_func_ids
            vals = [let v = get(m, fid, NaN); isinf(v) ? NaN : v; end
                    for m in agg_nls_measures[measure]]
            lines!(ax, collect(prange), vals; color = AGG_PAL, linewidth = 2.5)
        end
    end

    xlims!(ax, pstart, pend)
end

leg_elems = [
    LineElement(color = SURV_PAL[1], linestyle = :solid, linewidth = 2.5),
    LineElement(color = SURV_PAL[2], linestyle = :solid, linewidth = 2.5),
    LineElement(color = EXT_PAL,     linestyle = :solid, linewidth = 2.5),
    LineElement(color = AGG_PAL,     linestyle = :solid, linewidth = 2.5),
]
leg_labels_paper = ["Surviving (A)", "Surviving (B)", "Extinction", "Functioning (agg.)"]
Legend(fig_paper[2, 1],
    leg_elems, leg_labels_paper;
    orientation  = :horizontal,
    framevisible = false,
    patchsize    = (14, 5),
    padding      = (3, 3, 3, 3),
)

for (i, ax) in enumerate(basin_axs)
    text!(ax, 0.03, 0.97;
        text     = "($(('a':'f')[i]))",
        align    = (:left, :top),
        space    = :relative,
        fontsize = _FONTSIZE,
    )
end
for (i, ax) in enumerate(measure_axs)
    text!(ax, 0.97, 0.04;
        text     = "($(('a':'f')[i + 3]))",
        align    = (:right, :bottom),
        space    = :relative,
        fontsize = _FONTSIZE,
    )
end

wsave(plotsdir("aggregated_stability", "population_stability.png"), fig_paper)
