# Automation layer integrating DrWatson's `produce_or_load` with DynamicalSystems.jl
# global continuation and stability measures.
#
# Depends on `figwidth`, `figheight`, `_FONTSIZE`, `_LABELSIZE` being defined
# by the project's src/theme.jl before this file is included.

using DrWatson, DynamicalSystems

"""
Configuration struct for a global-continuation run.

Required fields
---------------
`name`   – Symbol matching the function that builds the dynamical system
`param`  – Parameter index (Int) for the bifurcation parameter
`pstart`, `pend`, `pstep` – Parameter range

Optional fields (sensible defaults provided)
---------------------------------------------
`pcurve`                 – (pstart, pend, pstep) → parameter-curve vector
`weighting_distribution` – For basin / FTBS weighting
`finite_time`            – Finite-time integration window (stability measures)
`distance`               – Distance metric (default: StrictlyMinimumDistance)
`ε`                      – Proximity threshold for recurrence bmap
`matcher`                – ID matcher (default: MatchBySSSetDistance)
`recurrences`            – Keyword arguments forwarded to AttractorsViaRecurrences
`continuation_samples`   – ICs per step for attractor tracking
`resilience_samples`     – ICs per step for stability measures
"""
@kwdef struct ContinuationConfig
    name::Symbol
    param
    pstart
    pend
    pstep
    pcurve = (pstart, pend, pstep) -> [[param => p] for p in range(pstart, pend; step = pstep)]
    weighting_distribution = Attractors.EverywhereUniform()
    finite_time = 1.0
    distance = StrictlyMinimumDistance()
    ε = 0.01
    matcher = MatchBySSSetDistance()
    recurrences = (
        consecutive_recurrences    = 1000,
        consecutive_attractor_steps = 10,
        consecutive_lost_steps      = 1000,
        attractor_locate_steps      = 1000,
    )
    continuation_samples = 1000
    resilience_samples   = 100_000
end

# Exclude `continuation_samples` from the cache filename so changing it does not
# invalidate existing cached data.
DrWatson.allignore(::ContinuationConfig) = (:continuation_samples,)

function pol_global_continuation(config; force = false)
    data, _ = produce_or_load(
        pol_global_continuation_f, config,
        datadir("aggregated_stability", "continuation");
        storepatch = false, suffix = "jld2", force,
    )
    @unpack nls_measures, attractors_cont, fractions_cont = data
    return nls_measures, attractors_cont, fractions_cont
end

function pol_global_continuation_f(config::ContinuationConfig)
    @unpack pstart, pend, pstep, name = config
    ds, grid, proximity = getproperty(Main, name)()
    sampler, = statespace_sampler(grid)
    bmap = AttractorsViaRecurrences(ds, grid; config.recurrences...)
    ascm   = AttractorSeedContinueMatch(bmap, config.matcher)
    pcurve = config.pcurve(pstart, pend, pstep)
    fractions_cont, attractors_cont = global_continuation(
        ascm, pcurve, sampler;
        samples_per_parameter = config.continuation_samples,
    )
    nls_measures = stability_measures_along_continuation(
        ds, attractors_cont, pcurve, sampler;
        ε                      = config.ε,
        weighting_distribution = config.weighting_distribution,
        finite_time            = config.finite_time,
        distance               = config.distance,
        samples_per_parameter  = config.resilience_samples,
        proximity_mapper_options = proximity,
    )
    return @strdict attractors_cont nls_measures fractions_cont
end

# ---------------------------------------------------------------------------
# Stability-measure axis labels (LaTeX)
# ---------------------------------------------------------------------------

nls_labels = Dict(
    "characteristic_return_time"      => L"t_R",
    "reactivity"                      => L"R_0",
    "maximal_amplification"           => L"\rho_\mathrm{max}",
    "maximal_amplification_time"      => L"t_\mathrm{max}",
    "mean_convergence_time"           => L"\langle\tau\rangle",
    "maximal_convergence_time"        => L"\tau_\mathrm{max}",
    "median_convergence_time"         => L"\mathrm{med}(\tau)",
    "mean_convergence_pace"           => L"\langle\beta\rangle",
    "maximal_convergence_pace"        => L"\beta_\mathrm{max}",
    "median_convergence_pace"         => L"\mathrm{med}(\beta)",
    "minimal_critical_shock_magnitude"    => L"s_\mathrm{min}",
    "mean_noncritical_shock_magnitude"    => L"\langle s\rangle",
    "maximal_noncritical_shock_magnitude" => L"s_\mathrm{max}",
    "basin_fraction"               => "%",
    "basin_stability"              => L"S",
    "finite_time_basin_stability"  => L"S_{\mathrm{ft}}",
)

# ---------------------------------------------------------------------------
# Multi-panel continuation visualisation
# Requires `figwidth`, `figheight`, `_FONTSIZE`, `_LABELSIZE` from theme.jl
# ---------------------------------------------------------------------------

function visualize_continuation(
        attractors_cont, nls_measures, name, pstart, pend;
        pstep,
        a2r    = A -> mean(A[:, 2]),
        alabel = "attr.",
        chosen = ["basin_fraction", "minimal_critical_shock_magnitude",
                  "median_convergence_pace", "median_convergence_time"],
        labels    = Dict{Int, String}(),
        add_legend = true,
        title      = "",
        xlabel     = "parameter",
    )
    prange  = range(pstart, pend; step = pstep)
    ylabels = pushfirst!([nls_labels[c] for c in chosen], alabel)
    n_panels = length(ylabels)

    fig, axs = axesgrid(n_panels, 1;
        size    = (figwidth, n_panels * figheight),
        sharex  = true,
        xlabels = xlabel,
        ylabels,
    )

    ukeys = unique_keys(attractors_cont)

    plot_attractors_curves!(axs[1], attractors_cont, a2r, prange;
        series_kwargs = (markersize = 0,),
        ukeys, labels, add_legend,
    )

    for (i, m) in enumerate(chosen)
        ax     = axs[i + 1]
        series = nls_measures[m]
        if m in ("basin_fraction", "finite_time_basin_fractions",
                 "basin_stability",  "finite_time_basin_stability")
            plot_basins_curves!(ax, series, prange; add_legend = false, ukeys)
        else
            plot_continuation_curves!(ax, series, prange;
                add_legend = false, series_kwargs = (markersize = 0.0,), ukeys,
            )
        end
    end

    figuretitle!(fig, title)
    return fig
end
