# This script plots the comparison between BifurcationKit.jl
# and Attractors.jl. It first runs the two dedicated scripts.
using DrWatson
@quickactivate "GlobalContinuationPaper"
include(srcdir("theme.jl"))
include("neural_mass_bifurcationkit.jl")
include("neural_mass_attractors.jl")

# %%

fig = Figure(size = (figwidth, 1.5figheight))

axsb = axesgrid!(fig[:, 1], 2, 1; sharex = true, xlabels = "parameter",
ylabels = ["max(E), step 1", "max(E), step 2"])

# Bifurcationkit plot:

ylims!(axsb[2], (0, 25))

# plot the branches in appropriate style; in the future
# BifurcationKit.jl will support Makie.
for ax in axsb
for (p, E, s) in zip(curvesp_fp, curvesE_fp, stabilities_fp)
    lines!(ax, p, E;
        linestyle = s ? :solid : :dot, color = COLORS[2],
        label = s ? "stable" : "unstable", linewidth = 3,
    )
end
end

# scatterplot the special points
point_to_color = Dict(
    :fold => COLORS[3],
    :hopf => COLORS[4],
    :multi => COLORS[6],
    :pd => COLORS[5],
)
point_to_marker = Dict(
    :fold => :circle,
    :hopf => :rect,
    :multi => :diamond,
    :pd => MARKERS[end],
)

for ax in axsb[:, 1]
for sp in br.specialpoint
    t = sp.type
    t == :endpoint && continue
    t == :bp && (t = :fold)
    p = sp.param
    E = sp.x[1]
    scatter!(ax, [p], [E]; markersize = 20,
        label = string(t),
        marker = point_to_marker[t], color = "transparent",
        strokewidth = 2.5, strokecolor = point_to_color[t],

    )
end
end
axislegend(axsb[1]; position = :rb, unique = true, patchsize = (30.0f0, 20.0f0))

ax = axsb[2]

legend_elements = []
legend_entries = String[]
k = 0
for (p, E, s) in zip(curvesp_lc, curvesE_lc, stabilities_lc)
	l = lines!(ax, p, E;
		linestyle = s ? :solid : :dot, color = COLORS[1],
        linewidth = 3,
	)
	if s && k < 1
		push!(legend_elements, l)
		push!(legend_entries, "periodic")
        k += 1
	end
end

# and also plot the newly found bifurcation points
used_ns = false
for sp in br_pocoll.γ.specialpoint
	t = sp.type
	t == :endpoint && continue
    t == :nd && (t = :multi)
    t == :bp && (t = :fold)
	p = sp.param
	E = br_pocoll[sp.idx].max
	l = scatter!(ax, [p], [E];
        markersize = 15, color = "transparent", label = string(t),
        marker = point_to_marker[t],
        strokewidth = 2.5, strokecolor = point_to_color[t],
	)
    if t ∉ (:fold, :hopf)
        push!(legend_elements, l)
        push!(legend_entries, string(t))
        k += 1
        k > 1 && break
	end
end

axislegend(ax, legend_elements, legend_entries;
    position = :rt, patchsize = (30.0f0, 20.0f0), unique = true, merge = true

)

# Attractors.jl plot
# (damn, it is so much simpler...)

colors = Dict(-1 => COLORS[5], 1 => COLORS[2], 2 => COLORS[1], 3 => COLORS[4], 4 => COLORS[3])
kwargs = (
    colors = colors,
    series_kwargs = (markersize = 0, linewidth = 3, alpha = 0.75),
    add_legend = false,
)
# labels = Dict(-1 => "diverge", 1 => "fixed point", 2 => "limit cycle", 3 => "fixed point"),

axsa = axesgrid!(fig[:, 2], 3, 1; sharex = true, xlabels = "parameter",
    ylabels = ["basin radius", "basin %", "max(E)", ]
)

# Right column is Attractors.jl

attractor_to_real = A -> maximum(x[1] for x in A)
plot_attractors_curves!(axsa[3], attractors_info, attractor_to_real, E0_range;  kwargs...)

plot_basins_curves!(axsa[2], fractions_curves, E0_range;
    add_legend = false, colors,
)

axsa[2].yticks = [0, 1]

plot_continuation_curves!(axsa[1], quantifiers_curves["mean_noncritical_shock_magnitude"], E0_range; kwargs...)
ylims!(axsa[3], 0, nothing)

# plot_basins_attractors_curves!(axs[1, 2], axs[2, 2],
    # fractions_curves, attractors_info, attractor_to_real, E0_range;
    # colors = Dict(-1 => COLORS[3], 1 => COLORS[2], 2 => COLORS[1], 3 => COLORS[4]),
    # labels = Dict(-1 => "diverge", 1 => "fixed point", 2 => "limit cycle", 3 => "fixed point"),
# )

align_labels!(axsa, :y)
resize_to_layout!(fig)

for ax in vcat(axsb, axsa)
    xlims!(ax, -2, -1)
    ax.xticks = -2:0.2:-1
end

label_axes!(axsb; add_box = false, halign = :left)
label_axes!(axsa; labels = range('c'; step = 1, length = 3), add_box = false, halign = :left)
axsb[1].title = "local continuation & bifurcation analysis"
axsa[1].title = "global continuation (ASCM)"

glfix = fig[:, 3] = GridLayout(width = 0)

display(fig)

# notice that the stable periodic orbit exists _before_ the point
# that Bifurcation kit finds it. I've checked extensively, and indeed,
# there is a really slow converging periodic orbit at a parameter
# _larger_ than the hopf bifurcation parameter.

# %%
wsave(papersdir("comparison_with_local_raw.png"), fig)
