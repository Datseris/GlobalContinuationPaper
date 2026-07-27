# This script does not generate any data. The data has been generated in Datseris (JAMES, 2026)
# and are loaded here directly. The data correspond to Fig. 7, bottom row, 4th column.

using DrWatson
@quickactivate
using DynamicalSystems # needed to load `StateSpaceSet` data.
include(srcdir("theme.jl"))
include("clouds_helpers.jl")

data = wload(datadir("sims", "Ld=three_layer_cloud_rad=lwp_co2=2_cooling=q_x_entrain=Stevens2006_ftrgrad=none_invfix=temperature_ΔF_s=three_layer_used=CO2+D+U.jld2"))

fig = Figure(size = (figwidth÷2, figheight))
axc = Axis(fig[1,1]; xlabel = L"$i$ (≈ decade of climate change)", ylabel = L"$C$, cloud fraction")

load_n_plot_continuation_only_c!(axc, data)

gl = GridLayout(fig[1,2])
Legend(gl[1,1], [], [], L"parameters:\n function of $i$:\n U, D, CO2\n random:\n$\Delta_+T, RH_+, T_{FTR}$", titlesize = 16, width = 120, tellheight = true)
leg = cloud_transition_legend!(gl[2, 1])
leg.width = 120
colgap!(fig.layout, 5)
rowgap!(gl, 3)
# axc.title = "cloud model, uncertain parameters continuations"
# axc.alignmode = Mixed(top = Makie.Protrusion(15))
# paper_fig_title!(fig, "uncertaint climate change continuations")
display(fig)

wsave(papersdir("cloud_continuation.png"), fig)

acont: 15-element Vector{Dict...}:
 Dict(2 => 5dim Set, 1 => 5dim Set)
 Dict(2 => 5dim Set, 1 => 5dim Set)
 Dict(2 => 5dim Set, 1 => 5dim Set)
 Dict(2 => 5dim Set, 1 => 5dim Set)
 Dict(2 => 5dim Set, 1 => 5dim Set)
 Dict(2 => 5dim Set)
 Dict(2 => 5dim Set)
 Dict(2 => 5dim Set)
 Dict(2 => 5dim Set)
 Dict(2 => 5dim Set)
 Dict(2 => 5dim Set)
 Dict(2 => 5dim Set)


# alternative: use `continuation_series`

