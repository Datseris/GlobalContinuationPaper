using DrWatson
@quickactivate "GlobalContinuationPaper"
include(srcdir("theme.jl"))
include(srcdir("predefined_systems.jl"))
using Attractors

using Random: shuffle!, Xoshiro
using JLD2

function params_shocks_to_fixed_points(param_range, shocks_dict)
    """
    Given a parameter container, it searches for fixed points that exist in shocks
    at that value of the parameter and then find the maximum and minimum excitability
    threshold for each of them
    """
    min_shocks_for_fixed_points = Dict()
    max_shocks_for_fixed_points = Dict()
    param_range_for_fixed_points = Dict()

    for param in param_range
        try
            shocks = shocks_dict[param]
            ids = keys(shocks)
            unique_ids = []
            for (i, ) in ids
                if !(i in unique_ids)
                    push!(unique_ids, i)
                end
            end
            for i in unique_ids
                if i in keys(param_range_for_fixed_points)
                    push!(param_range_for_fixed_points[i], param)
                else
                    param_range_for_fixed_points[i] = [param]
                end
            end
            for i in unique_ids
                shocks_for_current_id = []
                for j in unique_ids
                    if i ≠ j
                        push!(shocks_for_current_id, shocks[(i, j)].iet)
                    end
                end
                min_iet, max_iet = extrema(shocks_for_current_id)
                if i in keys(min_shocks_for_fixed_points)
                    push!(min_shocks_for_fixed_points[i], min_iet)
                    push!(max_shocks_for_fixed_points[i], max_iet)
                else
                    min_shocks_for_fixed_points[i] = [min_iet]
                    max_shocks_for_fixed_points[i] = [max_iet]
                end
            end
        catch KeyError
            println("No fixed point at parameter value = ", param)
            continue
        end
    end
    return param_range_for_fixed_points, min_shocks_for_fixed_points, max_shocks_for_fixed_points
end

function plot_attractors_shocks_mse(
    param_range,
    param_range_for_fixed_points,
    fractions_cont,
    mses,
    min_shocks,
    max_shocks; param_name = "spectral radius"
    )
    """
    plots the basin fraction, the mean squared error, the minimum and maximum shocks
    from fixed points along continuation of the parameter.
    """

    fig, axs = axesgrid(4, 1; size = (figwidth÷2, figheight*1.5), sharex = true, xlabels = param_name, ylabels = ["basin %", "min-ET", "max-ET", "log(MSE)",])
    # fig, axs = axesgrid(4, 1; size = (figwidth÷2, figheight*1.5), sharex = true, xlabels = param_name, ylabels = ["basin %", "min ET", "max ET", "log(MSE)",])

    ax1, ax2, ax3 = axs

    lines!(axs[end], param_range, log10.(mses))

    max_ids = maximum(keys(fractions_cont[end]))
    ukeys = sort(collect(-1:max_ids))
    colors = colors_from_keys(ukeys)
    plot_basins_curves!(ax1,
        fractions_cont,param_range; add_legend = false,
        colors = colors
    )

    for (fp, param_range_fp) in param_range_for_fixed_points
        col = colors[fp]
        scatter!(ax2, param_range_fp, min_shocks[fp], color = col, markersize = 15)
        lines!(ax2, param_range_fp, min_shocks[fp], color = col, linestyle = :solid, linewidth = 2)
        scatter!(ax3, param_range_fp, max_shocks[fp], color = col, markersize = 10)
        lines!(ax3, param_range_fp, max_shocks[fp], color = col, linestyle = :solid, linewidth = 2)
        # scatter!(ax2, param_range_fp, (min_shocks[fp] .+ max_shocks[fp])./2, color = col, markersize = 10)
        # lines!(ax2, param_range_fp, (min_shocks[fp] .+ max_shocks[fp])./2, color = col, linestyle = :solid, linewidth = 2)
    end

    # add minimum of spectral rad
    minval, idx = findmin(mses)
    for ax in axs
        vlines!(ax, param_range[idx]; linestyle = :solid, color = (:black, 0.25), linewidth = 20)
    end

    xlims!(ax2, minimum(param_range), 1.1)

    return fig, axs
end

function colors_from_keys(ukeys)
    # Unfortunately, until `to_color` works with `Cycled`,
    # we need to explicitly add here some default colors...
    COLORS = [
        "#7143E0",
        "#191E44",
        "#0A9A84",
        "#AF9327",
        "#5F166D",
        "#6C768C",
    ]
    if length(ukeys) ≤ length(COLORS)
        colors = [COLORS[i] for i in eachindex(ukeys)]
    else # keep colorscheme, but add extra random colors
        n = length(ukeys) - length(COLORS)
        colors = shuffle!(Xoshiro(123), collect(cgrad(COLORS, n + 1; categorical = true)))
        colors = append!(to_color.(COLORS), colors[1:(end - 1)])
    end
    return Dict(k => colors[i] for (i, k) in enumerate(ukeys))
end

seed = "0" # there is also a seed = 1 run if you need it
param_mses_file = joinpath(@__DIR__, "sr_cont_params_mse_seed="*seed*"_n_units=50_n_params=100_range=0.1_1.2.jld2")
@load param_mses_file Win W_range_sr Wfb Wout_range_sr mses_sr sr_range
fractions_attractors_file = joinpath(@__DIR__, "sr_cont_attractors_seed="*seed*"_n_units=50_n_params=100_range=0.1_1.2.jld2")
@load fractions_attractors_file fractions_cont_sr attractors_cont_sr
shocks_file = joinpath(@__DIR__, "sr_cont_shocks_seed="*seed*"_n_units=50_n_params=100_range=0.1_1.2.jld2")
@load shocks_file shocks_ess shocks_without_ess

# use shocks ess in plotting as it's more accurate
sr_range_for_fixed_points, min_shocks_sr, max_shocks_sr = params_shocks_to_fixed_points(sr_range, shocks_ess)

fig, axs = plot_attractors_shocks_mse(
    sr_range, sr_range_for_fixed_points, fractions_cont_sr, mses_sr,
    min_shocks_sr, max_shocks_sr;
    param_name = "spectral radius"
)
filename = "sr_cont_plot_seed="*seed*"_n_units=50_n_params=100_range=0.1_1.2.png"
rowgap!(fig.layout, 10)
label_axes!(axs; add_box = false, halign = :left)

display(fig)
# save(joinpath(@__DIR__, filename), fig)
wsave(papersdir("rnn_example"), fig)
