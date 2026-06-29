# These are the default values
ENV["COLORSCHEME"] = "JuliaDynamics" # or others, see docs
ENV["BGCOLOR"] = :white        # anything for `backgroundcolor` of Makie
ENV["AXISCOLOR"] = :black            # color of all axis elements (labels, spines, ticks)

using CairoMakie, MakieForProjects # this has now set the theme already!
# you may further edit the set theme by using
figwidth = 1200 # row length matching full page length
figheight = 300 # the height of a single panel
_FONTSIZE = 20
_LABELSIZE = 22

Makie.update_theme!(;
    size = (figwidth, figheight),
    fontsize = _FONTSIZE,
    Axis = (
        xlabelsize = _LABELSIZE,
        ylabelsize = _LABELSIZE,
        titlesize = _LABELSIZE,
    ),
    Label = (textsize = _LABELSIZE,)
)

Makie.update_theme!(Makie.theme_latexfonts())

function paper_fig_title!(fig, title; kw...)
    label = figuretitle!(fig, title; font = :bold, height = 10, fontsize =_LABELSIZE, kw...)
    rowgap!(fig.layout, 1, 0)
    return label
end
