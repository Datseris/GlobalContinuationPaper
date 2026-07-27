using DrWatson
@quickactivate "GlobalContinuationPaper"
include(srcdir("theme.jl"))
using MultiParamContinuation, BifurcationKit, LinearAlgebra
using GLMakie, JLD2
using Makie.Colors
using TimerOutputs
# include("plottings.jl")

const T0 = TimerOutput()
# using BenchmarkTools



BK = BifurcationKit
MPC = MultiParamContinuation


# function predator_prey(xy, p, t=0)
#     x = xy[1]; y = xy[2]
#     A , B, C, D, E = p
#     s = x^2/(A*x^2 + B*x + 1)
#     dx = x*(1-x)*(x-E) - s*y
#     dy = y*(s*C - D)
#     return SVector{2}(
#         [dx, dy]
#     )
# end    
function predator_prey!(dxdy, xy, p, t=0)
    x = xy[1]; y = xy[2]
    (;A , B, C, D, E) = p
    s = x^2/(A*x^2 + B*x + 1)
    dxdy[1] = x*(1-x)*(x-E) - s*y
    dxdy[2] = y*(s*C - D)
    dxdy
    # return SVector{2}(
    #     [dx, dy]
    # )
end

# C ∈ [0.34, 0.48]
# E ∈ [0.28, 0.53]
# first find all bifurcations := all attractors

#! @btime begin 
C_min = 0.34; C_max = 0.48; E_min = 0.28; E_max = 0.53;
p = (A=2.0551, B=-2.6, C=0.4, D=1., E=0.4)

# initial condition to see bifurcation through hopf
xy0 = [0.7, 0.5] 
global i
println(i, "th run")
i += 1
prob_bk = BK.BifurcationProblem(predator_prey!, xy0, p, (@optic _.C), 
record_from_solution = (xy, p; k...) -> begin
return (x₁ = xy[1], x₂ = xy[2], C = xy[end]) 
end
)
newtonpar = NewtonPar(tol = 1e-15, max_iterations = 100)
opts_br = ContinuationPar(p_max = C_max, p_min = C_min, n_inversion = 10, 
    nev = 2, a = 0.01, newton_options = newtonpar)
br = BK.continuation(prob_bk, PALC(), opts_br; normC = norminf, bothside = true)
br_bp = BK.continuation(
    br, 2; bothside = true
)

argspo = (record_from_solution = (x, p; k...) -> begin
            xtt = BK.get_periodic_orbit(p.prob, x, p.p)
            return (max = maximum(xtt[1,:]), min = minimum(xtt[1,:]), period = x[end], C = p.p.C)
        end,
    )

# continuation parameters
opts_po_cont = ContinuationPar(
    p_min = C_min, p_max = C_max,
    dsmax = 0.03, 
    dsmin = 1e-16, ds = 0.0005, max_steps = 130, 
    tol_stability = 1e-5, 
    nev = 10
    # p_max = C_max, p_min = C_min,
    # newton_options = newtonpar
)

br_po1 = BK.continuation(
    br, 4, opts_po_cont,
    Collocation(30, 10; jacobian = BK.DenseAnalyticalInplace());
    δp = 0.0001,
    argspo...,
    normC = norminf)
br_po2 = BK.continuation(
    br, 5, opts_po_cont,
    Collocation(30, 10; jacobian = BK.DenseAnalyticalInplace());
    δp = 0.0001,
    argspo...,
    normC = norminf)

br_po3 = BK.continuation(
    br, 6, opts_po_cont,
    Collocation(30, 10; jacobian = BK.DenseAnalyticalInplace());
    δp = 0.0001,
    argspo...,
    normC = norminf)


run_continuation = true
S_eq = []
S_po = []
if run_continuation
    sp = br.specialpoint[1:end-1]
    for (i, s) in enumerate(sp)
        if s.type ∈ [:endpoint, :bp]
            prob = MPC.ManifoldProblem_BK(
                                    prob_bk, br.sol[s.idx].x, (@optic _.C), (@optic _.E);
                                    record_from_solution = (X, p; k...) -> begin
                                        return (x₁ = X[1], C = X[end-1], E = X[end])
                                    end,
                                    finalize_solution = (X,p) -> begin
                                        C = X[end-1]
                                        E = X[end]
                                        keep = (C_min <= C <= C_max) && (E_min <= E<= E_max)
                                        return keep
                                    end,
                                    )

            S = MPC.continuation(prob,
                                    Henderson(np0 = 10,
                                                θmin = 0.00001,
                                                # use_curvature = true,
                                                use_tree = true,
                                            ),
                                    CoveringPar(max_charts = 20000,
                                            max_steps = 10000,
                                            verbose = 0,
                                            newton_options = NewtonPar(tol = 1e-6),
                                            R0 = .01,
                                            Rmin = 0.0001,
                                            ϵ = 0.1,
                                            delta_angle = 2pi,
                                            ))

            push!(S_eq, S)
        elseif s.type == :hopf
            argspo = (record_from_solution = (x, p; k...) -> begin
                        xtt = BK.get_periodic_orbit(p.prob, x, p.p)
                        return (max = maximum(xtt[1,:]), min = minimum(xtt[1,:]), period = x[end])
                    end,
                )

            # continuation parameters
            opts_po_cont = ContinuationPar(dsmax = 0.03,
                dsmin = 1e-20, ds = 0.0005, max_steps = 130,
                tol_stability = 1e-5,
                # p_max = C_max, p_min = C_min,
                # newton_options = newtonpar
            )

            br_po = BK.continuation(
                br, i, opts_po_cont,
                Collocation(30, 4; jacobian = BK.DenseAnalyticalInplace());
                δp = 0.0001,
                argspo...,
                normC = norminf)
            coll = br_po.prob

            prob = MPC.ManifoldProblem_BK(
                                    br_po.prob, br_po.sol[1].x, (@optic _.C), (@optic _.E),
                                    record_from_solution = (X, p; k...) -> begin
                                        xtt = BK.get_periodic_orbit(coll, X[1:end-2], nothing)
                                        Max = maximum(xtt[1,:])
                                        return (x₁ = Max, C = X[end-1], E = X[end], period = X[end-2])
                                    end,
                                    finalize_solution = (X,p) -> begin
                                        C = X[end-1]
                                        E = X[end]
                                        keep = (C_min <= C <= C_max) && (E_min <= E <= E_max)
                                        return keep
                                    end,
                                    )

            S = MPC.continuation(prob,
                                    Henderson(np0 = 10,
                                            θmin = 0.0001,
                                            #   use_curvature = true,
                                            ),
                                    CoveringPar(max_charts = 20000,
                                            max_steps = 1000,
                                            verbose = 1,
                                            # best tolerance: 1e-10
                                            newton_options = NewtonPar(tol = 1e-11, verbose = false),
                                            R0 = .5,
                                            ϵ = 0.4,
                                            delta_angle = 4pi,
                                            ),
                                            verbose = 0
                                    )

            push!(S_po, S)
        end
    end
else
#     @load datadir("multiparamcont", "branches_predator_prey.jld2") branches
    @load datadir("multiparamcont", "atlas_predator_prey.jld2") S_eq S_po
    # @load datadir("atlas_predator_prey.jld2") S_eq S_po
end
# fixed point at origin
xy0 = [0., 0.] # initial condition to see bifurcation

prob_0 = BK.BifurcationProblem(predator_prey!, xy0, p, (@optic _.C),
    record_from_solution = (xy, p; k...) -> begin
    # x = xy[1]; y = xy[2]
    return (x₁ = xy[1], x₂ = xy[2], C = xy[end])
    end
)
opts_br = ContinuationPar(p_max = C_max, p_min = C_min, n_inversion = 8, nev = 2, a = 0.1)
br0 = BK.continuation(prob_0, PALC(), opts_br; normC = norminf, bothside = true)


prob = MPC.ManifoldProblem_BK(
                        prob_0, br0.sol[1].x, (@optic _.C), (@optic _.E);
                        record_from_solution = (X, p; k...) -> begin
                            return (x₁ = X[1], E = X[end], C = X[end-1])
                        end,
                        finalize_solution = (X,p) -> begin
                            C = X[end-1]
                            E = X[end]
                            keep = (C_min <= C <= C_max) && (E_min <= E<= E_max)
                            return keep
                        end,
                        )
if run_continuation
    S = MPC.continuation(prob,
                            Henderson(np0 = 20,
                                        θmin = 0.00001,
                                        use_curvature = true,
                                        use_tree = true,
                                    ),
                            CoveringPar(max_charts = 20000,
                                    max_steps = 10000,
                                    verbose = 0,
                                    newton_options = NewtonPar(tol = 1e-10),
                                    R0 = .04,
                                    ϵ = 0.1,
                                    delta_angle = 10.15,

                                    ))
    push!(S_eq, S);
    end 
#! end
# 71.453 s (46251940 allocations: 214.11 GiB)

# n_charts for 1e-7 tolerance: 3451
# n_charts for 1e-8 tolerance: 3651
# n_charts for 1e-9 tolerance: 4299
# n_charts for 1e-10 tolerance: 4730
# n_charts for 1e-11 tolerance: 4711
n_points = sum([length(S.atlas)*length(S.atlas[1].P) for S in vcat(S_eq, S_po)])

# we segment curves into stable and unstable:
function segment_curves(p, x, isstable)
	changes = findall(i -> isstable[i+1] != isstable[i], 1:length(isstable)-1)
	pushfirst!(changes, 1)
	push!(changes, length(isstable)-1)
	curvesx = [x[changes[i]:changes[i+1]] for i in 1:length(changes)-1]
	curvesp = [p[changes[i]:changes[i+1]] for i in 1:length(changes)-1]
	stabilities = isstable[changes[2:end]]
	return curvesp, curvesx, stabilities
end 


# scatterplot the special points
point_to_color = Dict(
    :fold => COLORS[3],
    :hopf => COLORS[4],
    :bp => COLORS[3]
)
point_to_marker = Dict(
    :fold => :circle,
    :hopf => :rect,
    :bp => :xcross,
)


# plot bifurcation diagram and solutions
fig = Figure(size = (figwidth, figheight));
axa = Axis(fig[1,1], ylabel = "predator pop. (a.u.)", ylabelsize = 14)

for b in [br, br_bp]
    x = b.x₁
    C = map(u -> u.p, b.sol)
    isstable = b.stable
	curvesp, curvesx, stabilities = segment_curves(C, x, isstable)
    for (C, x, s) in zip(curvesp, curvesx, stabilities)
        lines!(axa, C, x;
            linestyle = s ? :solid : :dot, color = "blue",
            linewidth = 3,
        )
    end
end


C = map(u -> u.p, br0.sol)
x = br0.branch.x₁
s =  br0.stable[1]
lines!(axa, C, x; 
    linestyle = s ? :solid : :dot, color = "green",
    linewidth = 3)

for b in [br_po1, br_po2]
    branch = b.γ.branch
    x_max = branch.max
    x_min = branch.min
    C = map(u -> u.p, b.γ.sol)
    isstable = b.stable
	C_Max, X_Max, Stab_Max = segment_curves(C, x_max, isstable)
	C_Min, X_Min, Stab_Min = segment_curves(C, x_min, isstable)

    for (C, x, s) in zip(C_Max, X_Max, Stab_Max)
        lines!(axa, C, x;
            linestyle = s ? :solid : :dot, color = "red",
            linewidth = 3,
        )
    end
    for (C, x, s) in zip(C_Min, X_Min, Stab_Min)
        lines!(axa, C, x;
            linestyle = s ? :solid : :dot, color = "red",
            linewidth = 3,
        )
    end

end

sp_bp = br.specialpoint[2]
C = sp_bp.param
x = sp_bp.printsol.x₁
scatter!(axa, [C], [x]; 
    label = "bp",
    marker = point_to_marker[:bp],
    color = point_to_color[:bp],
)

sp_bp = br.specialpoint[3]
C = sp_bp.param
x = sp_bp.printsol.x₁
scatter!(axa, [C], [x]; 
    label = "fold",
    marker = point_to_marker[:fold],
    color = point_to_color[:fold],
)


for sp in br.specialpoint[4:end-1]
    C = sp.param
    x = sp.printsol.x₁
    scatter!(axa, [C], [x]; 
        label = "hopf",
        marker = point_to_marker[:hopf],
        color = point_to_color[:hopf],
    )
end

Legend(
    fig[1, 1],
    axa,
    halign = 0.98,
    valign = 0.1, 
    tellwidth = false,
    tellheight = false,
    unique = true,
    orientation = :horizontal,
    patchsize = (5, 5)
    # margin = (10, 10, 10, 10)
)

axa.ylabelpadding = 15

axb = Axis(fig[2, 1], xlabel = "C", ylabel = "E", xlabelsize = 15, ylabelsize = 15);
ind_plot = u -> [u[end-1], u[end]]
for S in S_po
    for chart in S.atlas
        u0 = chart.u
        T = chart.Φ
        R = chart.R

        Φ = s -> u0 .+ T * s
        Pt = mapreduce(Φ, hcat, chart.P)
        Pt = hcat(Pt, Φ(chart.P[1]))
        Pt = map(ind_plot, eachcol(Pt))
        points2d = map(x -> Point2f(x[1], x[2]), Pt)
        color = MPC.is_on_boundary(chart) ?  HSV(40,30,60) : "red"
        plot!(axb, points2d, color = color, marker = :circle)
    end
end
xlims!(axb, C_min, C_max)
ylims!(axb, E_min, E_max)
linkxaxes!(axa, axb)
hidexdecorations!(axa, grid = false)

axc = Axis3(fig[:, 2], 
        zlabel = "", xlabel = "C", ylabel = "", 
        # title = "Attractors",
        zlabeloffset = 28,
       xlabelsize = 15
        )
# for (i, cont) in enumerate(S)
for cont in S_eq[1:end-1]
    MPC.plotd(axc, cont;
        draw_tangent = true,
        plot_center = false,
        draw_edges = false,
        ind_plot = u -> [u[3], u[4], u[1]],
        interior_color = "blue",
        # boundary_color = "yellow"
        )
end

MPC.plotd(axc, S_eq[end];
    draw_tangent = true,
    plot_center = false,
    draw_edges = false,
    ind_plot = u -> [u[3], u[4], u[1]],
    interior_color = "green",
    # boundary_color = "yellow"
    )


for cont in S_po
    MPC.plotd(axc, cont;
        draw_tangent = true,
        plot_center = false,
        draw_edges = false,
        interior_color = "red",
        # boundary_color = "yellow",
        ind_plot = u -> [u[end-1], u[end], maximum(u[1:end-3])] 
        )
end


# axc.xlabelsize = 20
# axc.ylabelsize = 20
# axc.zlabelsize = 20
# axc.xticklabelsize = 16
# axc.yticklabelsize = 16
# axc.zticklabelsize = 16
axc.xticklabelpad = 0
axc.yticklabelpad = 0
axc.zticklabelpad = 0
# axc.xticks = 0:0.3:0.6
# axc.yticks = [0.4, 0.6]
# xlims!(axc, C_min, C_max)
ylims!(axc, E_min-0.2, E_max+0.2)

axc.azimuth = 1.48π
axc.elevation = 0.12π

rowgap!(fig.layout, 0)
colgap!(fig.layout, 7)


label_axes!([axa, axb];
    labels = ['a', 'c'], add_box = false, halign = :left)
label_axes!([axc]; pad = 12,
    labels = ["b"], add_box = false, halign = :left)

fig


save(plotsdir("predator_prey_multiparamcont.png"), fig)

if run_continuation
    @save datadir("atlas_predator_prey.jld2") S_eq S_po
end


# NOTE: 
# 1. the theme uses a different marker/color on each plot run unless explicitly told otherwise 
# 2. number of tagent vectors needed for a chart should be compared to the number of points 
#    on the hilbert curve
# 3. use the function in .... which splits a bifurcation diagram by stability and then plot them
#   here is the code
# 4. Add on the supplementary section on local cont
# 5. x Give meaning axes labels and use the theming tool to label axes a, b, c, .... 