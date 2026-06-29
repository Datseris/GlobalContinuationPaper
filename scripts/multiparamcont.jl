using DrWatson
@quickactivate "GlobalContinuationPaper"
# include(srcdir("theme.jl"))
using MultiParamContinuation, BifurcationKit, LinearAlgebra
using GLMakie, JLD2
# include("plottings.jl")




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
C_min = 0.34; C_max = 0.48; E_min = 0.28; E_max = 0.53;
p = (A=2.0551, B=-2.6, C=0.4, D=1., E=0.4)

# initial condition to see bifurcation through hopf
xy0 = [0.7, 0.5]
# first find all bifurcations := all attractors

prob_bk = BK.BifurcationProblem(predator_prey!, xy0, p, (@optic _.C),
    record_from_solution = (xy, p; k...) -> begin
    # x = xy[1]; y = xy[2]
    return (x = xy[1], y = xy[2], C = xy[end])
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

# br = BK.bifurcationdiagram(prob_bk, PALC(), 3, opts_br, normC = norminf, bothside = true)
# scene = BK.plot(br)
# BifurcationDiagram(br)

# BK.plot(bif_diag)

# compute curve of equilibria in (C, E)-plane
# function hopf_to_periodic_orbit_and_continue_periodic_orbit(prob, br, idx)
# end

# function continue_sn_and_equillibria(prob, br, idx)
# end
run_continuation = false

if run_continuation
    sp = br.specialpoint[1:end-1]

    S = []
    for (i, s) in enumerate(sp)
        println("At index: ", i)
        if s.type ∈ [:endpoint, :bp]
            prob = MPC.ManifoldProblem_BK(
                                    prob_bk, br.sol[s.idx].x, (@optic _.C), (@optic _.E);
                                    record_from_solution = (X, p; k...) -> begin
                                        return (x = X[1], C = X[end], E = X[end-1])
                                    end,
                                    finalize_solution = (X,p) -> begin
                                        C = X[end-1]
                                        E = X[end]
                                        keep = (C_min <= C <= C_max) && (E_min <= E<= E_max)
                                        return keep
                                    end,
                                    )

            S_eq = MPC.continuation(prob,
                                    Henderson(np0 = 10,
                                                θmin = 0.00001,
                                                use_curvature = true,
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

            push!(S, S_eq)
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
                                        return (u3 = Max, C = X[end-1], E = X[end], period = X[end-2])
                                    end,
                                    finalize_solution = (X,p) -> begin
                                        C = X[end-1]
                                        E = X[end]
                                        keep = (C_min/2 <= C <= 2C_max) && (E_min/2 <= E <= 2E_max)
                                        return keep
                                    end,
                                    )

            S_po = MPC.continuation(prob,
                                    Henderson(np0 = 10,
                                            θmin = 0.0001,
                                            #   use_curvature = true,
                                            ),
                                    CoveringPar(max_charts = 20000,
                                            max_steps = 1000,
                                            verbose = 1,
                                            newton_options = NewtonPar(tol = 1e-10, verbose = false),
                                            R0 = .5,
                                            ϵ = 0.4,
                                            delta_angle = 4pi,
                                            ),
                                            verbose = 0
                                    )

            push!(S, S_po)
        end
    end
else
#     @load datadir("multiparamcont", "branches_predator_prey.jld2") branches
    @load datadir("multiparamcont", "atlas_predator_prey.jld2") S
end

    # fixed point at origin
xy0 = [0., 0.] # initial condition to see bifurcation

prob_0 = BK.BifurcationProblem(predator_prey!, xy0, p, (@optic _.C),
    record_from_solution = (xy, p; k...) -> begin
    # x = xy[1]; y = xy[2]
    return (x = xy[1], y = xy[2], C = xy[end])
    end
)
opts_br = ContinuationPar(p_max = C_max, p_min = C_min, n_inversion = 8, nev = 2, a = 0.1)
br0 = BK.continuation(prob_0, PALC(), opts_br; normC = norminf, bothside = true)


prob = MPC.ManifoldProblem_BK(
                        prob_0, br0.sol[1].x, (@optic _.C), (@optic _.E);
                        record_from_solution = (X, p; k...) -> begin
                            return (x = X[1], E = X[end], C = X[end-1])
                        end,
                        finalize_solution = (X,p) -> begin
                            C = X[end-1]
                            E = X[end]
                            keep = (C_min <= C <= C_max) && (E_min <= E<= E_max)
                            return keep
                        end,
                        )
if run_continuation
    S_eq0 = MPC.continuation(prob,
                            Henderson(np0 = 20,
                                        θmin = 0.00001,
                                        use_curvature = true,
                                        use_tree = true,
                                    ),
                            CoveringPar(max_charts = 20000,
                                    max_steps = 10000,
                                    verbose = 0,
                                    newton_options = NewtonPar(tol = 1e-6),
                                    R0 = .04,
                                    ϵ = 0.1,
                                    delta_angle = 10.15,

                                    ))
    push!(S, S_eq0)
end

if !run_continuation
    @load datadir("multiparamcont", "atlas_predator_prey.jld2") S
end


set_theme!(theme_latexfonts())

fig = Figure(size = (800, 400));
ax1 = Axis(fig[1,1], title = "Bifurcation diagram", ylabel = "x₁")

BK.plot!(ax1, br_po1, branchlabel = "PO (max)",
    branchcolor = "red", plotspecialpoints = false, putspecialptlegend = false,
    vars = (:C, :max))
BK.plot!(ax1, br_po2, branchcolor = "red",
    plotspecialpoints = false, putspecialptlegend = false, vars = (:C, :max))
# BK.plot!(ax1, branches[5], branchcolor = "red", plotspecialpoints = false,
#     putspecialptlegend = false, vars = (:C, :min))
BK.plot!(ax1, br_po1, branchlabel = "PO (min)",
    branchcolor = "magenta", plotspecialpoints = false, putspecialptlegend = false,
    vars = (:C, :min))
BK.plot!(ax1, br_po2, branchcolor = "magenta",
    plotspecialpoints = false, putspecialptlegend = false, vars = (:C, :min))
# BK.plot!(ax1, branches[5], branchcolor = "magenta", plotspecialpoints = false,
#     putspecialptlegend = false, vars = (:C, :min))
BK.plot!(ax1, br, branchlabel = "EQ", branchcolor = "blue");
BK.plot!(ax1, br_bp, branchcolor = "blue")
BK.plot!(ax1, br0, branchlabel = "EQ", branchcolor = "green");
xlims!(ax1, C_min, C_max+0.05)
# ax1.titlesize = 25
ax1.xlabelsize = 20
ax1.ylabelsize = 20
ax1.xticklabelsize = 16
ax1.yticklabelsize = 16
ax1.xticklabelpad = 0
ax1.yticklabelpad = 0
# ax1.ylabel = "x₁"

# leg = axislegend(ax1,
#     # position = :lb,  # right-top
#     labelsize = 17,
#     titlesize = 19,
#     rowgap = 1
#     # nbanks = 2
# )
# # leg.halign = :left
# leg.valign = :bottom
# fig
ax2 = Axis3(fig[1,2],
        zlabel = "", xlabel = "C", ylabel = "E",
        title = "Attractors",
        zlabeloffset = 28,
        )
for (i, cont) in enumerate(S)
    MPC.plotd(ax2, cont;
        draw_tangent = true,
        plot_center = false,
        draw_edges = false,
        ind_plot = (3,4,1),
        # colorrange = (i, i+1)
        )
end
# xlims!(ax2, C_min-0.2, C_max+0.2)
# ylims!(ax2, E_min-0.2, E_max+0.2)
# colgap!(fig.layout, -1)
# rowgap!(fig.layout, -1)
# ax2.titlesize = 25
ax2.xlabelsize = 20
ax2.ylabelsize = 20
ax2.zlabelsize = 20
ax2.xticklabelsize = 16
ax2.yticklabelsize = 16
ax2.zticklabelsize = 16
# ax2.xticklabelpad = 0
# ax2.yticklabelpad = 0
# ax2.zticklabelpad = 0
ax2.yticks = 0:0.2:0.6
# ax2.yticks = [0.4, 0.6]

fig

save(plotsdir("predator_prey_multiparamcont.png"), fig)
