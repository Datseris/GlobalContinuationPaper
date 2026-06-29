using DrWatson
@quickactivate "GlobalContinuationPaper"
using DynamicalSystems
include(srcdir("theme.jl"))

r1 = 3.83
r2 = 3.87
N = 2000
rs = range(r1, r2; length = 200)

function logistic_rule(u, p, n)
    r = p[1]
    return SVector(r*u[1]*(1 - u[1]))
end

ds = DeterministicIteratedMap(logistic_rule, [0.5], [r1])

fig, axs = axesgrid(4,1; size = (figwidth÷2, figheight*2), xlabels = "r", sharex = true, ylabels = ["orbits", "recurr. rate", "perm. ent. 3", "continuation"])

for r in rs
    set_parameter!(ds, 1, r)
    X, t = trajectory(ds, 2000; Ttr = 100)
    x = X[:, 1]
    scatter!(axs[1], fill(r, length(x)), x; markersize = 1, color = (:black, 0.25))
    rr = recurrencerate(RecurrenceMatrix(x, 0.1))
    pe = entropy_normalized(SymbolicPermutation(; m = 3), x)
    scatter!(axs[2], r, rr; color = Cycled(3), marker = :circle, markersize = 10)
    scatter!(axs[3], r, pe; color = Cycled(4), marker = :circle, markersize = 10)
end

# Continuation
grid = (0:0.05:1, )
bmap = AttractorsViaRecurrences(ds, grid;
    # This guarantees that all attractors will have many points,
    # so that the PE can be estimated sufficiently accurately.
    store_once_per_cell = false, attractor_locate_steps = 2000
)
ics = [[0.1], [0.2]]
function pedist(A, B)
    peA = entropy_normalized(SymbolicPermutation(; m = 3), A[:, 1])
    peB = entropy_normalized(SymbolicPermutation(; m = 3), B[:, 1])
    return abs(peA - peB)
end
matcher = MatchBySSSetDistance(; distance = pedist, threshold = 0.05, use_vanished = true)
gca = AttractorSeedContinueMatch(bmap, matcher)

_, attractors_cont = global_continuation(gca, rs, 1, ics)

using Statistics: mean
plot_attractors_curves!(axs[end], attractors_cont, A -> mean(A[:, 1]), rs)


label_axes!(axs; halign = :right, add_box = true)
align_labels!(axs, :y)

display(fig)

# %%

wsave(plotsdir("chaos_chaos_transition.png"), fig)
