using DrWatson
@quickactivate "FrameworkGlobalStability"
using Attractors
using OrdinaryDiffEqVerner
import SciMLLogging

# Neural mass model as in
# https://bifurcationkit.github.io/BifurcationKitDocs.jl/stable/tutorials/ode/tutorialsODE/#Neural-mass-equation-(Hopf-aBS)

function neural_mass_rule(z, p, t)
	@unpack J, α, E0, τ, τD, τF, U0 = p
	E, x, u = z
	SS0 = J * u * x * E + E0
	SS1 = α * log(1 + exp(SS0 / α))
	dz1 = (-E + SS1) / τ
	dz2 =	(1.0 - x) / τD - u * x * E
	dz3 = (U0 - u) / τF +  U0 * (1.0 - u) * E
	SVector(dz1, dz2, dz3)
end

p0 = (α = 1.5, τ = 0.013, J = 3.07, E0 = -2.0, τD = 0.200, U0 = 0.3, τF = 1.5, τS = 0.007)
p0 = ntuple2dict(p0) # make it mutable
z0 = [10.0, 0.982747, 0.367876]

# Use `verbose = false` option because there are unstable initial conditions
neural_mass = CoupledODEs(neural_mass_rule, z0, p0;
	diffeq = (verbose = SciMLLogging.None(), alg = Vern9(), abstol = 1e-9, reltol = 1e-9)
)

# Compute attractors at a range with multstability
E0_multi = -1.75
set_parameter!(neural_mass, :E0, E0_multi)
# Define some arbitrarily large enough grid
density = 51
Eg = range(0, 30; length = density)
xg = range(0, 2; length = density)
ug = range(0, 2; length = density)
grid = (Eg, xg, ug)

# Default bmap
bmap = AttractorsViaRecurrences(
    neural_mass, grid;
    consecutive_recurrences = 1000,
	sparse = true,
	store_once_per_cell = false,
)

bmap = StabilityMeasuresAccumulator(bmap)

using Random: Xoshiro
sampler, = statespace_sampler(grid, 1234)

# ics = StateSpaceSet([SVector{3}(sampler()) for _ in 1:1000])
# set_parameter!(neural_mass, :E0, -1.472)
# fs, labels = basins_fractions(bmap, ics)

# continuation
# here we use a special distance; first, distance is
# computed between maximum of first dimension, which is also what is plotted.
# second, distance is always infinite between the two different classes of attractors:
# amplitude of limit cycle larger than some Eampl threshold, or below that.

function special_distance(A, B)
	Eampl = 15
	class(x) = maximum(x) - minimum(x) > Eampl
	if class(A[:, 1]) == class(B[:, 1])
		return abs(maximum(A[:, 1]) - maximum(B[:, 1]))
	else
		return Inf
	end
end

rsc = AttractorSeedContinueMatch(bmap, MatchBySSSetDistance(distance = special_distance))

# parameter curve
E0_range = reverse(range(-2, -1.0; length = 201))

quantifiers_curves, attractors_info = global_continuation(
    rsc, E0_range, :E0, sampler, samples_per_parameter = 5000,
)

fractions_curves = quantifiers_curves["basin_fraction"]

# fig = basins_curves_plot(fractions_curves, E0_range)

# So easy... ;)

# %% Plot
using CairoMakie
attractor_to_real = [A -> maximum(x[1] for x in A), A -> maximum(x[1] for x in A) - minimum(x[1] for x in A)]
fig = plot_basins_attractors_curves(fractions_curves, attractors_info, attractor_to_real, E0_range)
# wsave(papersdir("figures", "neuralmass_attractors.png"), fig)
fig