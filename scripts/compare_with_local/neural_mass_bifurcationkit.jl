using DrWatson
@quickactivate "GlobalContinuationPaper"
using BifurcationKit, Setfield
const BK = BifurcationKit

using LinearAlgebra: norm
norminf(x) = norm(x, Inf)

# vector field
function TMvf!(dz, z, p, t = 0)
	(;J, α, E0, τ, τD, τF, U0) = p
	E, x, u = z
	SS0 = J * u * x * E + E0
	SS1 = α * log(1 + exp(SS0 / α))
	dz[1] = (-E + SS1) / τ
	dz[2] =	(1.0 - x) / τD - u * x * E
	dz[3] = (U0 - u) / τF +  U0 * (1.0 - u) * E
	dz
end

# parameter values
par_tm = (α = 1.4, τ = 0.013, J = 3.07, E0 = -2.0, τD = 0.20, U0 = 0.3, τF = 1.5)

# initial condition
z0 = [0.238616, 0.982747, 0.367876]

# Bifurcation Problem
prob = BifurcationProblem(TMvf!, z0, par_tm, (@optic _.E0);
	record_from_solution = (x, p; k...) -> (E = x[1], x = x[2], u = x[3]),
)

# continuation options
opts_br = ContinuationPar(p_min = -2.0, p_max = -1.0, dsmax = 0.05)

# continuation of equilibria
@time br = BifurcationKit.continuation(prob, PALC(tangent=Bordered()), opts_br;
	plot = false, normC = norminf
)

# Okay, now get the bifurcation curves to plot. This is really hard...
E = br.E
p = br.param
isstable = br.stable
# we segment curves into stable and unstable:
function segment_curves(p, E, isstable)
	changes = findall(i -> isstable[i+1] != isstable[i], 1:length(isstable)-1)
	pushfirst!(changes, 1)
	push!(changes, length(isstable)-1)
	curvesE = [E[changes[i]:changes[i+1]] for i in 1:length(changes)-1]
	curvesp = [p[changes[i]:changes[i+1]] for i in 1:length(changes)-1]
	stabilities = isstable[changes[2:end]]
	return curvesp, curvesE, stabilities
end

curvesp_fp, curvesE_fp, stabilities_fp = segment_curves(p, E, isstable)

# Continue now with the periodic orbit
# using Orthogonal Collocation

args_po = (
	record_from_solution = (x, p; k...) -> begin
		xtt = get_periodic_orbit(p.prob, x, p.p)
		return (max = maximum(xtt[1,:]),
				min = minimum(xtt[1,:]),
				period = getperiod(p.prob, x, p.p))
	end,
	# we use the supremum norm
	normC = norminf,
)

# continuation parameters
opts_po_cont = ContinuationPar(
	opts_br; ds = 0.001, dsmin = 1e-4, dsmax = 0.1,
	max_steps = 110,
	tol_stability = 1e-5
)

br_pocoll = @time BifurcationKit.continuation(
	# we want to branch form the 4th bif. point
	br, 4, opts_po_cont,
	# we want to use the Collocation method to locate PO, with polynomial degree 4
	PeriodicOrbitOCollProblem(50, 4; meshadapt = true);
	# regular continuation options
	args_po...
)

# Wow, this takes 20 seconds or so.
# Our entire algorithm takes 1 second, including finding the fractions...

# okay now lets plot the new branch.
p = br_pocoll.param
E = br_pocoll.max
isstable = br_pocoll.stable
curvesp_lc, curvesE_lc, stabilities_lc = segment_curves(p, E, isstable)
