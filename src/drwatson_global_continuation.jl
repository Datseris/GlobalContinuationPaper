using DrWatson, Attractors
using ProgressMeter
ENV["DRWATSON_WARN_DIRTY"] = false

"Modified `global_continuation` with `StabilityMeasuresAccumulator` that uses
DrWatson's `produce_or_load`. Different instances of ascm can be given
and different matching will happen without redoing the mapping."
function drwatson_global_continuation(
        acsm::AttractorSeedContinueMatch{<:StabilityMeasuresAccumulator}, pcurve, ics;
        samples_per_parameter = 1000,
        show_progress = true,
        prefix = "multinonlocalstab",
        filename = config -> savename(config; sigdigits = 8),
        path = "",
        kw = NamedTuple(),
    )

    # starting setup:
    accumulator = acsm.bmap
    prev_attractors = empty(extract_attractors(accumulator))
    attractors_cont = Dict[]
    quantifiers_cont = Dict[]
    N = samples_per_parameter
    additional_ics = typeof(current_state(Attractors.referenced_dynamical_system(accumulator)))[]
    progress = ProgressMeter.Progress(
        length(pcurve);
        desc = "Global continuation (DrWatson):", Attractors.PMKWARGS..., enabled = show_progress
    )

    for p in pcurve
        # closure function re-defined all the time for produce_or_load
        function continuation_step(p)
            set_parameters!(Attractors.referenced_dynamical_system(accumulator), p)
            reset_mapper!(accumulator)
            empty!(additional_ics)
            for att in values(prev_attractors)
                for u0 in ascm.seeding(att)
                    push!(additional_ics, u0)
                end
            end
            if ics isa PerParameterInitialConditions
                pics = ics.generator(p, N)
            else
                pics = ics
            end
            basins_fractions(accumulator, pics; N, additional_ics, show_progress = false, offset = 2)
            attractors = deepcopy(extract_attractors(accumulator))
            quantifiers, = finalize_accumulator(accumulator)
            data = @strdict attractors quantifiers p
            return data
        end
        # this actually runs the computationa
        data, _ = produce_or_load(continuation_step, p, path; filename, verbose = false, prefix, kw...)
        push!(attractors_cont, data["attractors"])
        push!(quantifiers_cont, data["quantifiers"])
        ProgressMeter.next!(progress; showvalues = [("prev. p", p),])
    end
    # matching
    rmaps = match_sequentially!(
        attractors_cont, acsm.matcher; pcurve, ds = Attractors.referenced_dynamical_system(accumulator)
    )
    quantifiers_cont = Attractors.accumulator_continuation_output(quantifiers_cont, rmaps)
    return quantifiers_cont, attractors_cont
end