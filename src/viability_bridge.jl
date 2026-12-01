# Live eco-evolutionary bridge declarations for the weak-dependency extension
# `QTLSimPopulationViabilityExt` (ext/QTLSimPopulationViabilityExt.jl).
#
# Loaded automatically by Julia whenever `PopulationViability` is loaded alongside `QTLSim`.
# Keeps `PopulationViability.jl` strictly MIT-licensed with zero GPL dependencies while
# enabling live diploid multi-locus `QTLSim` populations to drive `PopulationViability`'s
# extinction-vortex and genetic-rescue workflows.

function _require_pv_ext(fn::Symbol)
    ext = Base.get_extension(QTLSim, :QTLSimPopulationViabilityExt)
    ext === nothing &&
        throw(ErrorException("`$fn` requires `using PopulationViability` to activate the QTLSimPopulationViabilityExt extension."))
    return ext
end

"""
    qtsim_genetic_coupling(p::Params; load_spec=nothing, initial_lethal_equivalents=3.0,
                           initial_load_freqs=nothing, trait_arch=nothing,
                           donor_trait_offset=0.0, mating=:random,
                           kinship_method=:blocks, couple_trait_fitness=true,
                           couple_deleterious_load=true,
                           deleterious_mutation_rate=1e-4,
                           initial_trait_sd=nothing, max_genetic_pop=max(p.PopSize, 200),
                           ne_nc_ratio=1.0, ne_definition=nothing)

Construct a live `QTLSimGeneticCoupling <: PopulationViability.AbstractGeneticCoupling`
that wires diploid multi-locus [`World`](@ref) genomes and deleterious recessive load
([`DeleteriousLoadSpec`](@ref)) directly into `PopulationViability`'s extinction-vortex
and genetic-rescue engines.

Supports `mating = :random` or `mating = :minimum_kinship` (captive minimum-kinship
pairing via [`breed_minimum_kinship!`](@ref)), optional non-additive `trait_arch`
([`DominanceArchitecture`](@ref) / [`EpistasisArchitecture`](@ref) /
[`TraitArchitecture`](@ref)), and any pluggable
`EcologicalInterfaces.AbstractEffectiveSizeDefinition` (`ne_definition`).

Requires `using PopulationViability` (`QTLSimPopulationViabilityExt`).
"""
function qtsim_genetic_coupling(p::Params; kwargs...)
    ext = _require_pv_ext(:qtsim_genetic_coupling)
    return ext._qtsim_genetic_coupling(p; kwargs...)
end

"""
    coupled_extinction_vortex(demography, genetics_or_params; n0, horizon=50, n_reps=100,
                              quasi_extinction_threshold=1, affected_survival_stages=nothing,
                              conf=0.95, store_trajectories=false, rng=Xoshiro(1),
                              kwargs...)

Run a live coupled eco-evolutionary extinction-vortex PVA via
`PopulationViability.simulate_extinction_vortex`, pairing `demography`
(`PopulationViability.StochasticPVAModel`) with a live diploid multi-locus `QTLSim`
population (`QTLSimGeneticCoupling` from [`qtsim_genetic_coupling`](@ref), or constructed
directly from `Params` and keyword arguments).

Each generation couples demographic survival/reproduction (modulated by realised
deleterious load and adaptive trait match) with live `QTLSim` mating (random or
minimum-kinship), recombination, genetic drift, and deleterious load purging/fixation.

Requires `using PopulationViability` (`QTLSimPopulationViabilityExt`).
"""
function coupled_extinction_vortex(demography, genetics_or_params; kwargs...)
    ext = _require_pv_ext(:coupled_extinction_vortex)
    return ext._coupled_extinction_vortex(demography, genetics_or_params; kwargs...)
end

"""
    coupled_genetic_rescue(demography, genetics_or_params; n0, horizon=50, n_reps=100,
                           quasi_extinction_threshold=1, recovery_threshold=nothing,
                           pulse_size=5, migrant_times=Int[], frequency=0, start_time=1,
                           trigger_n=0.0, trigger_f=1.0, cooldown=1, max_events=horizon,
                           migrant_stage=nothing, outbreeding_penalty=0.0,
                           affected_survival_stages=nothing, conf=0.95,
                           rng=Xoshiro(1), kwargs...)

Evaluate scheduled, periodic, or threshold-triggered assisted gene flow / genetic rescue
on a live coupled `QTLSim` + `PopulationViability` eco-evolutionary population via
`PopulationViability.simulate_genetic_rescue`.

Migrant pulses introduce unrelated outbred donor genomes carrying independent recessive
alleles, immediately masking fixed/high-frequency recipient deleterious load, lowering
inbreeding ``F_t``, and quantifying extinction-probability reduction and recovery
probability.

Requires `using PopulationViability` (`QTLSimPopulationViabilityExt`).
"""
function coupled_genetic_rescue(demography, genetics_or_params; kwargs...)
    ext = _require_pv_ext(:coupled_genetic_rescue)
    return ext._coupled_genetic_rescue(demography, genetics_or_params; kwargs...)
end
