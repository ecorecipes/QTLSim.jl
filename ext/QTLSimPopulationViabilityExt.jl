"""
    QTLSimPopulationViabilityExt

Weak-dependency package extension bridging `QTLSim.jl` (GPLv3+) into
`PopulationViability.jl` (MIT) via `PopulationViability`'s generic
`AbstractGeneticCoupling` / `AbstractGeneticState` hook protocol.

Wires live diploid multi-locus `QTLSim` populations (quantitative trait genomes,
non-additive dominance/epistasis architectures, deleterious recessive load, purging,
random or minimum-kinship mating, and assisted gene flow from unrelated outbred donors)
directly into `PopulationViability.simulate_extinction_vortex`,
`PopulationViability.simulate_genetic_rescue`, and `EcologicalInterfaces` resilience and
effective-size evaluation workflows.
"""
module QTLSimPopulationViabilityExt

using EcologicalInterfaces: EcologicalInterfaces, AbstractEffectiveSizeDefinition,
                            AdditiveVarianceEffectiveSize, EffectiveSizeEstimate,
                            EvolutionaryRescueResilience, InbreedingEffectiveSize,
                            PersistenceResilience, ProportionalEffectiveSize,
                            ResilienceEstimate, TemporalHarmonicEffectiveSize,
                            VarianceEffectiveSize, effective_size, evaluate_resilience
using PopulationViability: PopulationViability, AbstractGeneticCoupling,
                           AbstractGeneticState, ExtinctionVortexSpec, GeneticRescueSpec,
                           StochasticPVAModel, apply_gene_flow!, baseline_coupling,
                           genetic_fecundity_factor, genetic_fitness_factor,
                           genetic_summary, init_genetic_state,
                           simulate_extinction_vortex, simulate_genetic_rescue,
                           step_genetics!
using QTLSim: QTLSim, DeleteriousLoadSpec, DeleteriousLoadState, DominanceArchitecture,
              EpistasisArchitecture, Params, TraitArchitecture, World,
              breed_minimum_kinship!, checkparams, deleterious_fitness, develop!, envVar,
              gamete_blocks!, geneticVar, genomes, ibd_sharing, inbreeding_coefficient,
              init_deleterious_load, init_env!, masked_load, moveoptimum!, mutate!,
              mutate_load!, newenv!, observed_heterozygosity, realized_load,
              reproduce_load!, setgenomes!, share!, swapbuffers!, tag_founders!,
              weighted_parent, weighted_parent_except
using Random: AbstractRNG, Xoshiro, randperm
using Statistics: mean, var

"""
    QTLSimGeneticCoupling <: PopulationViability.AbstractGeneticCoupling

Immutable live individual-based multi-locus genetic coupling specification backed by
`QTLSim.World` and `QTLSim.DeleteriousLoadState`, implementing `PopulationViability`'s
generic genetic coupling protocol (`init_genetic_state`, `step_genetics!`,
`genetic_fitness_factor`, `apply_gene_flow!`, `genetic_summary`, `baseline_coupling`).
"""
struct QTLSimGeneticCoupling{D<:Union{Nothing,AbstractEffectiveSizeDefinition}} <:
       AbstractGeneticCoupling
    params::Params
    load_spec::Union{Nothing,DeleteriousLoadSpec}
    initial_lethal_equivalents::Float64
    initial_load_freqs::Union{Nothing,Vector{Float64}}
    trait_arch::Union{Nothing,TraitArchitecture}
    donor_trait_offset::Float64
    mating::Symbol
    kinship_method::Symbol
    couple_trait_fitness::Bool
    couple_deleterious_load::Bool
    relative_fitness::Bool
    deleterious_mutation_rate::Float64
    initial_trait_sd::Float64
    max_genetic_pop::Int
    ne_nc_ratio::Float64
    ne_definition::D
end

"""
    QTLSimGeneticState <: PopulationViability.AbstractGeneticState

Mutable per-replicate live genetic state carrying a `QTLSim.World`, optional
`QTLSim.DeleteriousLoadState`, donor allele-frequency profile, baseline outbred fitness
`w0_del`, realised fitness factor, IBD inbreeding coefficient `F`, effective population
size `Ne`, realised/masked genetic load, observed heterozygosity, and trait mean/variance.
"""
mutable struct QTLSimGeneticState{D<:Union{Nothing,AbstractEffectiveSizeDefinition}} <:
               AbstractGeneticState
    coupling::QTLSimGeneticCoupling{D}
    world::World
    load::Union{Nothing,DeleteriousLoadState}
    donor_freqs::Vector{Float64}
    w0_del::Float64
    F::Float64
    Ne::Float64
    ne_history::Vector{Float64}
    fitness_factor::Float64
    realized_load::Float64
    masked_load::Float64
    heterozygosity::Float64
    mean_trait::Float64
    trait_variance::Float64
end

function _normalize_trait_arch(arch)
    arch === nothing && return nothing
    arch isa TraitArchitecture && return arch
    arch isa DominanceArchitecture && return TraitArchitecture(arch.additive, arch, nothing)
    arch isa EpistasisArchitecture && return TraitArchitecture(arch.additive, nothing, arch)
    return throw(ArgumentError("trait_arch must be nothing, DominanceArchitecture, EpistasisArchitecture, or TraitArchitecture"))
end

function _qtsim_genetic_coupling(p::Params;
                                 load_spec::Union{Nothing,DeleteriousLoadSpec}=nothing,
                                 initial_lethal_equivalents::Real=3.0,
                                 initial_load_freqs::Union{Nothing,
                                                           AbstractVector{<:Real}}=nothing,
                                 trait_arch=nothing, donor_trait_offset::Real=0.0,
                                 mating::Symbol=:random, kinship_method::Symbol=:blocks,
                                 couple_trait_fitness::Bool=false,
                                 couple_deleterious_load::Bool=true,
                                 relative_fitness::Bool=true,
                                 deleterious_mutation_rate::Real=1e-4,
                                 initial_trait_sd::Union{Nothing,Real}=nothing,
                                 max_genetic_pop::Integer=max(p.PopSize, 200),
                                 ne_nc_ratio::Real=1.0,
                                 ne_definition::Union{Nothing,
                                                      AbstractEffectiveSizeDefinition}=nothing)
    checkparams(p)
    p.Ploidy == 2 ||
        throw(ArgumentError("QTLSimGeneticCoupling requires diploid Params (Ploidy == 2)"))
    p.NoTraits == 1 ||
        throw(ArgumentError("QTLSimGeneticCoupling currently supports NoTraits == 1"))
    mating in (:random, :minimum_kinship) ||
        throw(ArgumentError("mating must be :random or :minimum_kinship, got :$mating"))
    kinship_method in (:blocks, :ibd, :molecular, :ibs) ||
        throw(ArgumentError("kinship_method must be :blocks, :ibd, :molecular, or :ibs; got :$kinship_method"))
    B0 = Float64(initial_lethal_equivalents)
    (isfinite(B0) && B0 >= 0.0) ||
        throw(ArgumentError("initial_lethal_equivalents must be finite and non-negative"))
    mu_d = Float64(deleterious_mutation_rate)
    (isfinite(mu_d) && mu_d >= 0.0) ||
        throw(ArgumentError("deleterious_mutation_rate must be finite and non-negative"))
    cap = Int(max_genetic_pop)
    cap >= 4 || throw(ArgumentError("max_genetic_pop must be >= 4, got $max_genetic_pop"))
    r_ne = Float64(ne_nc_ratio)
    (isfinite(r_ne) && 0.0 < r_ne <= 1.0) ||
        throw(ArgumentError("ne_nc_ratio must lie in (0, 1], got $ne_nc_ratio"))
    if ne_definition isa ProportionalEffectiveSize
        r_ne = clamp(ne_definition.rho, 1e-4, 1.0)
    end

    # Default deleterious architecture: many low-frequency partially recessive loci so
    # outbred founders carry high masked load B0 with low baseline realised load.
    eff_load_spec = if load_spec !== nothing
        load_spec
    elseif couple_deleterious_load && B0 > 0.0
        n_loci = max(300, ceil(Int, 100.0 * B0))
        DeleteriousLoadSpec(n_loci; s=0.25, h=0.02, mutation_rate=mu_d, recomb_mean=Inf)
    else
        nothing
    end
    freqs_clean = initial_load_freqs === nothing ? nothing :
                  Float64.(collect(initial_load_freqs))
    ta = _normalize_trait_arch(trait_arch)
    tr_sd = initial_trait_sd === nothing ? sqrt(max(geneticVar(p), 0.0) / (2.0 * p.NoQTL)) :
            Float64(initial_trait_sd)

    return QTLSimGeneticCoupling{typeof(ne_definition)}(p, eff_load_spec, B0, freqs_clean,
                                                        ta, Float64(donor_trait_offset),
                                                        mating, kinship_method,
                                                        couple_trait_fitness,
                                                        couple_deleterious_load,
                                                        relative_fitness, mu_d, tr_sd, cap,
                                                        r_ne, ne_definition)
end

function QTLSimGeneticCoupling(p::Params; kwargs...)
    return _qtsim_genetic_coupling(p; kwargs...)
end

function PopulationViability.baseline_coupling(c::QTLSimGeneticCoupling)
    return QTLSimGeneticCoupling{typeof(c.ne_definition)}(c.params, nothing, 0.0, nothing,
                                                          c.trait_arch,
                                                          c.donor_trait_offset, c.mating,
                                                          c.kinship_method,
                                                          c.couple_trait_fitness, false,
                                                          c.relative_fitness, 0.0,
                                                          c.initial_trait_sd,
                                                          c.max_genetic_pop, c.ne_nc_ratio,
                                                          c.ne_definition)
end

function _develop_state!(w::World, ta::Union{Nothing,TraitArchitecture})
    if ta === nothing
        develop!(w)
    else
        develop!(w, ta)
    end
    return nothing
end

function _compute_individual_fitness!(w::World, load::Union{Nothing,DeleteriousLoadState},
                                      c::QTLSimGeneticCoupling, w0_del::Float64)
    N = w.N
    w_del = (c.couple_deleterious_load && load !== nothing) ? deleterious_fitness(load) :
            nothing
    i2ω2 = 0.5 / (w.ω * w.ω)
    fit_sum = 0.0
    inv_w0 = (c.relative_fitness && w0_del > 0.0) ? (1.0 / w0_del) : 1.0
    @inbounds for i in 1:N
        wt = if !c.couple_trait_fitness || w.p.Drift
            1.0
        else
            d = w.phenotype[i] - w.θ
            exp(-(d * d) * i2ω2)
        end
        wd_raw = w_del === nothing ? 1.0 : w_del[i]
        # Store raw combined fitness on w.fitness for intra-population purging selection
        w.fitness[i] = clamp(wt * wd_raw, 0.0, 1.0)
        # Demographic survival factor is relative to outbred founder load when relative_fitness=true
        wd_demo = w_del === nothing ? 1.0 : min(1.0, wd_raw * inv_w0)
        fit_sum += clamp(wt * wd_demo, 0.0, 1.0)
    end
    return N > 0 ? fit_sum / N : 0.0
end

function _refresh_summary!(st::QTLSimGeneticState)
    w = st.world
    c = st.coupling
    N = w.N
    if N <= 0
        st.fitness_factor = 0.0
        st.realized_load = 1.0
        st.masked_load = 0.0
        st.heterozygosity = 0.0
        st.F = 1.0
        st.Ne = 0.0
        st.mean_trait = NaN
        st.trait_variance = NaN
        return st
    end
    st.fitness_factor = _compute_individual_fitness!(w, st.load, c, st.w0_del)
    if st.load !== nothing
        st.realized_load = realized_load(st.load)
        st.masked_load = masked_load(st.load)
        st.heterozygosity = observed_heterozygosity(st.load)
    else
        st.realized_load = 0.0
        st.masked_load = 0.0
        st.heterozygosity = observed_heterozygosity(w)
    end
    # Exact genome-wide IBD inbreeding coefficient from tagged founder blocks
    # (monotone under drift, immune to purifying selection, and drops in F1 upon gene flow)
    v_ibd = ibd_sharing(w).ind[1]
    st.F = isnan(v_ibd) ? 0.0 : clamp(v_ibd, 0.0, 1.0)
    st.mean_trait = mean(view(w.phenotype, 1:N))
    st.trait_variance = N >= 2 ? var(view(w.genotype, 1:N)) : 0.0
    return st
end

function PopulationViability.init_genetic_state(c::QTLSimGeneticCoupling{D}, n0::Real,
                                                rng::AbstractRNG) where {D}
    n_init = clamp(round(Int, c.ne_nc_ratio * Float64(n0)), 2, c.max_genetic_pop)
    p_cap = Params(c.params; PopSize=c.max_genetic_pop)
    # Use single-locus blocks (blocksize=1) so block identity is exact locus-level IBD
    # without crossover recutting inside multi-locus blocks.
    w = World(p_cap; blocksize=1)
    w.N = n_init
    if c.initial_trait_sd > 0.0
        G0 = c.initial_trait_sd .* randn(rng, p_cap.NoQTL, 2, n_init)
        setgenomes!(w, G0)
    end
    tag_founders!(w)
    init_env!(w, rng)
    _develop_state!(w, c.trait_arch)

    load = if c.load_spec !== nothing
        init_deleterious_load(c.load_spec, n_init, rng; capacity=c.max_genetic_pop,
                              freqs=c.initial_load_freqs,
                              target_B=c.initial_load_freqs === nothing ?
                                       c.initial_lethal_equivalents : nothing)
    else
        nothing
    end

    w0_del = load !== nothing ? max(1e-6, mean(deleterious_fitness(load))) : 1.0

    # Independent outbred donor carries low background deleterious allele frequencies
    # so donor haplotypes mask recipient recessive homozygotes upon translocation.
    donor_freqs = if load !== nothing
        L = length(load.spec.s)
        fill(0.005, L)
    else
        Float64[]
    end

    ne0 = Float64(n_init)
    st = QTLSimGeneticState{D}(c, w, load, donor_freqs, w0_del, 0.0, ne0, Float64[ne0],
                               1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    _refresh_summary!(st)
    return st
end

@inline function PopulationViability.genetic_fitness_factor(st::QTLSimGeneticState)
    return st.fitness_factor
end

function PopulationViability.apply_gene_flow!(st::QTLSimGeneticState, n_migrants::Real,
                                              census_size::Real, rng::AbstractRNG;
                                              outbreeding_penalty::Real=0.0)
    nm = round(Int, Float64(n_migrants))
    nm <= 0 && return 1.0
    w = st.world
    c = st.coupling
    cap = c.max_genetic_pop
    N_pre = w.N
    N_pre <= 0 && return 1.0

    # Determine slots in live genetic pool for migrants (scale with ne_nc_ratio if < 1)
    n_gen_mig = clamp(max(1, round(Int, c.ne_nc_ratio * nm)), 1, cap)
    n_append = min(n_gen_mig, max(0, cap - N_pre))
    slots = Int[]
    for k in 1:n_append
        push!(slots, N_pre + k)
    end
    rem_m = min(n_gen_mig - n_append, N_pre)
    if rem_m > 0
        perm = randperm(rng, N_pre)
        for k in 1:rem_m
            push!(slots, perm[k])
        end
    end
    new_N = N_pre + n_append

    # Synthesise unrelated outbred donor individuals (unique blocks -> 0 IBD kinship with residents)
    L_qtl = w.p.NoQTL
    esd = sqrt(max(envVar(w.p), 0.0))
    per_allele_shift = c.donor_trait_offset / (2.0 * L_qtl)
    buf = Vector{Float64}(undef, L_qtl)
    for dst_i in slots
        for ch in 1:2
            @inbounds for l in 1:L_qtl
                buf[l] = per_allele_shift + c.initial_trait_sd * randn(rng)
            end
            QTLSim.setchromosome!(w.pool, w.chr, ch, dst_i, buf)
        end
        w.env[dst_i] = esd * randn(rng)
        if st.load !== nothing
            L_del = size(st.load.hap, 1)
            @inbounds for l in 1:L_del
                # Donor carries wild-type at loci drifted to high frequency in recipient,
                # with low independent background deleterious allele frequency.
                qf = st.donor_freqs[l]
                st.load.hap[l, 1, dst_i] = rand(rng) < qf ? 0x01 : 0x00
                st.load.hap[l, 2, dst_i] = rand(rng) < qf ? 0x01 : 0x00
            end
        end
    end

    w.N = new_N
    if st.load !== nothing
        st.load.N = new_N
    end
    _develop_state!(w, c.trait_arch)
    _refresh_summary!(st)

    m_frac = Float64(nm) / (Float64(census_size) + Float64(nm))
    return 1.0 - 2.0 * m_frac * (1.0 - m_frac) * Float64(outbreeding_penalty)
end

# Realised Crow-Kimura effective population size from parental gamete contributions.
function _realised_crow_kimura_ne(N_parents::Int, parents::Vector{Tuple{Int,Int}})
    N_parents <= 1 && return 1.0
    ks = zeros(Int, N_parents)
    @inbounds for (p1, p2) in parents
        ks[p1] += 1
        ks[p2] += 1
    end
    kbar = sum(ks) / N_parents
    kbar <= 0.0 && return 1.0
    vk = 0.0
    @inbounds for k in ks
        d = k - kbar
        vk += d * d
    end
    vk /= N_parents
    num = N_parents * kbar - 1.0
    den = kbar - 1.0 + vk / kbar
    (num > 0.0 && den > 0.0) || return max(1.0, Float64(N_parents))
    return clamp(num / den, 1.0, 4.0 * Float64(N_parents))
end

function PopulationViability.step_genetics!(st::QTLSimGeneticState, census_size::Real,
                                            rng::AbstractRNG)
    c = st.coupling
    w = st.world
    n_target = clamp(round(Int, c.ne_nc_ratio * Float64(census_size)), 0, c.max_genetic_pop)
    if n_target < 2 || w.N < 2
        w.N = n_target
        if st.load !== nothing
            st.load.N = n_target
        end
        _refresh_summary!(st)
        return st
    end

    # Snapshot pre-step F, V_A, and allele freqs for pluggable Ne definitions
    F_prev = st.F
    va_prev = st.trait_variance
    p_prev = if c.ne_definition isa VarianceEffectiveSize && st.load !== nothing
        QTLSim._allele_freqs(st.load)
    else
        nothing
    end

    # Optional moving optimum advance
    moveoptimum!(w, rng)
    _compute_individual_fitness!(w, st.load, c, st.w0_del)

    # Ensure at least two parents have positive weight for reproduction (soft purging)
    n_parents = w.N
    n_pos = 0
    wsum = 0.0
    @inbounds for i in 1:n_parents
        wi = w.fitness[i]
        if wi > 0.0
            n_pos += 1
            wsum += wi
        end
    end
    if n_pos < 2
        @inbounds for i in 1:n_parents
            w.fitness[i] = max(w.fitness[i], 1e-6)
        end
        wsum = sum(view(w.fitness, 1:n_parents))
    end

    # Build cumulative fitness weights for weighted random mating (purging exposed recessives)
    empty!(w.survivors)
    append!(w.survivors, 1:n_parents)
    w.nsurv = n_parents
    if length(w.cumw) < n_parents
        resize!(w.cumw, n_parents)
    end
    acc = 0.0
    @inbounds for i in 1:n_parents
        acc += w.fitness[i]
        w.cumw[i] = acc
    end
    w.wsum = acc
    w.weighted = true

    parents = Vector{Tuple{Int,Int}}(undef, n_target)
    if c.mating === :minimum_kinship
        # Filter to viable parents (above lethal floor) then run minimum-kinship pairing
        viable = Int[i for i in 1:n_parents if w.fitness[i] > 0.0]
        if length(viable) < 2
            viable = collect(1:n_parents)
        end
        empty!(w.survivors)
        append!(w.survivors, viable)
        w.nsurv = length(viable)
        res_mk = breed_minimum_kinship!(w, rng; method=c.kinship_method,
                                        n_offspring=n_target, load=st.load, mutate=true,
                                        swap=true)
        parents = res_mk.parents
    else
        w.Noff = n_target
        esd = sqrt(max(envVar(w.p), 0.0))
        allpts = w.p.CrossoverModel === :all
        @inbounds for j in 1:n_target
            p1 = weighted_parent(w, rng)
            p2 = weighted_parent(w, rng)
            tries = 1
            while p2 == p1
                p2 = tries < 100 ? weighted_parent(w, rng) :
                     weighted_parent_except(w, rng, p1)
                tries += 1
            end
            parents[j] = (p1, p2)
            gamete_blocks!(w, 1, j, p1, rng, w.p.RecombPoissonMean, allpts)
            gamete_blocks!(w, 2, j, p2, rng, w.p.RecombPoissonMean, allpts)
            newenv!(w, j, esd, rng)
        end
        if st.load !== nothing
            reproduce_load!(st.load, parents, rng; mutate=true)
        end
        mutate!(w, rng)
        swapbuffers!(w)
    end

    w.gen += 1
    _develop_state!(w, c.trait_arch)
    _refresh_summary!(st)

    # Evaluate Ne under pluggable ne_definition (or realised Crow-Kimura by default)
    ck_ne = _realised_crow_kimura_ne(n_parents, parents)
    push!(st.ne_history, ck_ne)
    ned = c.ne_definition
    if ned === nothing
        st.Ne = ck_ne
    elseif ned isa ProportionalEffectiveSize
        st.Ne = max(1.0, effective_size(ned, Float64(census_size)).value)
    elseif ned isa InbreedingEffectiveSize
        est = effective_size(ned, clamp(F_prev, 0.0, 1.0), clamp(st.F, 0.0, 1.0))
        st.Ne = isfinite(est.value) && est.value > 0.0 ? est.value : ck_ne
    elseif ned isa AdditiveVarianceEffectiveSize
        est = effective_size(ned, va_prev, st.trait_variance)
        st.Ne = isfinite(est.value) && est.value > 0.0 ? est.value : ck_ne
    elseif ned isa VarianceEffectiveSize && p_prev !== nothing && st.load !== nothing
        est = effective_size(ned, p_prev, QTLSim._allele_freqs(st.load))
        st.Ne = isfinite(est.value) && est.value > 0.0 ? est.value : ck_ne
    elseif ned isa TemporalHarmonicEffectiveSize
        est = effective_size(ned, st.ne_history)
        st.Ne = isfinite(est.value) && est.value > 0.0 ? est.value : ck_ne
    else
        st.Ne = ck_ne
    end
    return st
end

function PopulationViability.genetic_summary(st::QTLSimGeneticState)
    return (; F=st.F, Ne=st.Ne, fitness_factor=st.fitness_factor,
            realized_load=st.realized_load, masked_load=st.masked_load,
            heterozygosity=st.heterozygosity, mean_trait=st.mean_trait,
            trait_variance=st.trait_variance)
end

# ==============================================================================
# High-Level Live Coupled Workflows
# ==============================================================================

const _VORTEX_KWS = (:n0, :horizon, :n_reps, :quasi_extinction_threshold,
                     :affected_survival_stages, :conf, :store_trajectories, :rng)

const _RESCUE_KWS = (:n0, :horizon, :n_reps, :quasi_extinction_threshold,
                     :recovery_threshold, :pulse_size, :migrant_times, :frequency,
                     :start_time, :trigger_n, :trigger_f, :cooldown, :max_events,
                     :migrant_stage, :outbreeding_penalty, :affected_survival_stages, :conf,
                     :rng)

function _split_kwargs(kwargs, target_keys)
    t_kw = Pair{Symbol,Any}[]
    c_kw = Pair{Symbol,Any}[]
    for (k, v) in pairs(kwargs)
        if k in target_keys
            push!(t_kw, k => v)
        else
            push!(c_kw, k => v)
        end
    end
    return (; t_kw...), (; c_kw...)
end

function _coupled_extinction_vortex(demography::StochasticPVAModel,
                                    coupling::QTLSimGeneticCoupling; n0,
                                    horizon::Integer=50, n_reps::Integer=100,
                                    quasi_extinction_threshold::Real=1,
                                    affected_survival_stages::Union{Nothing,
                                                                    AbstractVector{<:Integer}}=nothing,
                                    conf::Real=0.95, store_trajectories::Bool=false,
                                    rng::AbstractRNG=Xoshiro(1))
    spec = ExtinctionVortexSpec(demography; genetics=coupling, n0, horizon, n_reps,
                                quasi_extinction_threshold, affected_survival_stages, conf,
                                store_trajectories)
    return simulate_extinction_vortex(spec; rng)
end

function _coupled_extinction_vortex(demography::StochasticPVAModel, p::Params; kwargs...)
    v_kw, c_kw = _split_kwargs(kwargs, _VORTEX_KWS)
    coupling = _qtsim_genetic_coupling(p; c_kw...)
    return _coupled_extinction_vortex(demography, coupling; v_kw...)
end

function _coupled_genetic_rescue(demography::StochasticPVAModel,
                                 coupling::QTLSimGeneticCoupling; n0, horizon::Integer=50,
                                 n_reps::Integer=100, quasi_extinction_threshold::Real=1,
                                 recovery_threshold::Union{Nothing,Real}=nothing,
                                 pulse_size::Real=5,
                                 migrant_times::AbstractVector{<:Integer}=Int[],
                                 frequency::Integer=0, start_time::Integer=1,
                                 trigger_n::Real=0.0, trigger_f::Real=1.0,
                                 cooldown::Integer=1, max_events::Integer=horizon,
                                 migrant_stage::Union{Nothing,Integer}=nothing,
                                 outbreeding_penalty::Real=0.0,
                                 affected_survival_stages::Union{Nothing,
                                                                 AbstractVector{<:Integer}}=nothing,
                                 conf::Real=0.95, rng::AbstractRNG=Xoshiro(1))
    ms = migrant_stage === nothing ? size(demography.U, 1) : Int(migrant_stage)
    spec = GeneticRescueSpec(demography; genetics=coupling, n0, horizon, n_reps,
                             quasi_extinction_threshold, recovery_threshold, pulse_size,
                             migrant_times, frequency, start_time, trigger_n, trigger_f,
                             cooldown, max_events, migrant_stage=ms, outbreeding_penalty,
                             affected_survival_stages, conf)
    return simulate_genetic_rescue(spec; rng)
end

function _coupled_genetic_rescue(demography::StochasticPVAModel, p::Params; kwargs...)
    r_kw, c_kw = _split_kwargs(kwargs, _RESCUE_KWS)
    coupling = _qtsim_genetic_coupling(p; c_kw...)
    return _coupled_genetic_rescue(demography, coupling; r_kw...)
end

end # module QTLSimPopulationViabilityExt
