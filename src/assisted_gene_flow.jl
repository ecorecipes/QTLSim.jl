# Unidirectional & structured donor-to-recipient Assisted Gene Flow (AGF):
# configurable translocation schedules (pulse, periodic, triggered by N or F, custom),
# F1/F2 heterosis and recessive-load masking, adaptive trait shift, and outbreeding
# depression risk under epistatic breakdown or divergent local adaptation.

"""
    AGFSchedule(; mode=:pulse, n_migrants=5, times=Int[1], period=10, start=1,
                threshold_N=0, threshold_F=1.0, cooldown=1, max_events=typemax(Int),
                replace=false, predicate=nothing)

Configurable schedule for [`assisted_gene_flow`](@ref):

- `mode = :pulse`: introduce `n_migrants` donor individuals at generations in `times`.
- `mode = :periodic`: introduce `n_migrants` every `period` generations starting at `start`.
- `mode = :triggered_N`: trigger whenever recipient abundance `N <= threshold_N`.
- `mode = :triggered_F`: trigger whenever recipient inbreeding `F >= threshold_F`.
- `mode = :custom`: trigger whenever `predicate(gen, N, F)` returns `true`.

`cooldown` enforces a minimum gap between triggered events, `max_events` caps total
translocation events, and `replace = true` replaces randomly chosen resident slots (keeping
`N` fixed) while `replace = false` appends migrants up to `recipient.p.PopSize`.
"""
struct AGFSchedule{P}
    mode::Symbol
    n_migrants::Int
    times::Vector{Int}
    period::Int
    start::Int
    threshold_N::Int
    threshold_F::Float64
    cooldown::Int
    max_events::Int
    replace::Bool
    predicate::P
end

function AGFSchedule(; mode::Symbol=:pulse, n_migrants::Integer=5,
                     times::AbstractVector{<:Integer}=Int[1], period::Integer=10,
                     start::Integer=1, threshold_N::Integer=0, threshold_F::Real=1.0,
                     cooldown::Integer=1, max_events::Integer=typemax(Int),
                     replace::Bool=false, predicate=nothing)
    mode in (:pulse, :periodic, :triggered_N, :triggered_F, :custom) ||
        throw(ArgumentError("AGFSchedule mode must be :pulse, :periodic, :triggered_N, :triggered_F, or :custom; got :$mode"))
    m = Int(n_migrants)
    m >= 0 || throw(ArgumentError("n_migrants must be >= 0, got $n_migrants"))
    per = Int(period)
    per >= 1 || throw(ArgumentError("period must be >= 1, got $period"))
    st = Int(start)
    st >= 0 || throw(ArgumentError("start must be >= 0, got $start"))
    tn = Int(threshold_N)
    tn >= 0 || throw(ArgumentError("threshold_N must be >= 0, got $threshold_N"))
    tf = Float64(threshold_F)
    (isfinite(tf) && 0.0 <= tf <= 1.0) ||
        throw(ArgumentError("threshold_F must lie in [0, 1], got $threshold_F"))
    cd = Int(cooldown)
    cd >= 1 || throw(ArgumentError("cooldown must be >= 1, got $cooldown"))
    me = Int(max_events)
    me >= 0 || throw(ArgumentError("max_events must be >= 0, got $max_events"))
    if mode === :custom && predicate === nothing
        throw(ArgumentError("mode = :custom requires a callable `predicate(gen, N, F)`"))
    end
    return AGFSchedule{typeof(predicate)}(mode, m, sort(unique(Int.(times))), per, st, tn,
                                          tf,
                                          cd, me, replace, predicate)
end

function _agf_should_trigger(sched::AGFSchedule, gen::Int, N::Int, F::Float64,
                             events_used::Int, last_event_gen::Int)
    (events_used >= sched.max_events || sched.n_migrants <= 0) && return false
    if sched.mode === :pulse
        return gen in sched.times
    elseif sched.mode === :periodic
        return gen >= sched.start && (gen - sched.start) % sched.period == 0
    elseif sched.mode === :triggered_N
        return gen >= sched.start && (gen - last_event_gen) >= sched.cooldown &&
               N <= sched.threshold_N
    elseif sched.mode === :triggered_F
        return gen >= sched.start && (gen - last_event_gen) >= sched.cooldown &&
               isfinite(F) && F >= sched.threshold_F
    else
        return gen >= sched.start && (gen - last_event_gen) >= sched.cooldown &&
               Bool(sched.predicate(gen, N, F))
    end
end

# Copy individual `src_i`'s genome and environment from `donor` into slot `dst_i` of `recipient`
# without mutating `donor` (unidirectional translocation).
function _copy_individual!(recipient::World, dst_i::Int, donor::World, src_i::Int)
    genome_shape(recipient) == genome_shape(donor) ||
        throw(ArgumentError("incompatible genome shapes: recipient $(genome_shape(recipient)) vs donor $(genome_shape(donor))"))
    pr, pd = recipient.pool, donor.pool
    if pr === pd
        @inbounds for c in axes(recipient.chr, 2), k in axes(recipient.chr, 1)
            # Copy block rather than share if needed to preserve donor independence on mutation,
            # or share via BlockPool ref-counting (copy-on-write on mutate!).
            share!(pr, recipient.chr, LinearIndices(recipient.chr)[k, c, dst_i],
                   donor.chr[k, c, src_i])
        end
    elseif pr.B == pd.B
        for c in axes(recipient.chr, 2), k in axes(recipient.chr, 1)
            id = copyblock!(pr, pd, donor.chr[k, c, src_i], blocklen(pd, k))
            setslot!(pr, recipient.chr, k, c, dst_i, id)
        end
    else
        pr.n == 1 ||
            throw(ArgumentError("unidirectional copy across different block sizes requires NoTraits == 1"))
        g = genomes_of(donor, src_i)
        for c in axes(recipient.chr, 2)
            setchromosome!(pr, recipient.chr, c, dst_i, view(g, :, c))
        end
    end
    recipient.env[dst_i] = donor.env[src_i]
    tr, td = recipient.traits, donor.traits
    if tr !== nothing && td !== nothing
        @inbounds for r in 1:tr.n
            tr.E[r, dst_i] = td.E[r, src_i]
        end
    end
    return nothing
end

function _copy_load_individual!(rec_load::DeleteriousLoadState, dst_i::Int,
                                don_load::DeleteriousLoadState, src_i::Int)
    size(rec_load.hap, 1) == size(don_load.hap, 1) ||
        throw(DimensionMismatch("recipient and donor DeleteriousLoadState locus counts differ"))
    @inbounds for c in 1:2, l in axes(rec_load.hap, 1)
        rec_load.hap[l, c, dst_i] = don_load.hap[l, c, src_i]
    end
    return nothing
end

"""
    assisted_gene_flow!(recipient::World, donor::World, m::Integer,
                        rng::AbstractRNG=Xoshiro(1);
                        recipient_load=nothing, donor_load=nothing,
                        arch=nothing, replace::Bool=false) -> NamedTuple
    assisted_gene_flow!(recipient::World, donors::AbstractVector{World}, m::Integer,
                        rng::AbstractRNG=Xoshiro(1);
                        donor_weights=nothing, recipient_load=nothing,
                        donor_loads=nothing, arch=nothing,
                        replace::Bool=false) -> NamedTuple

Perform one unidirectional assisted gene flow translocation of `m` individuals from `donor`
(or a weighted mixture of structured `donors`) into `recipient` without modifying `donor`.

When `replace = false` (default), appends migrants up to `recipient.p.PopSize` (overflow
replaces randomly chosen resident slots); when `replace = true`, replaces `m` distinct
resident slots keeping `recipient.N` unchanged. Synchronously copies deleterious haplotypes
when `recipient_load` and `donor_load` (`donor_loads`) are provided, and updates phenotypes
via `develop!(recipient)` (or `develop!(recipient, arch)`).
"""
function assisted_gene_flow!(recipient::World, donor::World, m::Integer,
                             rng::AbstractRNG=Xoshiro(1);
                             recipient_load::Union{Nothing,DeleteriousLoadState}=nothing,
                             donor_load::Union{Nothing,DeleteriousLoadState}=nothing,
                             arch::Union{Nothing,DominanceArchitecture,
                                         EpistasisArchitecture,TraitArchitecture}=nothing,
                             replace::Bool=false)
    return assisted_gene_flow!(recipient, World[donor], m, rng; donor_weights=Float64[1.0],
                               recipient_load,
                               donor_loads=donor_load === nothing ? nothing :
                                           DeleteriousLoadState[donor_load], arch, replace)
end

function assisted_gene_flow!(recipient::World, donors::AbstractVector{World}, m::Integer,
                             rng::AbstractRNG=Xoshiro(1);
                             donor_weights::Union{Nothing,AbstractVector{<:Real}}=nothing,
                             recipient_load::Union{Nothing,DeleteriousLoadState}=nothing,
                             donor_loads::Union{Nothing,
                                                AbstractVector{DeleteriousLoadState}}=nothing,
                             arch::Union{Nothing,DominanceArchitecture,
                                         EpistasisArchitecture,TraitArchitecture}=nothing,
                             replace::Bool=false)
    nm = Int(m)
    nm >= 0 || throw(ArgumentError("m must be non-negative, got $m"))
    isempty(donors) && throw(ArgumentError("donors must be non-empty"))
    K_d = length(donors)
    wts = if donor_weights === nothing
        fill(1.0 / K_d, K_d)
    else
        length(donor_weights) == K_d ||
            throw(ArgumentError("donor_weights length must match donors length ($K_d)"))
        w = Float64.(collect(donor_weights))
        all(x -> isfinite(x) && x >= 0.0, w) && sum(w) > 0.0 ||
            throw(ArgumentError("donor_weights must be nonnegative with positive sum"))
        w ./ sum(w)
    end
    if recipient_load !== nothing
        donor_loads !== nothing && length(donor_loads) == K_d ||
            throw(ArgumentError("donor_loads matching donors must be provided with recipient_load"))
    end

    # Ensure pre-AGF phenotypes are up to date
    if arch === nothing
        develop!(recipient)
    else
        develop!(recipient, arch)
    end
    N_pre = recipient.N
    pre_mean = N_pre > 0 ? mean(view(recipient.phenotype, 1:N_pre)) : NaN
    pre_het = (recipient.p.Ploidy == 2 && N_pre > 0) ?
              (recipient_load !== nothing ? observed_heterozygosity(recipient_load) :
               observed_heterozygosity(recipient)) : NaN
    pre_rload = recipient_load !== nothing ? realized_load(recipient_load) : NaN
    pre_mload = recipient_load !== nothing ? masked_load(recipient_load) : NaN

    nm == 0 && return (; n_introduced=0, migrant_fraction=0.0,
            donor_sources=Tuple{Int,Int}[], recipient_slots=Int[],
            pre_mean_trait=pre_mean, post_mean_trait=pre_mean,
            adaptive_trait_shift=0.0, pre_heterozygosity=pre_het,
            post_heterozygosity=pre_het, pre_realized_load=pre_rload,
            post_realized_load=pre_rload, pre_masked_load=pre_mload,
            post_masked_load=pre_mload)

    cap = recipient.p.PopSize
    if recipient_load !== nothing
        cap = min(cap, size(recipient_load.hap, 3))
    end

    # Choose destination slots in recipient
    slots = Int[]
    new_N = N_pre
    if replace
        n_eff = min(nm, N_pre)
        perm = randperm(rng, N_pre)
        append!(slots, perm[1:n_eff])
    else
        n_append = min(nm, max(0, cap - N_pre))
        for k in 1:n_append
            push!(slots, N_pre + k)
        end
        new_N = N_pre + n_append
        rem_m = min(nm - n_append, N_pre)
        if rem_m > 0
            perm = randperm(rng, N_pre)
            append!(slots, perm[1:rem_m])
        end
    end

    # Draw donor individuals from structured donor demes according to donor_weights
    cdf = cumsum(wts)
    cdf[end] = 1.0
    donor_sources = Tuple{Int,Int}[]
    used_per_donor = [Set{Int}() for _ in 1:K_d]
    for dst_i in slots
        u = rand(rng)
        d_idx = min(K_d, searchsortedfirst(cdf, u))
        don = donors[d_idx]
        don.N >= 1 || throw(ArgumentError("donor $d_idx has N == 0"))
        # Sample without replacement within each donor while unused individuals remain
        src_i = if length(used_per_donor[d_idx]) < don.N
            cand = rand(rng, 1:don.N)
            while cand in used_per_donor[d_idx]
                cand = rand(rng, 1:don.N)
            end
            push!(used_per_donor[d_idx], cand)
            cand
        else
            rand(rng, 1:don.N)
        end
        _copy_individual!(recipient, dst_i, don, src_i)
        if recipient_load !== nothing
            _copy_load_individual!(recipient_load, dst_i, donor_loads[d_idx], src_i)
        end
        push!(donor_sources, (d_idx, src_i))
    end

    recipient.N = new_N
    if recipient_load !== nothing
        recipient_load.N = new_N
    end
    if arch === nothing
        develop!(recipient)
    else
        develop!(recipient, arch)
    end

    post_mean = new_N > 0 ? mean(view(recipient.phenotype, 1:new_N)) : NaN
    post_het = (recipient.p.Ploidy == 2 && new_N > 0) ?
               (recipient_load !== nothing ? observed_heterozygosity(recipient_load) :
                observed_heterozygosity(recipient)) : NaN
    post_rload = recipient_load !== nothing ? realized_load(recipient_load) : NaN
    post_mload = recipient_load !== nothing ? masked_load(recipient_load) : NaN
    n_intro = length(slots)
    m_frac = new_N > 0 ? n_intro / new_N : 0.0

    return (; n_introduced=n_intro, migrant_fraction=m_frac, donor_sources,
            recipient_slots=slots, pre_mean_trait=pre_mean, post_mean_trait=post_mean,
            adaptive_trait_shift=post_mean - pre_mean, pre_heterozygosity=pre_het,
            post_heterozygosity=post_het, pre_realized_load=pre_rload,
            post_realized_load=post_rload, pre_masked_load=pre_mload,
            post_masked_load=post_mload)
end

"""
    AGFResult

Multi-generation tracking result of [`assisted_gene_flow`](@ref), recording per-generation
recipient population size, mean trait, trait lag, observed heterozygosity, inbreeding
coefficient, realised & masked deleterious load, mean fitness, translocation event times,
F1 heterosis, F2 outbreeding/recombination effect, recessive load masking, adaptive trait
shift, and outbreeding depression risk.
"""
struct AGFResult
    generations::Vector{Int}
    popsize::Vector{Int}
    mean_trait::Vector{Float64}
    trait_lag::Vector{Float64}
    heterozygosity::Vector{Float64}
    inbreeding_F::Vector{Float64}
    realized_load::Vector{Float64}
    masked_load::Vector{Float64}
    mean_fitness::Vector{Float64}
    events::Vector{Int}
    total_migrants::Int
    f1_heterosis::Float64
    f2_outbreeding_effect::Float64
    load_masking::Float64
    adaptive_trait_shift::Float64
    outbreeding_depression_risk::Float64
    extinct::Bool
end

# Compute combined individual viability fitness (Gaussian stabilising trait selection ×
# deleterious recessive load multiplier).
function _agf_individual_fitness!(w::World, load::Union{Nothing,DeleteriousLoadState},
                                  optimum::Float64, couple_trait::Bool)
    N = w.N
    w_del = load === nothing ? nothing : deleterious_fitness(load)
    i2ω2 = 0.5 / (w.ω * w.ω)
    @inbounds for i in 1:N
        wt = if !couple_trait || w.p.Drift
            1.0
        else
            d = w.phenotype[i] - optimum
            exp(-(d * d) * i2ω2)
        end
        wd = w_del === nothing ? 1.0 : w_del[i]
        w.fitness[i] = clamp(wt * wd, 0.0, 1.0)
    end
    return w.fitness
end

"""
    assisted_gene_flow(recipient::World, donor::Union{World,AbstractVector{World}};
                       schedule::AGFSchedule=AGFSchedule(),
                       n_generations::Integer=20,
                       rng::AbstractRNG=Xoshiro(1),
                       donor_weights=nothing,
                       recipient_load=nothing, donor_load=nothing, donor_loads=nothing,
                       arch=nothing, optimum=recipient.θ,
                       couple_trait_fitness::Bool=true,
                       mating::Symbol=:random) -> AGFResult

Run a multi-generation recipient population trajectory under unidirectional or structured
assisted gene flow defined by `schedule`, operating on copies of `recipient` (and
`recipient_load`) so inputs are never mutated.

Explicitly tracks:
- `f1_heterosis`: mean fitness gain in the F1 generation immediately following the first AGF
  event relative to the pre-AGF generation.
- `f2_outbreeding_effect`: mean fitness change from F1 to F2 (negative when recombination
  breaks up co-adapted epistatic complexes or locally adapted alleles).
- `load_masking`: reduction in realised recessive load from pre-AGF to F1.
- `adaptive_trait_shift`: shift in mean phenotype toward `optimum` from generation 0 to end.
- `outbreeding_depression_risk`: `max(0.0, -f2_outbreeding_effect)` plus any immediate F1
  fitness drop when donor traits or epistasis conflict with recipient local adaptation.
"""
function assisted_gene_flow(recipient::World,
                            donor::Union{World,AbstractVector{World}};
                            schedule::AGFSchedule=AGFSchedule(),
                            n_generations::Integer=20, rng::AbstractRNG=Xoshiro(1),
                            donor_weights::Union{Nothing,AbstractVector{<:Real}}=nothing,
                            recipient_load::Union{Nothing,DeleteriousLoadState}=nothing,
                            donor_load::Union{Nothing,DeleteriousLoadState}=nothing,
                            donor_loads::Union{Nothing,
                                               AbstractVector{DeleteriousLoadState}}=nothing,
                            arch::Union{Nothing,DominanceArchitecture,
                                        EpistasisArchitecture,TraitArchitecture}=nothing,
                            optimum::Real=recipient.θ, couple_trait_fitness::Bool=true,
                            mating::Symbol=:random)
    T = Int(n_generations)
    T >= 1 || throw(ArgumentError("n_generations must be >= 1, got $n_generations"))
    mating in (:random, :minimum_kinship) ||
        throw(ArgumentError("mating must be :random or :minimum_kinship, got :$mating"))

    donors_vec = donor isa World ? World[donor] : collect(World, donor)
    dloads_vec = if donor_loads !== nothing
        collect(DeleteriousLoadState, donor_loads)
    elseif donor_load !== nothing
        DeleteriousLoadState[donor_load]
    else
        nothing
    end

    w = shared_copy(recipient)
    w.θ = Float64(optimum)
    rload = recipient_load === nothing ? nothing : copy(recipient_load)
    opt = Float64(optimum)

    gens = Int[]
    pops = Int[]
    mtraits = Float64[]
    tlags = Float64[]
    hets = Float64[]
    Fs = Float64[]
    rloads = Float64[]
    mloads = Float64[]
    mfits = Float64[]
    events = Int[]
    total_migs = 0
    last_ev = -schedule.cooldown

    # Helper to compute current F for triggering & logging
    function _curr_F(world::World, ld::Union{Nothing,DeleteriousLoadState})
        if ld !== nothing
            return inbreeding_coefficient(ld; reference=:founder)
        elseif world.p.Ploidy == 2
            return inbreeding_coefficient(world)
        else
            return 0.0
        end
    end

    pre_agf_fit = NaN
    pre_agf_rload = NaN
    f1_fit = NaN
    f1_rload = NaN
    f2_fit = NaN
    first_event_gen = -1

    for g in 0:T
        if w.extinct || w.N < w.p.Ploidy
            w.extinct = true
            break
        end
        if arch === nothing
            develop!(w)
        else
            develop!(w, arch)
        end
        F_now = _curr_F(w, rload)

        # Record pre-AGF baseline if this generation triggers the first event
        triggered = _agf_should_trigger(schedule, g, w.N, F_now, length(events), last_ev)
        if triggered
            if first_event_gen == -1
                _agf_individual_fitness!(w, rload, opt, couple_trait_fitness)
                pre_agf_fit = mean(view(w.fitness, 1:w.N))
                pre_agf_rload = rload === nothing ? 0.0 : realized_load(rload)
                first_event_gen = g
            end
            res_ev = assisted_gene_flow!(w, donors_vec, schedule.n_migrants, rng;
                                         donor_weights, recipient_load=rload,
                                         donor_loads=dloads_vec, arch,
                                         replace=schedule.replace)
            push!(events, g)
            total_migs += res_ev.n_introduced
            last_ev = g
            F_now = _curr_F(w, rload)
        end

        _agf_individual_fitness!(w, rload, opt, couple_trait_fitness)
        m_fit = mean(view(w.fitness, 1:w.N))
        m_tr = mean(view(w.phenotype, 1:w.N))
        het_now = if rload !== nothing
            observed_heterozygosity(rload)
        elseif w.p.Ploidy == 2
            observed_heterozygosity(w)
        else
            0.0
        end
        rl_now = rload === nothing ? 0.0 : realized_load(rload)
        ml_now = rload === nothing ? 0.0 : masked_load(rload)

        if first_event_gen != -1
            if g == first_event_gen + 1
                f1_fit = m_fit
                f1_rload = rl_now
            elseif g == first_event_gen + 2
                f2_fit = m_fit
            end
        end

        push!(gens, g)
        push!(pops, w.N)
        push!(mtraits, m_tr)
        push!(tlags, opt - m_tr)
        push!(hets, het_now)
        push!(Fs, F_now)
        push!(rloads, rl_now)
        push!(mloads, ml_now)
        push!(mfits, m_fit)

        g == T && break

        # Reproduce next generation using weighted fecundity selection (preserving N or BH)
        empty!(w.survivors)
        weigh!(w)
        w.extinct && break
        noff = w.p.Demography === :fixed ? w.N : noffspring(w, rng)
        if noff < w.p.Ploidy
            w.extinct = true
            break
        end
        if mating === :minimum_kinship && w.p.Ploidy == 2
            breed_minimum_kinship!(w, rng; n_offspring=noff, load=rload, mutate=true,
                                   swap=true)
        else
            w.Noff = noff
            esd = envsd(w.p)
            allpts = w.p.CrossoverModel === :all
            parents = Vector{Tuple{Int,Int}}(undef, noff)
            @inbounds for j in 1:noff
                if w.p.Ploidy == 1
                    p1 = weighted_parent(w, rng)
                    parents[j] = (p1, p1)
                    nb = size(w.chr, 1)
                    for k in 1:nb
                        share!(w.pool, w.schr, nb * (j - 1) + k, w.chr[nb * (p1 - 1) + k])
                    end
                else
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
                end
                newenv!(w, j, esd, rng)
            end
            if rload !== nothing
                reproduce_load!(rload, parents, rng; mutate=true)
            end
            mutate!(w, rng)
            swapbuffers!(w)
        end
        w.gen += 1
    end

    f1_het = (isfinite(f1_fit) && isfinite(pre_agf_fit)) ? (f1_fit - pre_agf_fit) : 0.0
    f2_eff = (isfinite(f2_fit) && isfinite(f1_fit)) ? (f2_fit - f1_fit) : 0.0
    l_mask = (isfinite(pre_agf_rload) && isfinite(f1_rload)) ? (pre_agf_rload - f1_rload) :
             0.0
    shift = length(mtraits) >= 2 ? (mtraits[end] - mtraits[1]) : 0.0
    out_risk = max(0.0, -f2_eff) + max(0.0, -f1_het)

    return AGFResult(gens, pops, mtraits, tlags, hets, Fs, rloads, mloads, mfits, events,
                     total_migs, f1_het, f2_eff, l_mask, shift, out_risk, w.extinct)
end
