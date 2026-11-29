# The population as an attributed C-set (ACSet): the abstract counterpart of the
# kernel's arrays. `lift` and `lower!` translate between the two.
#
#     Allele ──owner──▶ Individual        effect : Allele → ℝ
#                                         env, genotype, phenotype, fitness : Individual → ℝ
#
# An individual owns `Ploidy·NoQTL` alleles; its genotype is the sum of its alleles'
# effects (QTSim `CaclGenotype`) and its phenotype is genotype + env.

@present SchPopulation(FreeSchema) begin
    Individual::Ob
    Allele::Ob
    owner::Hom(Allele, Individual)

    Effect::AttrType
    effect::Attr(Allele, Effect)

    Trait::AttrType
    env::Attr(Individual, Trait)
    genotype::Attr(Individual, Trait)
    phenotype::Attr(Individual, Trait)
    fitness::Attr(Individual, Trait)
end

@acset_type PopulationACSet(SchPopulation, index=[:owner])

"The population ACSet, with `Float64` allele effects and traits."
const Population = PopulationACSet{Float64,Float64}

population_schema() = SchPopulation
function population_schema(kind::Symbol)
    kind === :flat && return SchPopulation
    kind === :structured && return SchStructuredPopulation
    throw(ArgumentError("population_schema kind must be :flat or :structured; got :$kind"))
end

"""
The population ACSet of a model of several traits: the same schema, with vector-valued
allele effects and traits (one entry per trait). Only the attribute types change.
"""
const TraitPopulation = PopulationACSet{Vector{Float64},Vector{Float64}}

function lift(w::World)
    w.traits === nothing || return lift_traits(w)
    p = w.p
    pop = Population()
    N, L, P = w.N, p.NoQTL, p.Ploidy
    add_parts!(pop, :Individual, N)
    G = genomes(w)
    @inbounds for i in 1:N
        set_subpart!(pop, i, :env, w.env[i])
        set_subpart!(pop, i, :genotype, w.genotype[i])
        set_subpart!(pop, i, :phenotype, w.phenotype[i])
        set_subpart!(pop, i, :fitness, w.fitness[i])
        for c in 1:P, l in 1:L
            a = add_part!(pop, :Allele)
            set_subpart!(pop, a, :owner, i)
            set_subpart!(pop, a, :effect, G[l, c, i])
        end
    end
    pop
end

# genotype via the preimage owner⁻¹(i), which `incident` returns
function genotypes(pop::Population)
    N = nparts(pop, :Individual)
    eff = pop[:, :effect]
    g = zeros(Float64, N)
    @inbounds for i in 1:N
        for a in incident(pop, i, :owner)
            g[i] += eff[a]
        end
    end
    g
end

phenotypes(pop::Population) = genotypes(pop) .+ pop[:, :env]

function lift_traits(w::World)
    p = w.p
    pop = TraitPopulation()
    N, L, P = w.N, p.NoQTL, p.Ploidy
    add_parts!(pop, :Individual, N)
    G = genomes(w)
    E, Gt, Z = (QTLSim.traitvalues(w; what) for what in (:env, :genotype, :phenotype))
    for i in 1:N
        set_subpart!(pop, i, :env, E[:, i])
        set_subpart!(pop, i, :genotype, Gt[:, i])
        set_subpart!(pop, i, :phenotype, Z[:, i])
        set_subpart!(pop, i, :fitness, [w.fitness[i]])
        for c in 1:P, l in 1:L
            a = add_part!(pop, :Allele)
            set_subpart!(pop, a, :owner, i)
            set_subpart!(pop, a, :effect, G[:, l, c, i])
        end
    end
    pop
end

# a genotype is the sum of the effect vectors of the preimage owner⁻¹(i)
genotypes(pop::TraitPopulation) =
    [reduce(+, (pop[a, :effect] for a in incident(pop, i, :owner))) for i in 1:nparts(pop, :Individual)]
phenotypes(pop::TraitPopulation) = genotypes(pop) .+ pop[:, :env]

function lower!(pop::TraitPopulation, w::World)
    p = w.p
    n, N = p.NoTraits, nparts(pop, :Individual)
    w.traits === nothing && throw(ArgumentError("a population of several traits for a World of one trait"))
    (p.Demography === :fixed ? N == p.PopSize : 1 <= N <= p.PopSize) ||
        throw(ArgumentError("the population has $N individuals; the World holds PopSize = $(p.PopSize)"))
    G = zeros(n, p.NoQTL, p.Ploidy, N)
    for i in 1:N
        as = incident(pop, i, :owner)
        length(as) == p.NoQTL * p.Ploidy || throw(ArgumentError("individual $i has $(length(as)) alleles"))
        for (k, a) in enumerate(as)
            G[:, (k - 1) % p.NoQTL + 1, (k - 1) ÷ p.NoQTL + 1, i] = pop[a, :effect]
        end
    end
    setgenomes!(w, G)
    for i in 1:N
        w.traits.E[:, i] = pop[i, :env]
    end
    w.N = N
    QTLSim.develop!(w)
end

# alleles of each individual in stored order, reshaped column-major to (L, P)
function genome_from_acset(pop::Population, L::Int, P::Int)
    N = nparts(pop, :Individual)
    eff = pop[:, :effect]
    genome = zeros(Float64, L, P, N)
    @inbounds for i in 1:N
        as = incident(pop, i, :owner)
        length(as) == L * P ||
            throw(ArgumentError("individual $i has $(length(as)) alleles, expected $(L*P)"))
        for (k, a) in enumerate(as)
            genome[(k - 1) % L + 1, (k - 1) ÷ L + 1, i] = eff[a]
        end
    end
    genome
end

function lower!(pop::Population, w::World)
    p = w.p
    n = nparts(pop, :Individual)
    (p.Demography === :fixed ? n == p.PopSize : 1 <= n <= p.PopSize) ||
        throw(ArgumentError("the population has $n individuals; the World holds PopSize = $(p.PopSize)" *
                            (p.Demography === :fixed ? "" : " at most")))
    setgenomes!(w, genome_from_acset(pop, p.NoQTL, p.Ploidy))
    w.env[1:n] .= pop[:, :env]
    w.N = n
    QTLSim.develop!(w)                 # keep genotype and phenotype in step with the new genomes
end


# =======================================================================================
# Isomorphism-invariant multi-sort population ACSet (`SchStructuredPopulation`, Phase D.2)
# =======================================================================================
#
# Six biological sorts with explicit foreign-key structure (no reliance on part insertion
# order):
#
#     Allele ──allele_hap──▶ Haplotype ──hap_ind──▶ Individual ──ind_deme──▶ Deme
#        │                                               ▲
#        └──allele_locus──▶ Locus                        └──trait_ind── Trait
#
# Attributes:
#     Deme       : deme_name, deme_size
#     Individual : ind_sex, ind_id
#     Haplotype  : hap_ploidy_slot
#     Locus      : locus_name, locus_position, locus_effect
#     Allele     : allele_state
#     Trait      : trait_name, trait_value

@present SchStructuredPopulation(FreeSchema) begin
    Deme::Ob
    Individual::Ob
    Haplotype::Ob
    Locus::Ob
    Allele::Ob
    Trait::Ob

    ind_deme::Hom(Individual, Deme)
    hap_ind::Hom(Haplotype, Individual)
    allele_hap::Hom(Allele, Haplotype)
    allele_locus::Hom(Allele, Locus)
    trait_ind::Hom(Trait, Individual)

    Name::AttrType
    Slot::AttrType
    Pos::AttrType
    AlleleVal::AttrType
    TraitVal::AttrType

    deme_name::Attr(Deme, Name)
    deme_size::Attr(Deme, Slot)

    ind_sex::Attr(Individual, Name)
    ind_id::Attr(Individual, Name)

    hap_ploidy_slot::Attr(Haplotype, Slot)

    locus_name::Attr(Locus, Name)
    locus_position::Attr(Locus, Pos)
    locus_effect::Attr(Locus, Pos)

    allele_state::Attr(Allele, AlleleVal)

    trait_name::Attr(Trait, Name)
    trait_value::Attr(Trait, TraitVal)
end

@acset_type StructuredPopulationACSet(
    SchStructuredPopulation,
    index=[:ind_deme, :hap_ind, :allele_hap, :allele_locus, :trait_ind]
)

"Multi-sort isomorphism-invariant population ACSet for one quantitative trait."
const StructuredPopulation = StructuredPopulationACSet{String,Int,Float64,Float64,Float64}

"Multi-sort isomorphism-invariant population ACSet for several correlated traits."
const StructuredTraitPopulation = StructuredPopulationACSet{String,Int,Float64,Vector{Float64},Float64}

structured_population_schema() = SchStructuredPopulation

# Permutation-invariant floating-point sum: sorting terms makes the derived genotype and
# phenotype attributes bit-identical under every permutation of loci and haplotypes.
_canonical_sum(vals::AbstractVector{Float64}) = isempty(vals) ? 0.0 : sum(sort!(copy(vals)))

function _build_structured_population(ws::AbstractVector{World};
                                      deme_names = nothing,
                                      ind_sex = "hermaphrodite",
                                      ind_ids = nothing,
                                      phased::Bool = false,
                                      locus_names = nothing,
                                      locus_positions = nothing,
                                      locus_effects = nothing)
    isempty(ws) && throw(ArgumentError("cannot build a population ACSet from zero demes"))
    p0 = first(ws).p
    L, P, nt = p0.NoQTL, p0.Ploidy, p0.NoTraits
    is_multi = first(ws).traits !== nothing
    for (d, w) in enumerate(ws)
        (w.p.NoQTL == L && w.p.Ploidy == P && w.p.NoTraits == nt && (w.traits !== nothing) == is_multi) ||
            throw(ArgumentError("all demes must share NoQTL ($L), Ploidy ($P), and NoTraits ($nt); deme $d differs"))
    end
    D = length(ws)
    Ntot = sum(w -> w.N, ws)
    deme_names === nothing || length(deme_names) == D ||
        throw(ArgumentError("deme_names has length $(length(deme_names)), expected $D"))
    ind_ids === nothing || length(ind_ids) == Ntot ||
        throw(ArgumentError("ind_ids has length $(length(ind_ids)), expected $Ntot"))
    ind_sex isa AbstractVector && length(ind_sex) != Ntot &&
        throw(ArgumentError("ind_sex vector has length $(length(ind_sex)), expected $Ntot"))
    locus_names === nothing || length(locus_names) == L ||
        throw(ArgumentError("locus_names has length $(length(locus_names)), expected $L"))
    locus_positions === nothing || length(locus_positions) == L ||
        throw(ArgumentError("locus_positions has length $(length(locus_positions)), expected $L"))
    effs = if locus_effects === nothing
        ones(Float64, L)
    else
        length(locus_effects) == L ||
            throw(ArgumentError("locus_effects has length $(length(locus_effects)), expected $L"))
        e = Float64[Float64(x) for x in locus_effects]
        any(x -> !isfinite(x) || x == 0.0, e) &&
            throw(ArgumentError("locus_effects must be finite and nonzero"))
        e
    end

    pop = is_multi ? StructuredTraitPopulation() : StructuredPopulation()
    add_parts!(pop, :Locus, L)
    for l in 1:L
        set_subpart!(pop, l, :locus_name, locus_names === nothing ? "" : String(locus_names[l]))
        set_subpart!(pop, l, :locus_position, locus_positions === nothing ? 0.0 : Float64(locus_positions[l]))
        set_subpart!(pop, l, :locus_effect, effs[l])
    end

    add_parts!(pop, :Deme, D)
    ind_counter = 0
    for (d, w) in enumerate(ws)
        set_subpart!(pop, d, :deme_name, deme_names === nothing ? "" : String(deme_names[d]))
        set_subpart!(pop, d, :deme_size, w.N)
        G = genomes(w)
        if is_multi
            E = QTLSim.traitvalues(w; what = :env)
        end
        for i in 1:w.N
            ind_counter += 1
            ind = add_part!(pop, :Individual;
                            ind_deme = d,
                            ind_sex = ind_sex isa AbstractVector ? String(ind_sex[ind_counter]) : String(ind_sex),
                            ind_id = ind_ids === nothing ? "" : String(ind_ids[ind_counter]))
            for c in 1:P
                h = add_part!(pop, :Haplotype;
                              hap_ind = ind,
                              hap_ploidy_slot = phased ? c : 0)
                for l in 1:L
                    st = if is_multi
                        effs[l] == 1.0 ? Vector{Float64}(G[:, l, c, i]) : Vector{Float64}(G[:, l, c, i] ./ effs[l])
                    else
                        effs[l] == 1.0 ? Float64(G[l, c, i]) : Float64(G[l, c, i] / effs[l])
                    end
                    add_part!(pop, :Allele; allele_hap = h, allele_locus = l, allele_state = st)
                end
            end
            if is_multi
                for k in 1:nt
                    gk = _canonical_sum(Float64[G[k, l, c, i] for c in 1:P for l in 1:L])
                    ek = Float64(E[k, i])
                    add_part!(pop, :Trait; trait_name = "env_$k", trait_ind = ind, trait_value = ek)
                    add_part!(pop, :Trait; trait_name = "genotype_$k", trait_ind = ind, trait_value = gk)
                    add_part!(pop, :Trait; trait_name = "phenotype_$k", trait_ind = ind, trait_value = gk + ek)
                end
                add_part!(pop, :Trait; trait_name = "fitness", trait_ind = ind, trait_value = Float64(w.fitness[i]))
            else
                gi = _canonical_sum(Float64[G[l, c, i] for c in 1:P for l in 1:L])
                ei = Float64(w.env[i])
                add_part!(pop, :Trait; trait_name = "env", trait_ind = ind, trait_value = ei)
                add_part!(pop, :Trait; trait_name = "genotype", trait_ind = ind, trait_value = gi)
                add_part!(pop, :Trait; trait_name = "phenotype", trait_ind = ind, trait_value = gi + ei)
                add_part!(pop, :Trait; trait_name = "fitness", trait_ind = ind, trait_value = Float64(w.fitness[i]))
            end
        end
    end
    pop
end

function to_population_acset(w::World;
                             deme_name = "",
                             ind_sex = "hermaphrodite",
                             ind_ids = nothing,
                             phased::Bool = false,
                             locus_names = nothing,
                             locus_positions = nothing,
                             locus_effects = nothing)
    dnames = deme_name == "" ? nothing : [String(deme_name)]
    _build_structured_population([w]; deme_names = dnames, ind_sex, ind_ids, phased,
                                 locus_names, locus_positions, locus_effects)
end

function to_population_acset(s::Stratified;
                             deme_names = nothing,
                             ind_sex = "hermaphrodite",
                             ind_ids = nothing,
                             phased::Bool = false,
                             locus_names = nothing,
                             locus_positions = nothing,
                             locus_effects = nothing)
    _build_structured_population(s.demes; deme_names, ind_sex, ind_ids, phased,
                                 locus_names, locus_positions, locus_effects)
end

# Additive genotype on a StructuredPopulationACSet, computed via hom incidence (order-independent)
function genotypes(pop::StructuredPopulation)
    N = nparts(pop, :Individual)
    g = zeros(Float64, N)
    buf = Float64[]
    @inbounds for i in 1:N
        empty!(buf)
        for h in incident(pop, i, :hap_ind)
            for a in incident(pop, h, :allele_hap)
                l = pop[a, :allele_locus]
                push!(buf, pop[l, :locus_effect] * pop[a, :allele_state])
            end
        end
        g[i] = isempty(buf) ? 0.0 : sum(sort!(buf))
    end
    g
end

function genotypes(pop::StructuredTraitPopulation)
    N = nparts(pop, :Individual)
    N == 0 && return Vector{Float64}[]
    # infer trait dimensionality from the first allele or env_k traits
    nt = nparts(pop, :Allele) > 0 ? length(pop[1, :allele_state]) :
         count(t -> startswith(pop[t, :trait_name], "env_"), incident(pop, 1, :trait_ind))
    out = Vector{Vector{Float64}}(undef, N)
    bufs = [Float64[] for _ in 1:nt]
    for i in 1:N
        foreach(empty!, bufs)
        for h in incident(pop, i, :hap_ind)
            for a in incident(pop, h, :allele_hap)
                l = pop[a, :allele_locus]
                eff = pop[l, :locus_effect]
                st = pop[a, :allele_state]
                for k in 1:nt
                    push!(bufs[k], eff * st[k])
                end
            end
        end
        out[i] = Float64[isempty(bufs[k]) ? 0.0 : sum(sort!(bufs[k])) for k in 1:nt]
    end
    out
end

function phenotypes(pop::StructuredPopulation)
    g = genotypes(pop)
    N = nparts(pop, :Individual)
    z = copy(g)
    for i in 1:N
        for t in incident(pop, i, :trait_ind)
            if pop[t, :trait_name] == "env"
                z[i] += pop[t, :trait_value]
                break
            end
        end
    end
    z
end

function phenotypes(pop::StructuredTraitPopulation)
    g = genotypes(pop)
    N = nparts(pop, :Individual)
    out = [copy(v) for v in g]
    for i in 1:N
        nt = length(out[i])
        for t in incident(pop, i, :trait_ind)
            nm = pop[t, :trait_name]
            if startswith(nm, "env_")
                k = tryparse(Int, SubString(nm, 5))
                if k !== nothing && 1 <= k <= nt
                    out[i][k] += pop[t, :trait_value]
                end
            end
        end
    end
    out
end

# Canonical locus ordering for round-trip to dense arrays: ascending locus_position when distinct
function _canonical_locus_order(pop::StructuredPopulationACSet)
    L = nparts(pop, :Locus)
    pos = Float64[pop[l, :locus_position] for l in 1:L]
    length(unique(pos)) == L ? sortperm(pos) : collect(1:L)
end

function from_population_acset!(pop::StructuredPopulationACSet, w::World; deme::Integer = 1)
    p = w.p
    D = nparts(pop, :Deme)
    1 <= deme <= D || throw(ArgumentError("deme index $deme out of range 1:$D"))
    is_multi = pop isa StructuredTraitPopulation
    is_multi == (w.traits !== nothing) ||
        throw(ArgumentError("trait arity mismatch between ACSet ($(is_multi ? "multi-trait" : "one-trait")) and World (NoTraits = $(p.NoTraits))"))
    L = nparts(pop, :Locus)
    L == p.NoQTL || throw(ArgumentError("ACSet has $L loci; World expects NoQTL = $(p.NoQTL)"))

    locus_order = _canonical_locus_order(pop)
    locus_idx = Dict{Int,Int}(l => idx for (idx, l) in enumerate(locus_order))
    inds = sort!(collect(Int, incident(pop, deme, :ind_deme)))
    N = length(inds)
    (p.Demography === :fixed ? N == p.PopSize : 1 <= N <= p.PopSize) ||
        throw(ArgumentError("deme $deme has $N individuals; World holds PopSize = $(p.PopSize)" *
                            (p.Demography === :fixed ? "" : " at most")))

    P = p.Ploidy
    G = is_multi ? zeros(Float64, p.NoTraits, L, P, N) : zeros(Float64, L, P, N)
    seen = falses(L)
    for (ii, ind) in enumerate(inds)
        haps = collect(Int, incident(pop, ind, :hap_ind))
        length(haps) == P || throw(ArgumentError("individual $ind has $(length(haps)) haplotypes, expected Ploidy = $P"))
        slots = Int[pop[h, :hap_ploidy_slot] for h in haps]
        if sort(slots) == collect(1:P)
            haps = haps[sortperm(slots)]
        else
            sort!(haps)
        end
        for (c, h) in enumerate(haps)
            fill!(seen, false)
            as = incident(pop, h, :allele_hap)
            length(as) == L || throw(ArgumentError("haplotype $h has $(length(as)) alleles, expected $L"))
            for a in as
                l_part = pop[a, :allele_locus]
                l = locus_idx[l_part]
                seen[l] && throw(ArgumentError("haplotype $h has duplicate alleles at locus $l_part"))
                seen[l] = true
                eff = pop[l_part, :locus_effect]
                st = pop[a, :allele_state]
                if is_multi
                    length(st) == p.NoTraits || throw(ArgumentError("allele $a has $(length(st)) traits, expected $(p.NoTraits)"))
                    G[:, l, c, ii] .= eff .* st
                else
                    G[l, c, ii] = eff * st
                end
            end
        end
        # restore environmental deviations (and fitness if recorded)
        if is_multi
            w.traits.E[:, ii] .= 0.0
            for t in incident(pop, ind, :trait_ind)
                nm = pop[t, :trait_name]
                if startswith(nm, "env_")
                    k = tryparse(Int, SubString(nm, 5))
                    if k !== nothing && 1 <= k <= p.NoTraits
                        w.traits.E[k, ii] = pop[t, :trait_value]
                    end
                elseif nm == "fitness"
                    w.fitness[ii] = pop[t, :trait_value]
                end
            end
        else
            w.env[ii] = 0.0
            for t in incident(pop, ind, :trait_ind)
                nm = pop[t, :trait_name]
                if nm == "env"
                    w.env[ii] = pop[t, :trait_value]
                elseif nm == "fitness"
                    w.fitness[ii] = pop[t, :trait_value]
                end
            end
        end
    end
    setgenomes!(w, G)
    w.N = N
    QTLSim.develop!(w)
end

function from_population_acset(pop::StructuredPopulationACSet, p::Params)
    D = nparts(pop, :Deme)
    D >= 1 || throw(ArgumentError("population ACSet has no demes"))
    if D == 1
        w = World(p)
        return from_population_acset!(pop, w; deme = 1)
    end
    s = p ⊗ demes(D)
    for d in 1:D
        from_population_acset!(pop, s.demes[d]; deme = d)
    end
    s
end

function from_population_acset(pop::StructuredPopulationACSet, ps::AbstractVector{Params})
    D = nparts(pop, :Deme)
    length(ps) == D || throw(ArgumentError("got $(length(ps)) Params for $D demes"))
    s = collect(Params, ps) ⊗ demes(D)
    for d in 1:D
        from_population_acset!(pop, s.demes[d]; deme = d)
    end
    s
end

function _check_perm(perm, n::Int, name::Symbol)
    perm === nothing && return collect(1:n)
    p = collect(Int, perm)
    (length(p) == n && sort(p) == collect(1:n)) ||
        throw(ArgumentError("$name must be a permutation of 1:$n; got $p"))
    p
end

function _inv_perm(p::Vector{Int})
    invp = Vector{Int}(undef, length(p))
    for (new_i, old_i) in enumerate(p)
        invp[old_i] = new_i
    end
    invp
end

function permute_population(pop::StructuredPopulationACSet;
                            deme_perm = nothing,
                            ind_perm = nothing,
                            hap_perm = nothing,
                            locus_perm = nothing,
                            allele_perm = nothing,
                            trait_perm = nothing)
    dp = _check_perm(deme_perm, nparts(pop, :Deme), :deme_perm)
    ip = _check_perm(ind_perm, nparts(pop, :Individual), :ind_perm)
    hp = _check_perm(hap_perm, nparts(pop, :Haplotype), :hap_perm)
    lp = _check_perm(locus_perm, nparts(pop, :Locus), :locus_perm)
    ap = _check_perm(allele_perm, nparts(pop, :Allele), :allele_perm)
    tp = _check_perm(trait_perm, nparts(pop, :Trait), :trait_perm)

    d_inv, i_inv, h_inv, l_inv = _inv_perm(dp), _inv_perm(ip), _inv_perm(hp), _inv_perm(lp)
    out = typeof(pop)()
    add_parts!(out, :Deme, length(dp))
    for (new_d, old_d) in enumerate(dp)
        set_subpart!(out, new_d, :deme_name, pop[old_d, :deme_name])
        set_subpart!(out, new_d, :deme_size, pop[old_d, :deme_size])
    end
    add_parts!(out, :Locus, length(lp))
    for (new_l, old_l) in enumerate(lp)
        set_subpart!(out, new_l, :locus_name, pop[old_l, :locus_name])
        set_subpart!(out, new_l, :locus_position, pop[old_l, :locus_position])
        set_subpart!(out, new_l, :locus_effect, pop[old_l, :locus_effect])
    end
    add_parts!(out, :Individual, length(ip))
    for (new_i, old_i) in enumerate(ip)
        set_subpart!(out, new_i, :ind_deme, d_inv[pop[old_i, :ind_deme]])
        set_subpart!(out, new_i, :ind_sex, pop[old_i, :ind_sex])
        set_subpart!(out, new_i, :ind_id, pop[old_i, :ind_id])
    end
    add_parts!(out, :Haplotype, length(hp))
    for (new_h, old_h) in enumerate(hp)
        set_subpart!(out, new_h, :hap_ind, i_inv[pop[old_h, :hap_ind]])
        set_subpart!(out, new_h, :hap_ploidy_slot, pop[old_h, :hap_ploidy_slot])
    end
    add_parts!(out, :Allele, length(ap))
    for (new_a, old_a) in enumerate(ap)
        set_subpart!(out, new_a, :allele_hap, h_inv[pop[old_a, :allele_hap]])
        set_subpart!(out, new_a, :allele_locus, l_inv[pop[old_a, :allele_locus]])
        set_subpart!(out, new_a, :allele_state, copy(pop[old_a, :allele_state]))
    end
    add_parts!(out, :Trait, length(tp))
    for (new_t, old_t) in enumerate(tp)
        set_subpart!(out, new_t, :trait_name, pop[old_t, :trait_name])
        set_subpart!(out, new_t, :trait_ind, i_inv[pop[old_t, :trait_ind]])
        set_subpart!(out, new_t, :trait_value, pop[old_t, :trait_value])
    end
    out
end

function _resolve_part_subset(pop::StructuredPopulationACSet, ob::Symbol, ids, name_attr::Symbol)
    n = nparts(pop, ob)
    if ids isa Integer
        1 <= ids <= n || throw(ArgumentError("$ob index $ids out of range 1:$n"))
        return Int[Int(ids)]
    elseif ids isa AbstractString || ids isa Symbol
        target = String(ids)
        found = Int[p for p in parts(pop, ob) if pop[p, name_attr] == target]
        isempty(found) && throw(ArgumentError("no $ob with $name_attr == \"$target\""))
        return found
    end
    out = Int[]
    seen = Set{Int}()
    for item in ids
        if item isa Integer
            1 <= item <= n || throw(ArgumentError("$ob index $item out of range 1:$n"))
            v = Int(item)
            v in seen && throw(ArgumentError("duplicate $ob index $v"))
            push!(seen, v); push!(out, v)
        elseif item isa AbstractString || item isa Symbol
            target = String(item)
            found = Int[p for p in parts(pop, ob) if pop[p, name_attr] == target]
            isempty(found) && throw(ArgumentError("no $ob with $name_attr == \"$target\""))
            for v in found
                v in seen || (push!(seen, v); push!(out, v))
            end
        else
            throw(ArgumentError("unsupported $ob selector $(typeof(item))"))
        end
    end
    out
end

function _build_subpopulation_inclusion(pop::StructuredPopulationACSet,
                                        d_old::Vector{Int}, i_old::Vector{Int},
                                        h_old::Vector{Int}, l_old::Vector{Int},
                                        a_old::Vector{Int}, t_old::Vector{Int})
    d_map = Dict{Int,Int}(old => new for (new, old) in enumerate(d_old))
    i_map = Dict{Int,Int}(old => new for (new, old) in enumerate(i_old))
    h_map = Dict{Int,Int}(old => new for (new, old) in enumerate(h_old))
    l_map = Dict{Int,Int}(old => new for (new, old) in enumerate(l_old))

    sub = typeof(pop)()
    add_parts!(sub, :Deme, length(d_old))
    for (new_d, old_d) in enumerate(d_old)
        set_subpart!(sub, new_d, :deme_name, pop[old_d, :deme_name])
        set_subpart!(sub, new_d, :deme_size, pop[old_d, :deme_size])
    end
    add_parts!(sub, :Locus, length(l_old))
    for (new_l, old_l) in enumerate(l_old)
        set_subpart!(sub, new_l, :locus_name, pop[old_l, :locus_name])
        set_subpart!(sub, new_l, :locus_position, pop[old_l, :locus_position])
        set_subpart!(sub, new_l, :locus_effect, pop[old_l, :locus_effect])
    end
    add_parts!(sub, :Individual, length(i_old))
    for (new_i, old_i) in enumerate(i_old)
        set_subpart!(sub, new_i, :ind_deme, d_map[pop[old_i, :ind_deme]])
        set_subpart!(sub, new_i, :ind_sex, pop[old_i, :ind_sex])
        set_subpart!(sub, new_i, :ind_id, pop[old_i, :ind_id])
    end
    add_parts!(sub, :Haplotype, length(h_old))
    for (new_h, old_h) in enumerate(h_old)
        set_subpart!(sub, new_h, :hap_ind, i_map[pop[old_h, :hap_ind]])
        set_subpart!(sub, new_h, :hap_ploidy_slot, pop[old_h, :hap_ploidy_slot])
    end
    add_parts!(sub, :Allele, length(a_old))
    for (new_a, old_a) in enumerate(a_old)
        set_subpart!(sub, new_a, :allele_hap, h_map[pop[old_a, :allele_hap]])
        set_subpart!(sub, new_a, :allele_locus, l_map[pop[old_a, :allele_locus]])
        set_subpart!(sub, new_a, :allele_state, copy(pop[old_a, :allele_state]))
    end
    add_parts!(sub, :Trait, length(t_old))
    for (new_t, old_t) in enumerate(t_old)
        set_subpart!(sub, new_t, :trait_name, pop[old_t, :trait_name])
        set_subpart!(sub, new_t, :trait_ind, i_map[pop[old_t, :trait_ind]])
        set_subpart!(sub, new_t, :trait_value, pop[old_t, :trait_value])
    end

    ACSetTransformation(sub, pop;
                        Deme = d_old,
                        Individual = i_old,
                        Haplotype = h_old,
                        Locus = l_old,
                        Allele = a_old,
                        Trait = t_old)
end

function deme_inclusion(pop::StructuredPopulationACSet, deme_ids)
    d_old = _resolve_part_subset(pop, :Deme, deme_ids, :deme_name)
    d_set = Set(d_old)
    i_old = Int[i for i in parts(pop, :Individual) if pop[i, :ind_deme] in d_set]
    i_set = Set(i_old)
    h_old = Int[h for h in parts(pop, :Haplotype) if pop[h, :hap_ind] in i_set]
    h_set = Set(h_old)
    l_old = collect(Int, parts(pop, :Locus))
    a_old = Int[a for a in parts(pop, :Allele) if pop[a, :allele_hap] in h_set]
    t_old = Int[t for t in parts(pop, :Trait) if pop[t, :trait_ind] in i_set]
    _build_subpopulation_inclusion(pop, d_old, i_old, h_old, l_old, a_old, t_old)
end

function locus_projection(pop::StructuredPopulationACSet, locus_ids)
    d_old = collect(Int, parts(pop, :Deme))
    i_old = collect(Int, parts(pop, :Individual))
    h_old = collect(Int, parts(pop, :Haplotype))
    l_old = _resolve_part_subset(pop, :Locus, locus_ids, :locus_name)
    l_set = Set(l_old)
    a_old = Int[a for a in parts(pop, :Allele) if pop[a, :allele_locus] in l_set]
    t_old = collect(Int, parts(pop, :Trait))
    _build_subpopulation_inclusion(pop, d_old, i_old, h_old, l_old, a_old, t_old)
end

function individual_inclusion(pop::StructuredPopulationACSet, ind_ids)
    i_old = _resolve_part_subset(pop, :Individual, ind_ids, :ind_id)
    i_set = Set(i_old)
    d_set = Set(pop[i, :ind_deme] for i in i_old)
    d_old = Int[d for d in parts(pop, :Deme) if d in d_set]
    h_old = Int[h for h in parts(pop, :Haplotype) if pop[h, :hap_ind] in i_set]
    h_set = Set(h_old)
    l_old = collect(Int, parts(pop, :Locus))
    a_old = Int[a for a in parts(pop, :Allele) if pop[a, :allele_hap] in h_set]
    t_old = Int[t for t in parts(pop, :Trait) if pop[t, :trait_ind] in i_set]
    _build_subpopulation_inclusion(pop, d_old, i_old, h_old, l_old, a_old, t_old)
end

population_isomorphism(pop1::StructuredPopulationACSet, pop2::StructuredPopulationACSet) =
    isomorphism(pop1, pop2)
