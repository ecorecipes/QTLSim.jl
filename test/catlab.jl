# Tests: catlab. Included by runtests.jl, which loads the packages and defines `Ext` and
# the operators; run alone with `julia --project=vignettes test/runtests.jl catlab`.

# ─── the categorical layer (package extension) ───────────────────────────

@testset "Catlab loads the categorical layer" begin
    @test Ext isa Module
    @test generation isa Ext.Operator && length(operators()) == 8
end

@testset "Catlab ACSet schema + lift/lower round-trip" begin
    p = Params(
        PopSize = 8, NoQTL = 3, Ploidy = 2, PhenotypeVar = 0.02,
        Heritability = 0.5, MutationScalar = 0.001
    )
    w = World(p); rng = MersenneTwister(11)
    G = zeros(p.NoQTL, p.Ploidy, p.PopSize)
    for k in eachindex(G)
        G[k] = randn(rng)
    end
    setgenomes!(w, G)
    for i in 1:p.PopSize
        w.env[i] = randn(rng)
    end
    develop!(w)

    pop = lift(w)
    @test pop isa Ext.Population
    @test Catlab.nparts(pop, :Individual) == p.PopSize
    @test Catlab.nparts(pop, :Allele) == p.PopSize * p.NoQTL * p.Ploidy
    # genotype computed at the ACSet level via `incident(...,:owner)`
    @test genotypes(pop) ≈ w.genotype
    @test phenotypes(pop) ≈ w.phenotype
    # lower back: genome + env recovered exactly
    @test genome_from_acset(pop, p.NoQTL, p.Ploidy) == genomes(w) == G
    w2 = World(p); lower!(pop, w2)
    @test genomes(w2) == genomes(w)
    @test w2.env == w.env
    @test w2.genotype == w.genotype && w2.phenotype == w.phenotype   # recomputed by lower!
    @test_throws ArgumentError lower!(pop, World(Params(p; PopSize = 9)))
    @test_throws ArgumentError genome_from_acset(pop, p.NoQTL + 1, p.Ploidy)
    # haploid
    ph = Params(p; Ploidy = 1); wh = World(ph); setgenomes!(wh, randn(rng, ph.NoQTL, 1, ph.PopSize)); develop!(wh)
    wh2 = World(ph); lower!(lift(wh), wh2)
    @test genomes(wh2) == genomes(wh)
end

@testset "⋅ composition: run_composed == run! bitwise" begin
    p = Params(
        PopSize = 250, NoQTL = 1, Ploidy = 2, NoGenerations = 35,
        PhenotypeVar = 0.02, Heritability = 0.5, MutationScalar = 0.001
    )
    a = run!(World(p), MersenneTwister(99))
    b = run_composed(World(p), MersenneTwister(99))
    @test a.geno_var == b.geno_var
    @test a.pheno_mean == b.pheno_mean
    @test a.theta == b.theta
    @test a.nsurv == b.nsurv
    # the composite operator is really a composition of the base operators
    @test generation isa Ext.Operator
end

@testset "⊗ stratification conserves population and evolves each deme" begin
    p = Params(
        PopSize = 150, NoQTL = 1, Ploidy = 2, PhenotypeVar = 0.02,
        Heritability = 0.5, MutationScalar = 0.001
    )
    s = p ⊗ demes(5)
    @test ndemes(s) == 5
    @test totalpop(s) == 5 * p.PopSize
    rng = MersenneTwister(21)
    for w in s.demes, i in 1:w.p.PopSize
        w.env[i] = QTLSim.envsd(p) * randn(rng)
    end
    generation(s, rng)                      # one operator, applied per deme
    @test all(w -> w.gen == 1, s.demes)
    @test totalpop(s) == 5 * p.PopSize
end

@testset "migrate! moves individuals and conserves total population" begin
    p = Params(
        PopSize = 200, NoQTL = 1, Ploidy = 2, PhenotypeVar = 0.02,
        Heritability = 0.5, MutationScalar = 0.001
    )
    s = p ⊗ demes(3)
    rng = MersenneTwister(31)
    for w in s.demes
        setgenomes!(w, randn(rng, p.NoQTL, p.Ploidy, p.PopSize))
    end
    before = totalpop(s)
    m = migrate!(s, rng; rate = 0.2)
    @test m.count > 0
    @test totalpop(s) == before
    # migration is composable as an operator
    @test migration(0.05) isa Ext.Operator
end

@testset "⋅ migration composes on a metapopulation (regression)" begin
    # `generation ⋅ migration(rate)` must dispatch correctly on a Stratified:
    # the generation acts per deme, migration acts on the whole metapopulation.
    p = Params(
        PopSize = 150, NoQTL = 1, Ploidy = 2, PhenotypeVar = 0.02,
        Heritability = 0.5, MutationScalar = 0.001
    )
    s = p ⊗ demes(3)
    rng = MersenneTwister(5)
    for w in s.demes, i in 1:w.p.PopSize
        w.env[i] = QTLSim.envsd(p) * randn(rng)
    end
    step = generation ⋅ migration(0.1)
    @test step isa Ext.Operator
    step(s, rng)                              # must not error (was a MethodError before the fix)
    @test all(w -> w.gen == 1, s.demes)       # the generation advanced every deme
    @test totalpop(s) == 3 * p.PopSize        # migration conserved total population
end


# ─── Phase D.2: Isomorphism-invariant multi-sort SchStructuredPopulation ────

@testset "SchStructuredPopulation: multi-sort schema and round-trip" begin
    sch = structured_population_schema()
    @test sch === population_schema(:structured)
    @test population_schema() === population_schema(:flat)
    @test_throws ArgumentError population_schema(:unknown)

    obs = nameof.(Catlab.generators(sch, :Ob))
    homs = nameof.(Catlab.generators(sch, :Hom))
    attrs = nameof.(Catlab.generators(sch, :Attr))
    @test Set(obs) == Set([:Deme, :Individual, :Haplotype, :Locus, :Allele, :Trait])
    @test Set(homs) == Set([:ind_deme, :hap_ind, :allele_hap, :allele_locus, :trait_ind])
    @test Set(attrs) == Set(
        [
            :deme_name, :deme_size, :ind_sex, :ind_id, :hap_ploidy_slot,
            :locus_name, :locus_position, :locus_effect, :allele_state,
            :trait_name, :trait_value,
        ]
    )

    # 1-trait diploid round-trip
    p = Params(PopSize = 6, NoQTL = 4, Ploidy = 2, PhenotypeVar = 0.04, Heritability = 0.5)
    w = World(p); rng = MersenneTwister(101)
    G = randn(rng, p.NoQTL, p.Ploidy, p.PopSize)
    setgenomes!(w, G)
    w.env .= randn(rng, p.PopSize)
    develop!(w)

    pop = to_population_acset(w)
    @test pop isa Ext.StructuredPopulation
    @test Catlab.nparts(pop, :Deme) == 1
    @test Catlab.nparts(pop, :Individual) == 6
    @test Catlab.nparts(pop, :Haplotype) == 12
    @test Catlab.nparts(pop, :Locus) == 4
    @test Catlab.nparts(pop, :Allele) == 48
    @test Catlab.nparts(pop, :Trait) == 24
    @test genotypes(pop) ≈ w.genotype
    @test phenotypes(pop) ≈ w.phenotype

    w2 = from_population_acset(pop, p)
    @test w2 isa World
    @test genomes(w2) == genomes(w)
    @test w2.env == w.env
    @test w2.genotype ≈ w.genotype && w2.phenotype ≈ w.phenotype

    # Explicit locus effects, map positions, and phasing
    effs = [0.5, 2.0, -1.0, 1.5]
    pos = [0.1, 0.4, 0.7, 0.9]
    pop_lab = to_population_acset(
        w; deme_name = "core", phased = true,
        locus_names = ["q1", "q2", "q3", "q4"],
        locus_positions = pos, locus_effects = effs,
        ind_ids = ["i$k" for k in 1:6]
    )
    @test genotypes(pop_lab) ≈ w.genotype
    @test phenotypes(pop_lab) ≈ w.phenotype
    w_lab = from_population_acset(pop_lab, p)
    @test genomes(w_lab) ≈ genomes(w) rtol = 1.0e-12
    @test w_lab.env == w.env
    @test_throws ArgumentError to_population_acset(w; locus_effects = [1.0, 0.0, 1.0, 1.0])

    # Haploid round-trip
    ph = Params(p; Ploidy = 1)
    wh = World(ph); setgenomes!(wh, randn(rng, ph.NoQTL, 1, ph.PopSize)); wh.env .= randn(rng, ph.PopSize); develop!(wh)
    poph = to_population_acset(wh)
    @test Catlab.nparts(poph, :Haplotype) == ph.PopSize
    wh2 = from_population_acset(poph, ph)
    @test genomes(wh2) == genomes(wh) && wh2.env == wh.env

    # Density-regulated population with w.N < PopSize
    pb = Params(p; Demography = :beverton_holt, GrowthRate = 2.0)
    wb = World(pb); wb.N = 4
    setgenomes!(wb, randn(rng, pb.NoQTL, pb.Ploidy, 4)); wb.env[1:4] .= randn(rng, 4); develop!(wb)
    popb = to_population_acset(wb)
    @test Catlab.nparts(popb, :Individual) == 4 && popb[1, :deme_size] == 4
    wb2 = from_population_acset(popb, pb)
    @test wb2.N == 4 && genomes(wb2) == genomes(wb)

    # Multi-trait (NoTraits = 3) round-trip
    pt = Params(PopSize = 5, NoQTL = 3, Ploidy = 2, NoTraits = 3, MutCorr = 0.2)
    wt = World(pt); init_env!(wt, rng)
    setgenomes!(wt, randn(rng, 3, 3, 2, 5)); develop!(wt)
    popt = to_population_acset(wt)
    @test popt isa Ext.StructuredTraitPopulation
    @test reduce(hcat, genotypes(popt)) ≈ traitvalues(wt; what = :genotype)
    @test reduce(hcat, phenotypes(popt)) ≈ traitvalues(wt)
    wt2 = from_population_acset(popt, pt)
    @test genomes(wt2) == genomes(wt) && traitvalues(wt2) ≈ traitvalues(wt)

    # Multi-deme Stratified round-trip
    s = p ⊗ demes(3)
    for d in 1:3
        setgenomes!(s.demes[d], randn(rng, p.NoQTL, p.Ploidy, p.PopSize))
        s.demes[d].env .= randn(rng, p.PopSize)
        develop!(s.demes[d])
    end
    pops = to_population_acset(s)
    @test Catlab.nparts(pops, :Deme) == 3
    @test Catlab.nparts(pops, :Individual) == 3 * p.PopSize
    @test Catlab.nparts(pops, :Locus) == p.NoQTL
    s2 = from_population_acset(pops, p)
    @test s2 isa Ext.Stratified && ndemes(s2) == 3
    @test all(genomes(s2.demes[d]) == genomes(s.demes[d]) && s2.demes[d].env == s.demes[d].env for d in 1:3)
    s3 = from_population_acset(pops, fill(p, 3))
    @test all(genomes(s3.demes[d]) == genomes(s.demes[d]) for d in 1:3)

    # Error checks
    @test_throws ArgumentError from_population_acset(pop, Params(p; NoQTL = p.NoQTL + 1))
    @test_throws ArgumentError from_population_acset(pop, Params(p; PopSize = p.PopSize + 1))
    @test_throws ArgumentError from_population_acset!(pop, World(p); deme = 2)
end

@testset "SchStructuredPopulation: canonical isomorphism invariance under permutations" begin
    p = Params(PopSize = 4, NoQTL = 3, Ploidy = 2, PhenotypeVar = 0.04, Heritability = 0.5)
    rng = MersenneTwister(2026)

    # Single-deme World with distinct allele states and environments
    w1 = World(p)
    G1 = randn(rng, p.NoQTL, p.Ploidy, p.PopSize)
    env1 = randn(rng, p.PopSize)
    setgenomes!(w1, G1); w1.env .= env1; develop!(w1)
    pop1 = to_population_acset(w1)

    # 1. Permuting individuals in World
    ind_p = [3, 1, 4, 2]
    w_ind = World(p); setgenomes!(w_ind, G1[:, :, ind_p]); w_ind.env .= env1[ind_p]; develop!(w_ind)
    pop_ind = to_population_acset(w_ind)
    @test Catlab.is_isomorphic(pop1, pop_ind)
    φ_ind = population_isomorphism(pop1, pop_ind)
    @test φ_ind !== nothing && Catlab.is_natural(φ_ind) && Catlab.is_iso(φ_ind)

    # 2. Permuting homologous haplotypes (swapping chromosomes per individual)
    G_hap = copy(G1)
    G_hap[:, :, 1] = G1[:, [2, 1], 1]
    G_hap[:, :, 3] = G1[:, [2, 1], 3]
    w_hap = World(p); setgenomes!(w_hap, G_hap); w_hap.env .= env1; develop!(w_hap)
    @test Catlab.is_isomorphic(pop1, to_population_acset(w_hap))
    # Phased haplotypes distinguish maternal/paternal slot swaps, while part re-indexing stays isomorphic
    pop1_phased = to_population_acset(w1; phased = true)
    pop_hap_phased = to_population_acset(w_hap; phased = true)
    @test !Catlab.is_isomorphic(pop1_phased, pop_hap_phased)
    @test Catlab.is_isomorphic(pop1_phased, permute_population(pop1_phased; hap_perm = reverse(1:8)))

    # 3. Permuting loci in World
    loc_p = [3, 1, 2]
    w_loc = World(p); setgenomes!(w_loc, G1[loc_p, :, :]); w_loc.env .= env1; develop!(w_loc)
    @test Catlab.is_isomorphic(pop1, to_population_acset(w_loc))
    # Labeled/positioned loci remain isomorphic when labels & positions permute with loci
    lnames = ["L1", "L2", "L3"]; lpos = [0.1, 0.5, 0.9]
    pop1_pos = to_population_acset(w1; locus_names = lnames, locus_positions = lpos)
    pop_loc_pos = to_population_acset(w_loc; locus_names = lnames[loc_p], locus_positions = lpos[loc_p])
    @test Catlab.is_isomorphic(pop1_pos, pop_loc_pos)
    @test !Catlab.is_isomorphic(pop1_pos, to_population_acset(w_loc; locus_names = lnames, locus_positions = lpos))

    # 4. Permuting demes (and simultaneous permutation of demes + individuals + haplotypes + loci)
    s1 = p ⊗ demes(3)
    for d in 1:3
        setgenomes!(s1.demes[d], randn(rng, p.NoQTL, p.Ploidy, p.PopSize))
        s1.demes[d].env .= randn(rng, p.PopSize)
        develop!(s1.demes[d])
    end
    pops1 = to_population_acset(s1)
    deme_p = [3, 1, 2]
    s2 = Ext.Stratified([deepcopy(s1.demes[d]) for d in deme_p])
    @test Catlab.is_isomorphic(pops1, to_population_acset(s2))

    # Simultaneous permutation of ALL 4 biological levels (demes, individuals, haplotypes, loci)
    s_all = Ext.Stratified(
        [
            begin
                w0 = s1.demes[d]
                G0 = genomes(w0)
                Gnew = G0[loc_p, [2, 1], ind_p]
                wn = World(p); setgenomes!(wn, Gnew); wn.env .= w0.env[ind_p]; develop!(wn); wn
            end for d in deme_p
        ]
    )
    @test Catlab.is_isomorphic(pops1, to_population_acset(s_all))

    # Simultaneous part-index permutation across ALL 6 ACSet sorts via permute_population
    pops_reindexed = permute_population(
        pops1;
        deme_perm = [2, 3, 1],
        ind_perm = randperm(rng, Catlab.nparts(pops1, :Individual)),
        hap_perm = randperm(rng, Catlab.nparts(pops1, :Haplotype)),
        locus_perm = [2, 3, 1],
        allele_perm = randperm(rng, Catlab.nparts(pops1, :Allele)),
        trait_perm = randperm(rng, Catlab.nparts(pops1, :Trait))
    )
    @test Catlab.is_isomorphic(pops1, pops_reindexed)
    # Round-trip from shuffled part indices recovers an ACSet-isomorphic metapopulation!
    s_rt = from_population_acset(pops_reindexed, p)
    @test Catlab.is_isomorphic(pops1, to_population_acset(s_rt))

    # Discriminative checks: non-isomorphic populations are NOT falsely deemed isomorphic
    pop_mut = deepcopy(pop1)
    Catlab.set_subpart!(pop_mut, 1, :allele_state, pop_mut[1, :allele_state] + 10.0)
    @test !Catlab.is_isomorphic(pop1, pop_mut)
    # Swapping one allele between two haplotypes of the same individual changes linkage phase across loci
    G_phase = copy(G1)
    G_phase[1, 1, 1], G_phase[1, 2, 1] = G_phase[1, 2, 1], G_phase[1, 1, 1]
    w_phase = World(p); setgenomes!(w_phase, G_phase); w_phase.env .= env1; develop!(w_phase)
    @test !Catlab.is_isomorphic(pop1, to_population_acset(w_phase))
end

@testset "SchStructuredPopulation: ACSetTransformation population morphisms" begin
    p = Params(PopSize = 4, NoQTL = 4, Ploidy = 2, PhenotypeVar = 0.04, Heritability = 0.5)
    rng = MersenneTwister(303)
    s = p ⊗ demes(3)
    for d in 1:3
        setgenomes!(s.demes[d], randn(rng, p.NoQTL, p.Ploidy, p.PopSize))
        s.demes[d].env .= randn(rng, p.PopSize)
        develop!(s.demes[d])
    end
    pop = to_population_acset(
        s; deme_names = ["north", "central", "south"],
        locus_names = ["L1", "L2", "L3", "L4"],
        locus_positions = [0.1, 0.3, 0.6, 0.9]
    )

    # Deme inclusion (by index and by name)
    ι_d = deme_inclusion(pop, [1, 3])
    @test ι_d isa Catlab.ACSetTransformation
    @test Catlab.is_natural(ι_d) && Catlab.is_monic(ι_d)
    @test Catlab.codom(ι_d) === pop
    sub_d = Catlab.dom(ι_d)
    @test Catlab.nparts(sub_d, :Deme) == 2
    @test Catlab.nparts(sub_d, :Individual) == 8
    @test Catlab.nparts(sub_d, :Locus) == 4
    ι_d_name = deme_inclusion(pop, ["north", "south"])
    @test Catlab.is_natural(ι_d_name) && Catlab.is_isomorphic(Catlab.dom(ι_d), Catlab.dom(ι_d_name))
    # Single-deme restriction round-trips cleanly back to deme 2's World
    ι_2 = deme_inclusion(pop, 2)
    @test Catlab.is_natural(ι_2) && Catlab.is_monic(ι_2)
    w_d2 = from_population_acset(Catlab.dom(ι_2), p)
    @test genomes(w_d2) == genomes(s.demes[2]) && w_d2.env == s.demes[2].env

    # Locus projection: monic ACSetTransformation + exact additive breeding-value decomposition
    ι_L1 = locus_projection(pop, [1, 3])
    ι_L2 = locus_projection(pop, ["L2", "L4"])
    @test ι_L1 isa Catlab.ACSetTransformation && Catlab.is_natural(ι_L1) && Catlab.is_monic(ι_L1)
    @test ι_L2 isa Catlab.ACSetTransformation && Catlab.is_natural(ι_L2) && Catlab.is_monic(ι_L2)
    @test Catlab.nparts(Catlab.dom(ι_L1), :Locus) == 2
    @test Catlab.nparts(Catlab.dom(ι_L1), :Allele) == 12 * 2 * 2
    @test genotypes(Catlab.dom(ι_L1)) .+ genotypes(Catlab.dom(ι_L2)) ≈ genotypes(pop)
    # Functorial composition of nested locus projections in Catlab's ACSet category
    C = Catlab.infer_acset_cat(pop)
    obs6 = (:Deme, :Individual, :Haplotype, :Locus, :Allele, :Trait)
    ι_nested = Catlab.compose[C](locus_projection(Catlab.dom(ι_L1), [1]), ι_L1)
    ι_direct = locus_projection(pop, [1])
    @test Catlab.is_natural(ι_nested) && Catlab.is_monic(ι_nested)
    @test all(collect(ι_nested[ob]) == collect(ι_direct[ob]) for ob in obs6)

    # Individual inclusion
    ι_ind = individual_inclusion(pop, [1, 2, 9])
    @test Catlab.is_natural(ι_ind) && Catlab.is_monic(ι_ind)
    @test Catlab.nparts(Catlab.dom(ι_ind), :Individual) == 3
    @test Catlab.nparts(Catlab.dom(ι_ind), :Deme) == 2

    # Subobject pullback commutativity: deme restriction and locus projection commute!
    ι_dl = Catlab.compose[C](locus_projection(Catlab.dom(ι_d), [1, 3]), ι_d)
    ι_ld = Catlab.compose[C](deme_inclusion(Catlab.dom(ι_L1), [1, 3]), ι_L1)
    @test Catlab.is_natural(ι_dl) && Catlab.is_natural(ι_ld)
    @test Catlab.is_isomorphic(Catlab.dom(ι_dl), Catlab.dom(ι_ld))
    @test all(collect(ι_dl[ob]) == collect(ι_ld[ob]) for ob in obs6)
end
