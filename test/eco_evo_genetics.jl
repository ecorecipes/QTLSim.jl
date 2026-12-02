# Tests: dominance, epistasis, deleterious recessive load & inbreeding depression,
# assisted gene flow, RR-BLUP genomic selection, minimum-kinship captive breeding,
# and EcologicalInterfaces effective-size & resilience definitions.

using LinearAlgebra: I
using EcologicalInterfaces: EcologicalInterfaces, AdditiveVarianceEffectiveSize,
    CoalescentEffectiveSize, CriticalSpeedResilience,
    DirectionalAdaptiveEffectiveSize, EffectiveSizeEstimate,
    EvolutionaryRescueResilience, InbreedingEffectiveSize,
    PersistenceResilience, ProportionalEffectiveSize,
    ResilienceEstimate, TemporalHarmonicEffectiveSize,
    VarianceEffectiveSize, adaptive_variance, evaluate_resilience

@testset "Dominance and epistasis architectures" begin
    # 1. Exact Falconer & Mackay (1996) 1-locus biallelic dominance values & variance decomposition
    a, d = 1.2, 0.5
    dom = DominanceArchitecture([d]; additive = [a], mode = :deviation)
    M3 = [0 1 2]
    dec = decompose_genetic_values(M3, dom)
    @test dec.additive ≈ [-a, 0.0, a]
    @test dec.dominance ≈ [0.0, d, 0.0]
    @test dec.total ≈ [-a, d, a]

    # Exact HWE population with p = 0.7, q = 0.3 (N = 1000: 90 aa, 420 Aa, 490 AA)
    p_freq, q_freq = 0.7, 0.3
    M_hwe = reshape(vcat(fill(0, 90), fill(1, 420), fill(2, 490)), 1, 1000)
    gv = genetic_values(M_hwe, dom)
    @test mean(gv) ≈ a * (p_freq - q_freq) + 2 * p_freq * q_freq * d atol = 1.0e-12
    vc = genetic_variance_components(M_hwe, dom; corrected = false)
    VA_exact = 2 * p_freq * q_freq * (a + d * (q_freq - p_freq))^2
    VD_exact = (2 * p_freq * q_freq * d)^2
    @test vc.VA ≈ VA_exact atol = 1.0e-12
    @test vc.VD ≈ VD_exact atol = 1.0e-12
    @test vc.VI ≈ 0.0 atol = 1.0e-12
    @test vc.VG ≈ VA_exact + VD_exact atol = 1.0e-12

    # 2. Scale-invariant degree of dominance on continuous diploid World alleles
    p = Params(PopSize = 4, NoQTL = 2, Ploidy = 2, Heritability = 0.5, PhenotypeVar = 1.0)
    w = World(p)
    G = zeros(2, 2, 4)
    # Locus 1: (0,0), (0,1), (1,0), (1,1); Locus 2: (0,0) for all
    G[1, :, 1] = [0.0, 0.0]
    G[1, :, 2] = [0.0, 1.0]
    G[1, :, 3] = [1.0, 0.0]
    G[1, :, 4] = [1.0, 1.0]
    setgenomes!(w, G)
    # Complete dominance of upper allele (k = +1): het equals upper hom (2.0)
    dom_deg = DominanceArchitecture([1.0, 0.0]; mode = :degree)
    @test genetic_values(w, dom_deg) ≈ [0.0, 2.0, 2.0, 2.0]
    # Complete recessiveness (k = -1): het equals lower hom (0.0)
    dom_rec = DominanceArchitecture([-1.0, 0.0]; mode = :degree)
    @test genetic_values(w, dom_rec) ≈ [0.0, 0.0, 0.0, 2.0]
    # Pure additive (k = 0) matches 1-arg develop!(w) identically
    dom_zero = DominanceArchitecture([0.0, 0.0]; mode = :degree)
    develop!(w)
    g_add = copy(w.genotype[1:w.N])
    develop!(w, dom_zero)
    @test w.genotype[1:w.N] ≈ g_add
    # Non-additive develop!(w, dom_deg) updates genotype and phenotype = genotype + env
    w.env .= [0.1, -0.2, 0.3, -0.4]
    develop!(w, dom_deg)
    @test w.genotype[1:4] ≈ [0.0, 2.0, 2.0, 2.0]
    @test w.phenotype[1:4] ≈ [0.1, 1.8, 2.3, 1.6]

    # 3. Pairwise (:aa, :ad, :da, :dd) and 3-way higher-order epistasis
    M_ep = [
        0 1 2 1 2 0 1 2;
        0 1 2 2 1 2 0 1;
        2 1 0 2 0 1 2 1
    ]
    t_aa = EpistasisTerm(1, 2, :aa, 0.5)
    t_ad = EpistasisTerm(1, 2, :ad, 0.4)
    t_da = EpistasisTerm(1, 2, :da, -0.3)
    t_dd = EpistasisTerm(1, 2, :dd, 0.8)
    t_3way = EpistasisTerm([1, 2, 3], [:a, :a, :d], 1.0)
    epi = EpistasisArchitecture([t_aa, t_ad, t_da, t_dd, t_3way])
    ev = epistasis_deviation(M_ep, epi)
    # Check individual 2: dosage (1, 1, 1) -> A=(0,0,0), D=(1,1,1) -> only t_dd contributes 0.8
    @test ev[2] ≈ 0.8 atol = 1.0e-12
    # Check individual 5: dosage (2, 1, 0) -> A=(+1,0,-1), D=(0,1,0) -> t_ad = 0.4*1*1 = 0.4
    @test ev[5] ≈ 0.4 atol = 1.0e-12
    # Check individual 6: dosage (0, 2, 1) -> A=(-1,+1,0), D=(0,0,1) -> t_aa = 0.5*(-1)(1)=-0.5, t_3way = 1*(-1)*(1)*1 = -1.0
    @test ev[6] ≈ -1.5 atol = 1.0e-12

    # Combined TraitArchitecture produces positive epistatic variance component VI
    rng = Xoshiro(101)
    M_big = rand(rng, 0:2, 3, 500)
    ta = TraitArchitecture(;
        additive = [1.0, 0.8, 0.5], dominance = [0.3, -0.2, 0.1],
        epistasis = [
            EpistasisTerm(1, 2, :aa, 0.9),
            EpistasisTerm(2, 3, :dd, 0.7),
        ]
    )
    vc_ep = genetic_variance_components(M_big, ta)
    @test vc_ep.VA > 0.0 && vc_ep.VD > 0.0 && vc_ep.VI > 0.0
    @test vc_ep.VA + vc_ep.VD + vc_ep.VI ≈ vc_ep.VG rtol = 1.0e-10
end

@testset "Deleterious recessive load and inbreeding depression" begin
    # 1. Exact individual fitness multipliers w_i = Π (1 - h_l s_l)^het (1 - s_l)^hom
    spec = DeleteriousLoadSpec([0.2, 0.5, 1.0], [0.0, 0.25, 0.0])
    # Ind 1: (0,0,0) -> 1.0
    # Ind 2: (1,1,1) -> (1 - 0)*(1 - 0.125)*(1 - 0) = 0.875
    # Ind 3: (2,0,0) -> 0.8
    # Ind 4: (0,0,2) -> 0.0 (recessive lethal homozygote)
    M = [
        0 1 2 0;
        0 1 0 0;
        0 1 0 2
    ]
    w_ind = deleterious_fitness(spec, M)
    @test w_ind ≈ [1.0, 0.875, 0.8, 0.0]
    @test realized_load(spec, M; individual = true) ≈ [0.0, 0.125, 0.2, 1.0]
    @test realized_load(spec, M) ≈ 1.0 - mean(w_ind)

    # 2. Masked load B: zero when additive (h = 0.5), exact Bertorelle/Morton-Crow-Muller otherwise
    spec_add = DeleteriousLoadSpec([0.2, 0.4], [0.5, 0.5])
    @test masked_load(spec_add, [1 0; 0 1]) == 0.0
    @test masked_load(spec_add, [1 0; 0 1]; expected = true) == 0.0

    # Individual masked load of Ind 2 (all het): 0.5 * (0.2*1 + 0.5*0.5 + 1.0*1) = 0.725
    @test masked_load(spec, M; individual = true) ≈ [0.0, 0.725, 0.0, 0.0]

    # 3. Empirical calibration: selfed offspring (F = 0.5) match δ(F) = 1 - exp(-B F)!
    rng = Xoshiro(202)
    spec_cal = DeleteriousLoadSpec(300; s = 0.1, h = 0.0, mutation_rate = 0.0, recomb_mean = Inf)
    st_out = init_deleterious_load(spec_cal, 800, rng; target_B = 1.5)
    B_emp = masked_load(st_out; expected = true)
    @test isapprox(B_emp, 1.5; rtol = 0.12)
    w_out = mean(deleterious_fitness(st_out))

    # Produce selfed offspring (F = 0.5) without mutation
    st_self = copy(st_out)
    reproduce_load!(st_self, [(i, i) for i in 1:800], rng; mutate = false)
    w_self = mean(deleterious_fitness(st_self))
    emp_delta = 1.0 - w_self / w_out
    pred_delta = inbreeding_depression(B_emp, 0.5)
    @test isapprox(emp_delta, pred_delta; atol = 0.06)
    # Selfing drops observed heterozygosity by ~50% (F_founder ≈ 0.5)
    @test isapprox(inbreeding_coefficient(st_self; reference = :founder), 0.5; atol = 0.05)
    @test observed_heterozygosity(st_self) < 0.6 * observed_heterozygosity(st_out)

    # 4. Exact Wright–Malécot pedigree inbreeding coefficient
    # Founders 1, 2 (unrelated); full sibs 3, 4 = (1, 2); inbred offspring 5 = (3, 4) -> F = 0.25
    p1 = [0, 0, 1, 1, 3]
    p2 = [0, 0, 2, 2, 4]
    F_ped = inbreeding_coefficient(p1, p2; individual = true)
    @test F_ped ≈ [0.0, 0.0, 0.0, 0.0, 0.25]
end

@testset "Kinship matrices and minimum-kinship captive breeding" begin
    # 1. Exact Wright–Malécot tabular coancestry
    # 1,2,3,4 founders; 5=(1,2), 6=(1,2) full sibs; 7=(1,3) half sib to 5; 8=(5,6) inbred F=0.25
    p1 = [0, 0, 0, 0, 1, 1, 1, 5]
    p2 = [0, 0, 0, 0, 2, 2, 3, 6]
    K = kinship_matrix(p1, p2)
    @test K ≈ K'
    @test K[1, 1] == 0.5 && K[1, 2] == 0.0
    @test K[1, 5] == 0.25        # parent-offspring
    @test K[5, 6] == 0.25        # full sibs
    @test K[5, 7] == 0.125       # half sibs
    @test K[8, 8] == 0.625       # 0.5 * (1 + 0.25)

    # Mean kinship
    mk = mean_kinship(K; include_self = true)
    @test length(mk) == 8 && all(x -> 0.0 < x <= 1.0, mk)
    @test mk[4] < mk[1]          # founder 4 has no descendants -> lowest mean kinship!

    # 2. Exact Hungarian bipartite minimum-kinship pairing with sex constraint
    # Females: 1, 2, 3; Males: 4, 5, 6
    K_sex = [
        0.5 0.0 0.0 0.25 0.0 0.125;
        0.0 0.5 0.0 0.0 0.25 0.125;
        0.0 0.0 0.5 0.125 0.125 0.0;
        0.25 0.0 0.125 0.5 0.0 0.0;
        0.0 0.25 0.125 0.0 0.5 0.0;
        0.125 0.125 0.0 0.0 0.0 0.5
    ]
    sexes = [:F, :F, :F, :M, :M, :M]
    pr_opt = minimum_kinship_pairing(K_sex; sexes, algorithm = :optimal)
    @test length(pr_opt.pairs) == 3
    @test pr_opt.mean_pair_kinship ≈ 0.0 atol = 1.0e-12   # exact unique 0-kinship matching (1,5),(2,4),(3,6)!
    @test pr_opt.inbreeding_avoidance > 0.05
    @test all(sexes[i] != sexes[j] for (i, j) in pr_opt.pairs)
    @test all(v == 1 for v in values(pr_opt.contributions))

    # max_kinship constraint rejects close kin
    K_close = [0.5 0.25 0.25; 0.25 0.5 0.0; 0.25 0.0 0.5]
    pr_lim = minimum_kinship_pairing(K_close; max_kinship = 0.1)
    @test pr_lim.pairs == [(2, 3)] || pr_lim.pairs == [(3, 2)]

    # 3. Block-IBD, molecular IBS, and VanRaden kinship matrices
    p_mk = Params(
        PopSize = 16, NoQTL = 20, Ploidy = 2, Heritability = 0.5, PhenotypeVar = 1.0,
        MutationRatePerGamete = 1.0e-4, RecombPoissonMean = 2.0
    )
    rng_mk = Xoshiro(303)
    w_rand = World(p_mk)
    setgenomes!(w_rand, 0.1 .* randn(rng_mk, 20, 2, 16))
    tag_founders!(w_rand)
    init_env!(w_rand, rng_mk)
    w_mk = QTLSim.shared_copy(w_rand)

    K_blk = kinship_matrix(w_rand; method = :blocks)
    @test size(K_blk) == (16, 16) && K_blk ≈ K_blk'
    @test all(K_blk[i, i] == 0.5 for i in 1:16)
    @test all(K_blk[i, j] == 0.0 for i in 1:16, j in 1:16 if i != j)

    # Compare 20 generations of minimum-kinship captive breeding vs random mating in small N = 16
    spec_l = DeleteriousLoadSpec(100; s = 0.05, h = 0.0, mutation_rate = 0.0, recomb_mean = Inf)
    ld_rand = init_deleterious_load(spec_l, 16, Xoshiro(304); freqs = 0.2)
    ld_mk = copy(ld_rand)
    rng_r = Xoshiro(305)
    rng_m = Xoshiro(305)
    for _ in 1:20
        # Random mating
        pars_r = Tuple{Int, Int}[]
        for _ in 1:16
            a = rand(rng_r, 1:16)
            b = rand(rng_r, 1:16)
            while b == a
                b = rand(rng_r, 1:16)
            end
            push!(pars_r, (a, b))
        end
        reproduce_load!(ld_rand, pars_r, rng_r; mutate = false)
        # Minimum-kinship mating using live World block-IBD kinship
        breed_minimum_kinship!(
            w_mk, rng_m; method = :blocks, n_offspring = 16, load = ld_mk,
            mutate = false, swap = true
        )
    end
    @test observed_heterozygosity(ld_mk) > observed_heterozygosity(ld_rand)
    @test inbreeding_coefficient(ld_mk; reference = :founder) <
        inbreeding_coefficient(ld_rand; reference = :founder)
end

@testset "Genomic selection (RR-BLUP / GEBV)" begin
    rng = Xoshiro(404)
    # 1. Exact match to closed-form ridge solution for both M <= N (primal) and M > N (dual)
    Z_low = randn(rng, 40, 12)
    u_true = randn(rng, 12)
    y_low = 2.0 .+ Z_low * u_true .+ 0.3 .* randn(rng, 40)
    m_low = fit_genomic_model(Z_low, y_low; lambda = 1.5, center = true)
    Zc_low = Z_low .- mean(Z_low; dims = 1)
    u_ref_low = (Zc_low' * Zc_low + 1.5 * I) \ (Zc_low' * (y_low .- mean(y_low)))
    @test m_low.marker_effects ≈ u_ref_low rtol = 1.0e-11

    Z_high = randn(rng, 25, 80)
    y_high = randn(rng, 25)
    m_high = fit_genomic_model(Z_high, y_high; lambda = 2.5, center = true)
    Zc_high = Z_high .- mean(Z_high; dims = 1)
    u_ref_high = (Zc_high' * Zc_high + 2.5 * I) \ (Zc_high' * (y_high .- mean(y_high)))
    @test m_high.marker_effects ≈ u_ref_high rtol = 1.0e-11

    # 2. High GEBV prediction accuracy and positive selection response on a polygenic World
    p_gs = Params(
        PopSize = 200, NoQTL = 25, Ploidy = 2, Heritability = 0.7, PhenotypeVar = 1.0,
        InitFitnessSD = 5.0, MutationScalar = 0.0, RecombPoissonMean = 5.0
    )
    w_gs = World(p_gs)
    setgenomes!(w_gs, 0.2 .* randn(rng, 25, 2, 200))
    init_env!(w_gs, rng)
    develop!(w_gs)
    mean_g0 = mean(w_gs.genotype)

    gm = fit_genomic_model(w_gs)
    gebv = predict_gebv(gm, w_gs)
    acc = prediction_accuracy(gebv, w_gs.genotype)
    @test acc > 0.7

    # Truncation selection produces positive genetic gain
    res_trunc = genomic_selection!(
        w_gs, gm, rng; mode = :truncation, proportion = 0.25,
        direction = :high, reproduce = true
    )
    @test res_trunc.selection_differential > 0.3
    @test mean(w_gs.genotype) > mean_g0 + 0.2

    # Weighted selection sets positive fitness weights and selects upward
    res_w = genomic_selection!(
        w_gs, rng; mode = :weighted, intensity = 1.5, direction = :high,
        reproduce = false
    )
    @test w_gs.weighted && w_gs.wsum > 0.0
    @test res_w.selection_differential > 0.1
end

@testset "Assisted Gene Flow (AGF): heterosis, masking, adaptive shift, and outbreeding risk" begin
    rng = Xoshiro(505)
    p_agf = Params(
        PopSize = 60, NoQTL = 20, Ploidy = 2, Heritability = 0.5, PhenotypeVar = 1.0,
        InitFitnessSD = 3.0, MutationScalar = 1.0e-4, RecombPoissonMean = 3.0
    )

    # 1. Recessive load masking & F1 heterosis: inbred recipient fixed for recessives + outbred donor
    spec_del = DeleteriousLoadSpec(40; s = 0.15, h = 0.0, mutation_rate = 0.0, recomb_mean = Inf)
    rec = World(p_agf)
    rec.N = 40
    setgenomes!(rec, 0.05 .* randn(rng, 20, 2, 40))
    init_env!(rec, rng)
    develop!(rec)
    don = World(p_agf)
    don.N = 40
    # Donor adapted toward optimum θ = 2.0
    setgenomes!(don, 0.05 .+ 0.05 .* randn(rng, 20, 2, 40))
    init_env!(don, rng)
    develop!(don)

    # Recipient homozygous deleterious at loci 1:15; donor wild-type at 1:15, low freq at 16:40
    rec_ld = init_deleterious_load(spec_del, 40, rng; capacity = 60, freqs = 0.0)
    rec_ld.hap[1:15, :, 1:40] .= 0x01
    rec_ld.founder_het = 0.25
    don_ld = init_deleterious_load(spec_del, 40, rng; capacity = 60, freqs = 0.0)
    don_ld.hap[16:25, 1, 1:20] .= 0x01

    don_snapshot = genomes(don)
    sched_pulse = AGFSchedule(; mode = :pulse, n_migrants = 15, times = [1], replace = false)
    agf_res = assisted_gene_flow(
        rec, don; schedule = sched_pulse, n_generations = 8,
        rng = Xoshiro(506), recipient_load = rec_ld,
        donor_load = don_ld, optimum = 2.0,
        couple_trait_fitness = true
    )
    # Donor must be untouched (unidirectional!)
    @test genomes(don) == don_snapshot
    @test agf_res.events == [1]
    @test agf_res.total_migrants == 15
    # F1 hybrids mask fixed recipient recessive homozygotes -> strong load masking & heterosis!
    @test agf_res.load_masking > 0.15
    @test agf_res.f1_heterosis > 0.1
    # Adaptive trait shift toward donor / optimum = 2.0
    @test agf_res.adaptive_trait_shift > 0.3

    # 2. Triggered schedules (N-triggered, F-triggered, periodic) and structured multi-donor
    sched_trigF = AGFSchedule(;
        mode = :triggered_F, n_migrants = 8, threshold_F = 0.5,
        cooldown = 3, max_events = 2, replace = true
    )
    res_f = assisted_gene_flow(
        rec, [don, don]; donor_weights = [0.3, 0.7],
        schedule = sched_trigF, n_generations = 6, rng = Xoshiro(507),
        recipient_load = rec_ld, donor_loads = [don_ld, don_ld],
        optimum = 2.0
    )
    @test 1 <= length(res_f.events) <= 2

    # 3. F2 outbreeding depression under epistatic breakdown (co-adapted gene complexes)
    # Recipient fixed (-1, -1) at loci (1, 2), donor fixed (+1, +1); strong positive :aa epistasis
    # gives +2.0 to both parents, 0.0 to F1 (0, 0), and recombinant gametes produce (-1, +1) / (+1, -1)
    # with negative epistasis in F2!
    p_epi = Params(
        PopSize = 80, NoQTL = 4, Ploidy = 2, Heritability = 1.0, PhenotypeVar = 0.01,
        InitFitnessSD = 2.0, MutationScalar = 0.0, RecombPoissonMean = 3.0
    )
    w_r_ep = World(p_epi)
    G_r_ep = zeros(4, 2, 80)
    G_r_ep[1:2, :, :] .= -0.5
    setgenomes!(w_r_ep, G_r_ep)
    w_d_ep = World(p_epi)
    G_d_ep = zeros(4, 2, 80)
    G_d_ep[1:2, :, :] .= 0.5
    setgenomes!(w_d_ep, G_d_ep)
    epi_arch = TraitArchitecture(;
        additive = zeros(4),
        epistasis = [EpistasisTerm(1, 2, :aa, 2.0)]
    )
    # Both pure parents have genotype = 2.0 * (-1)(-1) = +2.0 (at optimum θ = 2.0!),
    # whereas hybrids & F2 recombinants drop away from θ = 2.0!
    res_ob = assisted_gene_flow(
        w_r_ep, w_d_ep;
        schedule = AGFSchedule(;
            mode = :pulse, n_migrants = 40,
            times = [1], replace = true
        ),
        n_generations = 5, rng = Xoshiro(508), arch = epi_arch,
        optimum = 2.0, couple_trait_fitness = true
    )
    @test res_ob.outbreeding_depression_risk > 0.1
end

@testset "EcologicalInterfaces effective_size and evaluate_resilience" begin
    # 1. Zero export clash & 100% backwards compatibility
    @test QTLSim.effective_size === EcologicalInterfaces.effective_size
    @test effective_size(100, 40) == 40
    @test effective_size(100, 40; scheme = :falconer) ≈ 400 / (200 * 39 / 1600 + 2)

    # 2. VarianceEffectiveSize from neutral allele-frequency drift
    rng = Xoshiro(601)
    spec_n = DeleteriousLoadSpec(200; s = 0.0, h = 0.0, mutation_rate = 0.0, recomb_mean = Inf)
    s0 = init_deleterious_load(spec_n, 50, rng; freqs = 0.5)
    s1 = copy(s0)
    pars = [(rand(rng, 1:50), rand(rng, 1:50)) for _ in 1:50]
    reproduce_load!(s1, pars, rng; mutate = false)
    est_v = effective_size(VarianceEffectiveSize(), s0, s1)
    @test est_v isa EffectiveSizeEstimate
    @test isfinite(est_v.value) && 15.0 < est_v.value < 150.0

    # 3. InbreedingEffectiveSize from Pedigree and DeleteriousLoadState
    p_ped = Params(
        PopSize = 20, NoQTL = 10, Ploidy = 2, Drift = true, NoGenerations = 10,
        InitFitnessSD = 5.0, MutationScalar = 0.0, RecombPoissonMean = 2.0
    )
    w_ped = World(p_ped)
    ped = record_pedigree!(w_ped)
    run!(w_ped, Xoshiro(602); record = false)
    est_i = effective_size(InbreedingEffectiveSize(), ped)
    @test est_i isa EffectiveSizeEstimate && isfinite(est_i.value) && est_i.value > 5.0

    # 4. AdditiveVarianceEffectiveSize from neutral drift run
    p_va = Params(
        PopSize = 30, NoQTL = 20, Ploidy = 2, Drift = true, NoGenerations = 15,
        MutationScalar = 0.0, Heritability = 0.5, PhenotypeVar = 1.0,
        InitFitnessSD = 5.0, Sample = 1
    )
    w_va0 = World(p_va)
    setgenomes!(w_va0, 0.2 .* randn(Xoshiro(603), 20, 2, 30))
    w_va = QTLSim.shared_copy(w_va0)
    out_va = run!(w_va, Xoshiro(604))
    est_av = effective_size(AdditiveVarianceEffectiveSize(), p_va, out_va)
    @test est_av isa EffectiveSizeEstimate && isfinite(est_av.value) && est_av.value > 5.0
    est_av_w = effective_size(AdditiveVarianceEffectiveSize(), w_va0, w_va)
    @test est_av_w isa EffectiveSizeEstimate && isfinite(est_av_w.retention_rate)

    # 5. DirectionalAdaptiveEffectiveSize including ALL edge cases!
    beta = [1.0, 0.0]
    def_dir = DirectionalAdaptiveEffectiveSize(beta)
    G_t = [1.0 0.2; 0.2 0.8]
    G_next = [0.98 0.2; 0.2 0.8]   # 2% loss along beta -> Ne = 1 / (2 * 0.02) = 25.0
    est_dir = effective_size(def_dir, G_t, G_next)
    @test isapprox(est_dir.value, 25.0; rtol = 1.0e-12)
    @test isapprox(est_dir.retention_rate, 0.98; rtol = 1.0e-12)
    # Edge case A = 0
    est_zero = effective_size(def_dir, [0.0 0.0; 0.0 1.0], [0.0 0.0; 0.0 0.9])
    @test isnan(est_zero.value) && isnan(est_zero.retention_rate)
    # Edge case zero drift -> Inf
    est_inf = effective_size(def_dir, G_t, G_t)
    @test isinf(est_inf.value) && est_inf.retention_rate == 1.0
    # Edge case variance increase -> NaN + signed retention_rate > 1
    est_inc = effective_size(def_dir, G_t, [1.05 0.2; 0.2 0.8])
    @test isnan(est_inc.value) && isapprox(est_inc.retention_rate, 1.05; rtol = 1.0e-12)

    # Multi-trait World dispatch
    p_2t = Params(
        PopSize = 40, NoQTL = 10, Ploidy = 2, NoTraits = 2, Drift = true,
        NoGenerations = 10, MutationScalar = 0.0, InitFitnessSD = 5.0
    )
    w2a = World(p_2t)
    setgenomes!(w2a, 0.2 .* randn(Xoshiro(605), 2, 10, 2, 40))
    w2b = QTLSim.shared_copy(w2a)
    run!(w2b, Xoshiro(606))
    est_2w = effective_size(DirectionalAdaptiveEffectiveSize([1.0, 0.5]), w2a, w2b)
    @test est_2w isa EffectiveSizeEstimate && isfinite(est_2w.retention_rate)

    # 6. CoalescentEffectiveSize (pairwise diversity pi / 4mu & pedigree TMRCA)
    est_c_ped = effective_size(CoalescentEffectiveSize(), ped)
    @test est_c_ped isa EffectiveSizeEstimate && isfinite(est_c_ped.value) &&
        est_c_ped.value > 0.0
    est_c_ld = effective_size(CoalescentEffectiveSize(; mutation_rate = 1.0e-3), s0)
    @test est_c_ld isa EffectiveSizeEstimate && isfinite(est_c_ld.value) &&
        est_c_ld.value > 0.0

    # 7. ProportionalEffectiveSize & TemporalHarmonicEffectiveSize (exact vs harmonic)
    est_prop = effective_size(ProportionalEffectiveSize(0.25), w_va0)
    @test est_prop.source === :imposed && isapprox(est_prop.value, 7.5; atol = 1.0e-12)
    est_th_ex = effective_size(TemporalHarmonicEffectiveSize(; exact = true), p_va, out_va)
    est_th_hm = effective_size(TemporalHarmonicEffectiveSize(; exact = false), p_va, out_va)
    @test est_th_ex isa EffectiveSizeEstimate && est_th_hm isa EffectiveSizeEstimate
    @test isapprox(est_th_ex.value, 30.0; rtol = 1.0e-10)
    @test isapprox(est_th_hm.value, 30.0; rtol = 1.0e-10)

    # 8. evaluate_resilience: CriticalSpeedResilience & EvolutionaryRescueResilience
    p_res = Params(
        PopSize = 120, NoQTL = 20, Ploidy = 2, Heritability = 0.5, PhenotypeVar = 1.0,
        MutationScalar = 0.005, MutationRatePerGamete = 1.0e-3, RecombPoissonMean = 3.0,
        InitFitnessSD = 2.5, Demography = :beverton_holt, GrowthRate = 3.0,
        MoveFitnessSDGen = 0, MoveType = :continuous, MoveFitnessSD = 0.18,
        NoGenerations = 40, Sample = 10
    )
    cs = evaluate_resilience(CriticalSpeedResilience(), p_res)
    @test cs isa ResilienceEstimate && cs.endpoint === :critical_speed && cs.value > 0.0
    @test isapprox(cs.value, drift_critical_rate(p_res).k; atol = 1.0e-12)
    cs_nodrift = evaluate_resilience(CriticalSpeedResilience(), p_res; drift = false)
    @test cs_nodrift isa ResilienceEstimate && cs_nodrift.value > 0.0

    er = evaluate_resilience(
        EvolutionaryRescueResilience(; horizon = 35, threshold = 2),
        p_res; n_reps = 12, rng = Xoshiro(607)
    )
    @test er isa ResilienceEstimate && er.endpoint === :evolutionary_rescue_probability
    @test er.counterfactual !== nothing
    @test er.value >= er.counterfactual
end
