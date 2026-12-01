# Tests: live eco-evolutionary bridge extension QTLSimPopulationViabilityExt.
#
# When `PopulationViability` is not in the active environment (standard standalone
# QTLSim.jl test run), verifies that unloaded bridge stubs fail cleanly with an
# informative error. When `PopulationViability` IS available (cross-package test
# environment), exercises the full live diploid multi-locus extinction-vortex,
# assisted-gene-flow rescue, minimum-kinship pairing, and resilience workflows!

using EcologicalInterfaces: AdditiveVarianceEffectiveSize, EffectiveSizeEstimate,
                            EvolutionaryRescueResilience, InbreedingEffectiveSize,
                            PersistenceResilience, ProportionalEffectiveSize,
                            ResilienceEstimate, TemporalHarmonicEffectiveSize,
                            evaluate_resilience

if Base.find_package("PopulationViability") === nothing
    @testset "QTLSimPopulationViabilityExt unloaded stubs" begin
        p = Params(PopSize=40, NoQTL=10, Ploidy=2)
        @test Base.get_extension(QTLSim, :QTLSimPopulationViabilityExt) === nothing
        @test_throws ErrorException qtsim_genetic_coupling(p)
        @test_throws ErrorException coupled_extinction_vortex(nothing, p; n0=30)
        @test_throws ErrorException coupled_genetic_rescue(nothing, p; n0=30)
    end
else
    @eval using PopulationViability: PopulationViability, AbstractGeneticCoupling,
                                     AbstractGeneticState, ExtinctionVortexResult,
                                     ExtinctionVortexSpec, GeneticRescuePolicyResult,
                                     GeneticRescueSpec, StochasticPVAModel,
                                     apply_gene_flow!, baseline_coupling,
                                     genetic_fitness_factor, genetic_summary,
                                     init_genetic_state, simulate_extinction_vortex,
                                     simulate_genetic_rescue, step_genetics!

    @testset "QTLSimPopulationViabilityExt live eco-evolutionary coupling" begin
        ext = Base.get_extension(QTLSim, :QTLSimPopulationViabilityExt)
        @test ext !== nothing

        p_gen = Params(PopSize=100, NoQTL=15, Ploidy=2, Heritability=0.5, PhenotypeVar=1.0,
                       MutationScalar=0.002, MutationRatePerGamete=5e-4,
                       RecombPoissonMean=3.0, InitFitnessSD=4.0)
        load_spec = DeleteriousLoadSpec(400; s=0.25, h=0.02, mutation_rate=1e-4,
                                        recomb_mean=Inf)

        # 1. Generic coupling protocol hooks
        coup = qtsim_genetic_coupling(p_gen; load_spec, initial_lethal_equivalents=3.5,
                                      mating=:random, couple_trait_fitness=false,
                                      max_genetic_pop=100)
        @test coup isa AbstractGeneticCoupling
        st = init_genetic_state(coup, 24, Xoshiro(701))
        @test st isa AbstractGeneticState
        @test 0.0 < genetic_fitness_factor(st) <= 1.0
        gs0 = genetic_summary(st)
        @test gs0.F == 0.0 && gs0.Ne > 0.0 && gs0.masked_load > 1.5

        # Stepping small population increases IBD inbreeding F and exposes recessive load
        for _ in 1:12
            step_genetics!(st, 10, Xoshiro(702))
        end
        gs1 = genetic_summary(st)
        @test gs1.F > 0.20
        @test gs1.realized_load > gs0.realized_load

        # Live apply_gene_flow! introduces unrelated outbred donor genomes & drops IBD F in F1
        F_before_gf = gs1.F
        out_m = apply_gene_flow!(st, 8, 10, Xoshiro(703))
        @test out_m == 1.0
        step_genetics!(st, 18, Xoshiro(704))
        gs_after = genetic_summary(st)
        @test gs_after.F < F_before_gf

        # Baseline coupling disables deleterious load cleanly
        bc = baseline_coupling(coup)
        bst = init_genetic_state(bc, 24, Xoshiro(701))
        @test genetic_fitness_factor(bst) == 1.0

        # 2. Live coupled extinction vortex: inbreeding depression accelerates extinction!
        demo = StochasticPVAModel(; survival=0.76, fecundity=0.34, env_sd_survival=0.10,
                                  density_dependence=:ceiling, carrying_capacity=120.0)
        coup_vortex = qtsim_genetic_coupling(p_gen; load_spec,
                                             initial_lethal_equivalents=4.0,
                                             mating=:random, couple_trait_fitness=false,
                                             max_genetic_pop=80)
        vres = coupled_extinction_vortex(demo, coup_vortex; n0=14, horizon=35, n_reps=40,
                                         quasi_extinction_threshold=2, rng=Xoshiro(710))
        @test vres isa ExtinctionVortexResult
        @test vres.final_extinction_prob > vres.baseline_extinction_prob + 0.15
        @test vres.vortex_acceleration_ratio > 1.25
        @test any(f -> isfinite(f) && f > 0.15, vres.mean_inbreeding)

        # 3. Live coupled genetic rescue: assisted gene flow rescues viability!
        rres = coupled_genetic_rescue(demo, coup_vortex; n0=14, horizon=35, n_reps=40,
                                      quasi_extinction_threshold=2,
                                      recovery_threshold=40.0, pulse_size=6, frequency=8,
                                      start_time=6, rng=Xoshiro(711))
        @test rres isa GeneticRescuePolicyResult
        @test rres.extinction_prob_reduction > 0.15
        @test rres.rescued_recovery_prob >= rres.baseline_recovery_prob
        @test rres.mean_rescue_events > 0.0

        # Triggered genetic rescue (triggered by low N or high F)
        rres_trig = coupled_genetic_rescue(demo, p_gen; load_spec,
                                           initial_lethal_equivalents=4.0,
                                           couple_trait_fitness=false, max_genetic_pop=80,
                                           n0=14, horizon=35, n_reps=30,
                                           quasi_extinction_threshold=2, pulse_size=6,
                                           trigger_n=12.0, trigger_f=0.15, cooldown=6,
                                           max_events=4, rng=Xoshiro(712))
        @test rres_trig.extinction_prob_reduction > 0.10
        @test rres_trig.mean_rescue_events > 0.0

        # 4. Minimum-kinship captive pairing reduces inbreeding & improves viability vs random mating!
        coup_mk = qtsim_genetic_coupling(p_gen; load_spec, initial_lethal_equivalents=4.0,
                                         mating=:minimum_kinship, kinship_method=:blocks,
                                         couple_trait_fitness=false, max_genetic_pop=80)
        vres_mk = coupled_extinction_vortex(demo, coup_mk; n0=14, horizon=35, n_reps=40,
                                            quasi_extinction_threshold=2, rng=Xoshiro(710))
        # Minimum-kinship pairing slows F accumulation & lowers extinction risk
        @test isfinite(vres_mk.mean_inbreeding[12]) && isfinite(vres.mean_inbreeding[12])
        @test vres_mk.mean_inbreeding[12] < vres.mean_inbreeding[12]
        @test vres_mk.final_extinction_prob <= vres.final_extinction_prob + 0.05

        # 5. Pluggable AbstractEffectiveSizeDefinition + EcologicalInterfaces resilience on live coupled specs
        for ned in (InbreedingEffectiveSize(), ProportionalEffectiveSize(0.5),
                    AdditiveVarianceEffectiveSize(), TemporalHarmonicEffectiveSize())
            c_ne = qtsim_genetic_coupling(p_gen; load_spec, initial_lethal_equivalents=2.5,
                                          ne_definition=ned, max_genetic_pop=60)
            vr_ne = coupled_extinction_vortex(demo, c_ne; n0=16, horizon=15, n_reps=10,
                                              rng=Xoshiro(720))
            @test isfinite(vr_ne.mean_ne[end]) || isnan(vr_ne.mean_ne[end])
        end

        spec_live = ExtinctionVortexSpec(demo; genetics=coup_vortex, n0=14, horizon=25,
                                         n_reps=25, quasi_extinction_threshold=2)
        pr_live = evaluate_resilience(PersistenceResilience(; horizon=25, threshold=2),
                                      spec_live; rng=Xoshiro(721))
        @test pr_live isa ResilienceEstimate && pr_live.counterfactual !== nothing
        @test pr_live.value < pr_live.counterfactual

        rspec_live = GeneticRescueSpec(demo; genetics=coup_vortex, n0=14, horizon=25,
                                       n_reps=25, quasi_extinction_threshold=2,
                                       pulse_size=6, frequency=8, start_time=6)
        er_live = evaluate_resilience(EvolutionaryRescueResilience(; horizon=25,
                                                                   threshold=2),
                                      rspec_live; rng=Xoshiro(722))
        @test er_live isa ResilienceEstimate && er_live.counterfactual !== nothing
        @test er_live.value > er_live.counterfactual
    end
end
