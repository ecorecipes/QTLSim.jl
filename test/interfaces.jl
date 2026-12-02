# Tests: EcologicalInterfaces adapter verbs on Params and World.
import EcologicalInterfaces as EI

@testset "with_parameters and aliases" begin
    base = Params(
        PopSize = 60, NoQTL = 5, NoGenerations = 15, Demography = :beverton_holt,
        GrowthRate = 2.0, MoveType = :continuous, MoveFitnessSDGen = 0,
        MoveFitnessSD = 0.02
    )

    @test EI.with_parameters(base, nothing) === base
    @test EI.with_parameters(base, (;)) === base

    p1 = EI.with_parameters(base, (PopSize = 100, NoGenerations = 20))
    @test p1.PopSize == 100 && p1.NoGenerations == 20
    @test base.PopSize == 60 && base.NoGenerations == 15

    # Quantitative-genetics shorthand aliases
    p2 = EI.with_parameters(base, (K = 120, u = 0.001, shift = 0.05, generations = 10, Vs = 10.0))
    @test p2.PopSize == 120
    @test p2.MutationRatePerGamete == 0.001
    @test p2.MoveFitnessSD == 0.05
    @test p2.NoGenerations == 10
    @test selection_variance(p2) ≈ 10.0

    p_ne = EI.with_parameters(base, (Ne = 80,))
    @test p_ne.PopSize == 80

    # Setting shift on a stationary Params activates MoveFitnessSDGen = 0
    still = Params(PopSize = 50, NoQTL = 5, NoGenerations = 10, MoveType = :continuous)
    @test still.MoveFitnessSDGen == -1
    moving = EI.with_parameters(still, (shift = 0.03,))
    @test moving.MoveFitnessSD == 0.03 && moving.MoveFitnessSDGen == 0

    @test_throws ArgumentError EI.with_parameters(base, (Vs = 0.1,))  # below V_E = 0.5
    @test_throws ArgumentError EI.with_parameters(base, (nonexistent_param = 1,))
end

@testset "apply_action, simulate CRN, and outcome" begin
    base = Params(
        PopSize = 80, NoQTL = 5, NoGenerations = 20, Demography = :beverton_holt,
        GrowthRate = 2.5, MoveType = :continuous, MoveFitnessSDGen = 0,
        MoveFitnessSD = 0.02, Seed = 999
    )

    @test EI.apply_action(base, nothing) === base
    @test EI.apply_action(base, EI.no_intervention) === base
    @test EI.apply_action(base, EI.NoIntervention()) === base

    # NamedTuple action (e.g. habitat restoration + climate mitigation)
    p_mit = EI.apply_action(base, (K = 150, shift = 0.005))
    @test p_mit.PopSize == 150 && p_mit.MoveFitnessSD == 0.005
    @test base.PopSize == 80 && base.MoveFitnessSD == 0.02

    # Callable action
    p_fn = EI.apply_action(base, p -> Params(p; MoveFitnessSD = p.MoveFitnessSD / 2))
    @test p_fn.MoveFitnessSD == 0.01

    # CRN: rng overrides p.Seed and gives bit-identical runs for identical rng
    r1 = EI.simulate(base; rng = Xoshiro(42))
    r2 = EI.simulate(base; rng = Xoshiro(42))
    r3 = EI.simulate(base; rng = Xoshiro(43))
    @test r1 == r2
    @test r1.seed == r2.seed
    @test r1.seed != 999
    @test r1.seed != r3.seed

    # CRN across actions: same rng produces identical seed
    r_mit = EI.simulate(p_mit; rng = Xoshiro(42))
    @test r_mit.seed == r1.seed

    # outcome on simulation result
    o = EI.outcome(base, r1)
    @test keys(o) == (:final_N, :mean_trait, :Vg, :extinct, :survival_generations)
    @test all(v -> v isa Float64 && isfinite(v), values(o))
    @test o.extinct == (r1.extinct ? 1.0 : 0.0)
    @test o.survival_generations == (r1.extinct ? Float64(r1.extinct_gen) : Float64(base.NoGenerations))

    # Extinction outcome
    doom = Params(base; InitFitnessSD = 1.0e-6, MoveFitnessSD = 50.0)
    r_doom = EI.simulate(doom; rng = Xoshiro(1))
    o_doom = EI.outcome(doom, r_doom)
    @test o_doom.extinct == 1.0 && o_doom.final_N == 0.0
    @test o_doom.survival_generations == 0.0
    @test all(v -> v isa Float64 && isfinite(v), values(o_doom))

    # World adapter methods
    w = World(base)
    @test EI.outcome(w).final_N == Float64(base.PopSize)
    rw1 = EI.simulate(w; rng = Xoshiro(11))
    rw2 = EI.simulate(w; rng = Xoshiro(11))
    @test rw1 == rw2
    @test w.gen == 0  # non-mutating
    @test keys(EI.outcome(w, rw1)) == (:final_N, :mean_trait, :Vg, :extinct, :survival_generations)

    if Base.find_package("DecisionAnalysis") !== nothing
        @testset "DecisionAnalysis.outcomes end-to-end" begin
            DA = Base.require(Base.identify_package("DecisionAnalysis"))
            draws = (shift = [0.01, 0.05], K = [60, 100])
            actions = [
                :bau => EI.no_intervention,
                :mitigate => (shift = 0.005, K = 120),
            ]
            tbl = DA.outcomes(base, actions, draws; replicates = 2, seed = 77, on_error = :throw)
            @test DA.run_counts(tbl).ok == 8
            @test DA.run_counts(tbl).failed == 0
            @test :final_N in DA.outcome_names(tbl)
            @test :extinct in DA.outcome_names(tbl)
        end
    end
end
