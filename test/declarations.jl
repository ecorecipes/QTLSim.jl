# Tests: declarations. Included by runtests.jl, which loads the packages and defines `Ext` and
# the operators; run alone with `julia --project=vignettes test/runtests.jl declarations`.

@testset "closures declared as data: :auto read from the declarations is the hand-written rule" begin
    L = lifecycle(); g = L.generation
    # the rule as written before the declarations (moments.jl's and trait_moments.jl's
    # resolve_loci, QTLSim.moments_loci at 45280fb), kept here as the reference
    legacy_loci(p) = p.NoTraits > 1 ? :rare_local : :rare_alleles
    function legacy_one(ps, cycle)
        mf = Ext.mutate_fields(cycle)
        mf === nothing && return :multilocus
        qs = isempty(mf) ? ps : [Params(q; mf...) for q in ps]
        rs = unique([legacy_loci(q) for q in qs])
        length(rs) == 1 && rs[1] in (:rare_alleles, :rare_local) || return :multilocus
        l = rs[1]
        l === :rare_alleles && length(ps) > 1 && (l = :rare_local)
        l
    end
    function legacy_traits(ps, cycle)
        ps[1].ReactionNorm && return :multilocus
        fields = (:MutationScalar, :MutationRatePerGamete, :MutCorr, :MutCov)
        fs = unique(
            [
                NamedTuple(k => v for (k, v) in pairs(Ext.stepparams(x)) if k in fields)
                    for x in Ext.stepsof(cycle) if !(x isa Catlab.ObExpr) && Ext.stepname(x) === :mutate
            ]
        )
        length(fs) > 1 && return :multilocus
        qs = isempty(fs) ? ps : [Params(q; only(fs)...) for q in ps]
        rs = unique([legacy_loci(q) for q in qs])
        length(rs) == 1 && rs[1] in (:rare_alleles, :rare_local) || return :multilocus
        rs[1]
    end
    base = Params(PopSize = 30, NoQTL = 5, NoGenerations = 4, MutationScalar = 0.01, MutationRatePerGamete = 0.01)
    models = [
        base, Params(base; NoTraits = 2, MutCorr = 0.3), Params(base; NoTraits = 3),
        Params(base; NoTraits = 2, ReactionNorm = true, Plasticity = 0.2),
    ]
    n = 0
    # run_moments resolves :auto without `between` (a haploid metapopulation with between = true
    # is rejected afterwards, by check_between, as before)
    for p0 in models, ploidy in (1, 2), k in (1, 2, 4), mut in (:none, :same, :different)
        p = Params(p0; Ploidy = ploidy)
        same = withparams(g, p; MutationScalar = 0.02)
        other = withparams(g, p; MutationScalar = 0.03)
        cycle = k == 1 ? (mut === :none ? g : mut === :same ? same ⋅ same : same ⋅ other) :
            (
                mut === :none ? foldl(⊗, fill(g, k)) : mut === :same ? foldl(⊗, fill(same, k)) :
                foldl(⊗, [same; fill(other, k - 1)])
            ) ⋅ L.migrate(k)
        ps = fill(p, k)
        new = p.NoTraits == 1 ? Ext.resolve_loci(ps, cycle, :auto)[1] : Ext.resolve_trait_loci(ps, cycle, :auto)[1]
        old = p.NoTraits == 1 ? legacy_one(ps, cycle) : legacy_traits(ps, cycle)
        @test new === old
        n += 1
        # the Params-only rule (QTLSim.moments_loci, multilocus_equilibrium's default); the
        # legacy rule gave :rare_local for a heritable reaction norm, fixed below
        @test QTLSim.moments_loci(p) === (p.ReactionNorm ? :multilocus : legacy_loci(p))
    end
    @test n == 4 * 2 * 3 * 3
    # regression: a heritable reaction norm, whose moments run with :multilocus, had
    # moments_loci = :rare_local (support matrix, 2026-11-11); now the declarations decide
    rn = models[4]
    @test QTLSim.auto_closure(QTLSim.closure_context(rn)) === :multilocus
    @test QTLSim.moments_loci(rn) === :multilocus
    @test Ext.resolve_trait_loci([rn], g, :auto)[1] === :multilocus
    # so multilocus_equilibrium's default is the multilocus model; without drift its elevation
    # entry is the reaction norm's run_moments at ε = 0 (a fixed optimum at 0)
    rq = Params(rn; PopSize = 1000, NoQTL = 20, NoGenerations = 3000, MoveType = :continuous, MoveFitnessSD = 0.0)
    eq = multilocus_equilibrium(rq)
    @test eq.VG == multilocus_equilibrium(rq; loci = :multilocus).VG
    @test eq.VG[1, 1] ≈ run_moments(rq).gmatrix[end][1, 1] rtol = 1.0e-9
    # the declarations: ranks increase along the order, every arrow points to a coarser closure
    cs = QTLSim.closures()
    @test [c.name for c in cs] == [:aggregate, :multilocus, :rare_alleles, :rare_local, :spectrum]
    @test all(QTLSim.closure(r).rank < c.rank for c in cs for r in c.refines)
    @test_throws ArgumentError QTLSim.closure(:gaussian)
    @test QTLSim.auto_closure(QTLSim.closure_context(base; ndemes = 3)) === :rare_local
    @test QTLSim.auto_closure(QTLSim.closure_context(base; uniform_mutation = false)) === :multilocus
end

@testset "closures declared as data: the domains are the lowering's guards" begin
    L = lifecycle(); g = L.generation
    base = Params(PopSize = 30, NoQTL = 5, NoGenerations = 4, MutationScalar = 0.01, MutationRatePerGamete = 0.01)
    models = [base, Params(base; NoTraits = 2, MutCorr = 0.3), Params(base; NoTraits = 2, ReactionNorm = true, Plasticity = 0.2)]
    # regression: several traits in several demes accepted loci = :spectrum (its guard was only on
    # the one-deme path) and ran the rare-alleles closure; every probe now runs exactly in the domain
    for p0 in models, ploidy in (1, 2), k in (1, 3), between in (false, true), uniform in (true, false)
        p = Params(p0; Ploidy = ploidy)
        gm = withparams(g, p; MutationScalar = 0.02)
        cycle = k == 1 ? (uniform ? g : g ⋅ gm) : (uniform ? foldl(⊗, fill(g, k)) : gm ⊗ g ⊗ g) ⋅ L.migrate(k)
        ctx = QTLSim.closure_context(p; ndemes = k, uniform_mutation = uniform, between)
        for c in QTLSim.closures()
            runs = try
                k == 1 ? run_moments(p; cycle, loci = c.name, between) :
                    run_moments(fill(p, k); cycle, loci = c.name, between, migration_rate = 0.01)
                true
            catch e
                e isa ArgumentError || rethrow()
                false
            end
            @test runs == c.domain(ctx)
            c.auto(ctx) && c.name !== :multilocus && @test c.domain(ctx)     # the automatic domain is in the domain
        end
    end
    # every path into the spectrum with matrices is refused: several traits in several demes,
    # and the trait recursion called directly, with one trait or several, in one deme
    p2 = models[2]
    @test_throws ArgumentError run_moments(
        fill(p2, 3); cycle = foldl(⊗, fill(g, 3)) ⋅ L.migrate(3), loci = :spectrum,
        migration_rate = 0.01
    )
    @test_throws ArgumentError run_moments(p2; cycle = foldl(⊗, fill(g, 3)) ⋅ L.migrate(3), loci = :spectrum)
    @test_throws ArgumentError Ext.run_trait_moments(p2; loci = :spectrum)
    @test_throws ArgumentError Ext.run_trait_moments(base; loci = :spectrum)
end

@testset "declared model morphisms: generated reduction tests" begin
    ms = vcat(model_morphisms(), QTLSim.closure_order())
    @test length(ms) == 8 && all(m -> !isempty(m.reductions), ms)
    @test all(m -> m.kind in (:embedding, :projection, :restriction, :conjugacy, :refinement), ms)
    for m in ms, r in m.reductions
        res = QTLSim.check_reduction(r)
        @test res.pass
        res.pass || @info "reduction failed" m.name r.name res.difference
    end
    # every closure but the coarsest reduces to another along the declared order
    arrows = [(m.from, m.to) for m in QTLSim.closure_order()]
    @test all(c -> c.name === :aggregate || any(a -> a[1] == ":$(c.name)", arrows), QTLSim.closures())
end

@testset "naturality harness: comparisons, the square of each step, a case" begin
    S = QTLSim.Statistic("x", out -> out.x)
    outs = [(x = v,) for v in (1.0, 1.2, 0.8, 1.1, 0.9)]
    r = QTLSim.compare_stat(:band, S, 0.05, :kernel, :moments, outs, [(x = 1.0,)])
    @test r.pass && r.from ≈ 1.0 && abs(r.measure) < 1.0e-12
    @test !QTLSim.compare_stat(:band, S, 0.05, :kernel, :moments, outs, [(x = 2.0,)]).pass
    @test !QTLSim.compare_stat(:band, S, 0.05, :kernel, :moments, [(x = NaN,), (x = 1.0,)], [(x = 1.0,)]).pass  # NaN fails
    @test QTLSim.compare_stat(:z, S, 4.0, :kernel, :moments, outs, [(x = 1.05,)]).pass
    @test QTLSim.compare_stat(:exact, S, 1.0e-12, :moments, :theory, [(x = [1.0, 2.0],)], [(x = [1.0, 2.0],)]).pass
    @test !QTLSim.compare_stat(:exact, S, 1.0e-12, :moments, :theory, [(x = [1.0, 2.0],)], [(x = [1.0, 2.1],)]).pass
    # the KS p-value against HypothesisTests' asymptotic value for D = 0.5, n = m = 10: P(K > √5·0.5)
    @test QTLSim.ks_pvalue(1:10, 6:15) ≈ QTLSim.ccdf(QTLSim.Kolmogorov(), sqrt(5) * 0.5) rtol = 1.0e-12
    @test QTLSim.ks_pvalue(randn(Xoshiro(1), 200), randn(Xoshiro(2), 200)) > 0.01
    # a derived statistic: combine the parts' means, SE by bootstrap
    D = QTLSim.Statistic("ratio", [QTLSim.Statistic("a", o -> o.a), QTLSim.Statistic("b", o -> o.b)], (a, b) -> a / b)
    e = QTLSim.replicate_estimate(D, :kernel, [(a = 1.0, b = 2.0), (a = 3.0, b = 2.0)])
    @test e.value == 1.0 && e.se > 0
    @test_throws ArgumentError QTLSim.check_case(
        NaturalityCase(
            name = "x", params = Params(), from = :moments, to = :kernel,
            statistics = [S => 0.1]
        )
    )
    @test_throws ArgumentError QTLSim.check_case(
        NaturalityCase(
            name = "x", params = Params(), criterion = :ks,
            statistics = [S => 0.1]
        )
    )
    # the exact square: the neutral moments are deme_coalescence's recursion read forward
    L = lifecycle(); g = L.generation
    pn = Params(
        Ploidy = 2, NoQTL = 20, PhenotypeVar = 1.0, Heritability = 0.5, MutationScalar = 0.002,
        MutationRatePerGamete = 0.05, Drift = true, PopSize = 30, NoGenerations = 60, Sample = 1
    )
    M = island_migration(3, 0.02)
    th(c) = (
        x = neutral_deme_variances(backward_migration(M, 30), 30, muteVar(pn); t = collect(1:59), origins = :exchange);
        (gen = collect(1:59), within = [sum(y.within) / 3 for y in x])
    )
    W = QTLSim.Statistic("V_W", o -> error(); moments = o -> o.metapop.within[2:60], theory = o -> o.within)
    rc = check_naturality(
        foldl(⊗, fill(g, 3)) ⋅ L.migrate(3), fill(pn, 3); from = :moments, to = :theory, criterion = :exact,
        statistic = W, tolerance = 1.0e-10, replicates = 1,
        options = (migration_rate = M, moments = (between = true,), theory = th)
    )
    @test rc.pass && rc.reproduced && rc.rows[1].measure < 1.0e-10
    @test occursin("reproduced", sprint(show, MIME"text/plain"(), rc))
    # a stochastic square: the kernel's V_G against the multilocus moments (a short, loose case)
    pk = Params(
        PopSize = 200, NoQTL = 10, Ploidy = 2, NoGenerations = 1500, PhenotypeVar = 1.0, Heritability = 0.5,
        MutationScalar = 0.01, MutationRatePerGamete = 0.01, Sample = 10
    )
    rk = check_naturality(
        nothing, pk; statistic = QTLSim.window_mean(:geno_var, 1000:10:1490), tolerance = 0.25, replicates = 6,
        options = (moments = (loci = :multilocus, erosion = true),), seed = 3
    )
    @test rk.pass && length(rk.values[:kernel]) == 6 && haskey(rk.values[:kernel][1], :geno_mean)
    # the square of each step: the aggregate recursion inherits all of selection's reduction,
    # so the square of reproduce fails, and develop's and select's hold; the multilocus model's all hold
    ps = Params(
        PopSize = 1000, NoQTL = 100, Ploidy = 2, PhenotypeVar = 1.0, Heritability = 0.5, MutationScalar = 0.02,
        MutationRatePerGamete = 0.01, InitFitnessSD = 4.0, RecombPoissonMean = 3.0
    )
    agg = naturality_steps(ps; loci = :aggregate, replicates = 60, burnin = 2000, seed = 1, tolerance = 0.1)
    f = QTLSim.first_failure(agg)
    @test f !== nothing && f.step === :reproduce && f.observable === :VG
    @test all(r -> r.pass, filter(r -> r.step in (:develop, :select), agg))
    ml = naturality_steps(ps; loci = :multilocus, replicates = 60, burnin = 2000, seed = 1, tolerance = 0.1)
    @test QTLSim.first_failure(ml) === nothing
    @test [r.step for r in ml if r.observable === :VG] == [:develop, :select, :reproduce, :record, :rescale, :mutate, :swap]
    @test_throws ArgumentError naturality_steps(Params(ps; NoTraits = 2))
end

@testset "naturality harness: Welch's t, point differences, missing replicates, lag and persistence, :qtsim" begin
    S = QTLSim.Statistic("x", out -> out.x)
    # Welch's t, as validate/compare_to_qtsim.jl computes it
    a, b = [1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 6.0]
    @test QTLSim.welch_t(a, b) ≈ (2.5 - 4.0) / sqrt(var(a) / 4 + var(b) / 3 + eps())
    @test isnan(QTLSim.welch_t([1.0], b))
    outs = [(x = v,) for v in (1.0, 1.2, 0.8, 1.1, 0.9)]
    @test QTLSim.compare_stat(:welch, S, 4.0, :kernel, :qtsim, outs, outs).pass
    r = QTLSim.compare_stat(:welch, S, 4.0, :kernel, :qtsim, outs, [(x = v + 1,) for v in (1.0, 1.2, 0.8, 1.1, 0.9)])
    @test !r.pass && r.measure < -4
    @test QTLSim.check_case(
        NaturalityCase(
            name = "x", params = Params(), to = :qtsim, criterion = :welch,
            statistics = [S => 4.0]
        )
    ) isa NaturalityCase
    @test_throws ArgumentError QTLSim.check_case(
        NaturalityCase(
            name = "x", params = Params(), to = :qtsim, criterion = :band,
            statistics = [S => 4.0]
        )
    )
    # :diff: the point estimate alone, no allowance for sampling error
    A = QTLSim.Statistic("x", out -> out.x; scale = _ -> 1.0)
    @test QTLSim.compare_stat(:diff, A, 0.1, :kernel, :moments, outs, [(x = 1.09,)]).pass
    @test !QTLSim.compare_stat(:diff, A, 0.1, :kernel, :moments, outs, [(x = 1.11,)]).pass
    @test QTLSim.compare_stat(:band, A, 0.1, :kernel, :moments, outs, [(x = 1.11,)]).pass      # the band allows 1.96 SE
    # `missing` leaves a replicate out, and the count is reported
    Sv = QTLSim.surviving(S)
    mixed = [(x = 1.0, extinct = false), (x = 99.0, extinct = true), (x = 3.0, extinct = false)]
    e = QTLSim.replicate_estimate(Sv, :kernel, mixed)
    @test e.value == 2.0 && e.n == 2 && e.samples == [1.0, 3.0]
    @test QTLSim.replicate_estimate(Sv, :kernel, [(x = 1.0, extinct = true)]).n == 0
    D = QTLSim.surviving(QTLSim.Statistic("ratio", [QTLSim.Statistic("a", o -> o.a), QTLSim.Statistic("b", o -> o.b)], (a, b) -> a / b))
    @test QTLSim.replicate_estimate(D, :kernel, [(a = 1.0, b = 2.0, extinct = false), (a = 9.0, b = 1.0, extinct = true)]).value == 0.5
    c = NaturalityCase(name = "x", params = Params(), to = :qtsim, criterion = :welch, statistics = [Sv => 4.0], replicates = 3)
    row = QTLSim.compare_stat(:welch, Sv, 4.0, :kernel, :qtsim, mixed, mixed)
    @test row.from_n == 2 && occursin("kernel 2 of 3", QTLSim.fmtused(row, c))
    # the lag θ − z̄ and its square, and the generations after a start
    tab = (gen = [0, 1, 2, 3], theta = [0.0, 1.0, 2.0, 3.0], pheno_mean = [0.0, 0.5, 1.0, 1.0])
    @test QTLSim.statvalue(QTLSim.lag_mean(1:3), :slim, tab) ≈ (0.5 + 1.0 + 2.0) / 3
    @test QTLSim.statvalue(QTLSim.lag_mean(2:3; squared = true), :qtsim, tab) ≈ (1.0 + 4.0) / 2
    @test isnan(QTLSim.statvalue(QTLSim.lag_mean(10:20), :kernel, tab))
    @test QTLSim.statvalue(QTLSim.persistence(2), :kernel, tab) == 2

    # the :qtsim backend: QTSim's model only, checked before anything runs
    L = lifecycle(); g = L.generation
    p = Params(
        Sample = 10, PopSize = 100, NoQTL = 1, Ploidy = 2, NoGenerations = 300, PhenotypeVar = 0.02, Heritability = 0.5,
        MutationScalar = 0.02, MutationRatePerGamete = 0.5, InitFitnessSD = 0.3
    )
    st = QTLSim.window_mean(:geno_var, 200:299)
    q(cycle, pq; kw...) = check_naturality(
        cycle, pq; to = :qtsim, criterion = :welch, statistic = st, tolerance = 4.0,
        replicates = 2, options = (qtsim = (qtsim = "/nonexistent/QTSim",),), kw...
    )
    for bad in (
            (Drift = true,), (NoTraits = 2,), (MoveType = :periodic,), (Demography = :beverton_holt,),
            (Selection = :fecundity,), (CrossoverModel = :all,), (Plasticity = 0.5,), (PlasticityCostSD = 1.0,),
        )
        @test_throws ArgumentError q(nothing, Params(p; bad...))
    end
    @test_throws ArgumentError q(withparams(g; ω = 0.3), p)
    @test_throws ArgumentError q(g ⊗ g, fill(p, 2))
    # QTSim's table, as QTSim prints it (six decimals; no line for the generation that died)
    txt = "Generations:\t300\nGeneration\tPhenotype Mean\tPhenotype Ratio\tGenotype Var\tP Survived\tFitness Function Mean\t" *
        "Fitness Function SD\tSurviving Slope\tSurviving Standardised Slope\tw\t\n" *
        "0\t0.001000\t0.010000\t0.000123\t95\t0.000000\t0.300000\t0.1\t0.2\t0.3\t\n" *
        "10\t-0.002000\t-0.020000\t0.000456\t97\t0.000000\t0.300000\t0.1\t0.2\t0.3\t\nPop all died.\n"
    t = Ext.parse_qtsim(txt, p)
    @test t.gen == [0, 10] && t.pheno_mean == [0.001, -0.002] && t.geno_var == [0.000123, 0.000456] && t.nsurv == [95, 97]
    @test t.theta == [0.0, 0.0] && t.omega == [0.3, 0.3] && t.popsize == [100, 100] && t.extinct
    @test !Ext.parse_qtsim(replace(txt, "Pop all died.\n" => ""), p).extinct
    # a run against the C reference, when it is found (ENV["QTSIM"], the bundled build, or the paper's binary)
    if Ext.harness_qtsim() === nothing
        @info "QTSim not found: the :qtsim runs are skipped"
    else
        rq = check_naturality(
            nothing, p; to = :qtsim, criterion = :welch, statistic = [st, QTLSim.persistence(0)],
            tolerance = [4.0, 4.0], replicates = 4, seed = 9
        )
        @test rq.pass && length(rq.values[:qtsim]) == 4
        o = rq.values[:qtsim][1]
        @test o.gen == collect(0:10:290) && !o.extinct && o.geno_var[1] == 0 && o.geno_var[end] > 0 && all(==(100), o.popsize)
        # different seeds, different runs; the same seed, the same run
        @test rq.values[:qtsim][1].geno_var != rq.values[:qtsim][2].geno_var
        @test check_naturality(
            nothing, p; to = :qtsim, criterion = :welch, statistic = st, tolerance = 4.0, replicates = 1,
            seed = 9
        ).values[:qtsim][1] == o
    end
end

@testset "support matrix and explain (generated from the probes and the declarations)" begin
    rows = support_matrix()
    @test length(rows) == 20 * 3 * 7
    @test all(r -> r.status in (:supported, :untested, :unsupported, :na, :error), rows)
    @test only(r for r in rows if r.feature == "QTSim's generation" && r.model == "one trait" && r.column === :kernel).status === :supported
    @test only(r for r in rows if r.feature == "QTSim's generation" && r.model == "reaction norm" && r.column === :slim).status === :unsupported
    # the committed page is the generated one (scripts/support_matrix.jl rewrites it)
    page = joinpath(pkgdir(QTLSim), "docs", "src", "support.md")
    @test isfile(page) && read(page, String) == support_markdown(rows)
    p = Params(PopSize = 50, NoQTL = 5, Ploidy = 2, NoGenerations = 10)
    e = explain(p; io = nothing)
    @test e.closure === :rare_alleles && e.model == OneTraitModel() && all(b -> b.status === :ok, e.backends)
    @test explain(fill(p, 3); migration_rate = 0.01, io = nothing).closure === :rare_local
    er = explain(Params(p; NoTraits = 2, ReactionNorm = true, Plasticity = 0.2); io = nothing)
    @test er.closure === :multilocus && er.backends[2].status === :unsupported
    @test occursin("closure: :rare_alleles", sprint(io -> explain(p; io)))
end


# ─── Phase D.2: Genuine Natural Transformation ModelMorphisms ───────────────

@testset "ModelMorphism natural transformations: composition, identity, associativity" begin
    # Identity natural transformations on all three semantic functors
    for F in (:kernel, :eidos, :moments)
        idF = id_morphism(F)
        @test idF isa ModelMorphism
        @test idF.source_functor === F && idF.target_functor === F
        @test idF.kind === :identity
        for st in (:Zygotes, :Adults, :Survivors, :Offspring)
            @test component(idF, st) === identity
            @test idF[st] === identity
        end
    end
    @test_throws ArgumentError id_morphism(:bogus)
    @test_throws ArgumentError ModelMorphism(:bogus, :moments, Dict{Symbol, Function}())
    @test_throws ArgumentError compose_morphisms(id_morphism(:kernel), id_morphism(:moments))
    @test_throws ArgumentError compose_morphisms(kernel_to_moments_morphism(), kernel_to_eidos_morphism())

    # Vertical composition associativity & left/right unit laws on closure chain
    α = moments_closure_morphism(:rare_local, :rare_alleles)
    β = moments_closure_morphism(:rare_alleles, :multilocus)
    γ = moments_closure_morphism(:multilocus, :aggregate)
    @test α.source_functor === :moments && α.target_functor === :moments
    @test_throws ArgumentError moments_closure_morphism(:aggregate, :multilocus)

    p = Params(
        PopSize = 200, NoQTL = 20, Ploidy = 2, PhenotypeVar = 1.0, Heritability = 0.5,
        MutationScalar = 0.01, MutationRatePerGamete = 0.002, InitFitnessSD = 2.0
    )
    α2 = QTLSim.rare_alleles_effect(p, :rare_local)
    cov0 = Ext.DemeCov(p, [float(p.PopSize)], [0.5]; α2, drift = false, localal = true)
    cov0.gain .= 0.05
    m0 = Ext.Moments(p; zbar = 0.2, VG = 0.5, cov = cov0)
    m0.zs = 0.15; m0.VGs = 0.4; m0.zoff = 0.15; m0.VGoff = 0.45

    lhs_assoc = compose_morphisms(compose_morphisms(α, β), γ)
    rhs_assoc = compose_morphisms(α, compose_morphisms(β, γ))
    vararg_assoc = compose_morphisms(α, β, γ)
    @test lhs_assoc.source_functor === :moments && lhs_assoc.target_functor === :moments
    for st in (:Zygotes, :Adults, :Survivors, :Offspring)
        a = component(lhs_assoc, st)(m0)
        b = component(rhs_assoc, st)(m0)
        c = component(vararg_assoc, st)(m0)
        @test a.zbar == b.zbar == c.zbar
        @test a.VG == b.VG == c.VG
        @test a.VGs == b.VGs == c.VGs
        @test a.VGoff == b.VGoff == c.VGoff
        @test a.cov === nothing && b.cov === nothing && c.cov === nothing
    end

    # Left and right identity laws: id_G ⋅ α == α == α ⋅ id_F
    idM = id_morphism(:moments)
    α_left = compose_morphisms(idM, α)
    α_right = compose_morphisms(α, idM)
    for st in (:Zygotes, :Adults, :Survivors, :Offspring)
        x0 = component(α, st)(m0)
        xl = component(α_left, st)(m0)
        xr = component(α_right, st)(m0)
        @test xl.zbar == x0.zbar == xr.zbar && xl.VG == x0.VG == xr.VG
        @test xl.cov.gain === nothing && xr.cov.gain === nothing
    end

    # Cross-functor composition (:kernel ⇒ :moments composed with :moments ⇒ :moments)
    k2m_ml = kernel_to_moments_morphism(; loci = :multilocus)
    k2m_ag_comp = compose_morphisms(k2m_ml, γ)
    k2m_ag_direct = kernel_to_moments_morphism(; loci = :aggregate)
    @test k2m_ag_comp.source_functor === :kernel && k2m_ag_comp.target_functor === :moments
    @test compose_morphisms(id_morphism(:kernel), k2m_ml).source_functor === :kernel
    @test compose_morphisms(k2m_ml, id_morphism(:moments)).target_functor === :moments

    w = World(p); rng = Xoshiro(7); setgenomes!(w, 0.05 .* randn(rng, p.NoQTL, p.Ploidy, p.PopSize)); init_env!(w, rng); develop!(w)
    for st in (:Zygotes, :Adults)
        mc = component(k2m_ag_comp, st)(w)
        md = component(k2m_ag_direct, st)(w)
        @test mc.zbar ≈ md.zbar && mc.VG ≈ md.VG && mc.cov === nothing && md.cov === nothing
    end

    # Cross-functor composition (:kernel ⇒ :eidos composed with :eidos ⇒ :eidos)
    k2e = compose_morphisms(kernel_to_eidos_morphism(), eidos_rename_morphism(Dict("p1" => "demeA")))
    @test k2e.source_functor === :kernel && k2e.target_functor === :eidos
    @test component(k2e, :Zygotes)(w) == EidosState(:Zygotes, "", ["demeA"])

    # First three declared closure_order() morphisms are directly vertically composable
    co = QTLSim.closure_order()
    co_comp = compose_morphisms(co[1], co[2], co[3])
    @test co_comp.source_functor === :moments && co_comp.target_functor === :moments
    @test component(co_comp, :Zygotes)(m0).cov === nothing
end

@testset "ModelMorphism check_naturality: exact 0 defect natural transformations" begin
    L = lifecycle(); g = L.generation
    p = Params(
        PopSize = 200, NoQTL = 20, Ploidy = 2, NoGenerations = 100, PhenotypeVar = 1.0, Heritability = 0.5,
        MutationScalar = 0.01, MutationRatePerGamete = 0.01, InitFitnessSD = 2.0, Sample = 10
    )
    cov1 = Ext.DemeCov(p, [float(p.PopSize)], [0.4]; drift = false)
    m0 = Ext.Moments(p; zbar = 0.3, VG = 0.4, cov = cov1)

    # 1. Identity on :moments (single deme, all 7 steps)
    rep_id = check_naturality(id_morphism(:moments), g, m0; tol = 1.0e-12)
    @test rep_id isa NaturalityReport
    @test rep_id.pass && rep_id.is_exact && rep_id.max_defect == 0.0 && rep_id.total_defect == 0.0
    @test rep_id.first_failure === nothing && QTLSim.first_failure(rep_id) === nothing
    @test length(rep_id.steps) == 7
    @test [s.step for s in rep_id.steps] == [:develop, :select, :reproduce, :record, :rescale, :mutate, :swap]

    # 2. Deterministic selection + migration moments: deme permutation on symmetric island migration
    k = 3
    zs0, vs0 = [0.5, -0.3, 0.1], [0.2, 0.5, 0.3]
    cov3 = Ext.DemeCov(p, fill(float(p.PopSize), k), vs0; drift = false)
    dm0 = Ext.DemeMoments([Ext.Moments(p; zbar = zs0[i], VG = vs0[i], cov = cov3, idx = i) for i in 1:k])
    M_isl = island_migration(k, 0.08)
    pipe_meta = (L.develop ⊗ L.develop ⊗ L.develop) ⋅
        (L.select ⊗ L.select ⊗ L.select) ⋅
        (L.reproduce ⊗ L.reproduce ⊗ L.reproduce) ⋅
        (L.mutate ⊗ L.mutate ⊗ L.mutate) ⋅
        (L.swap ⊗ L.swap ⊗ L.swap) ⋅
        L.migrate(k)
    rep_isl = check_naturality(
        deme_permutation_morphism([2, 3, 1]; functor = :moments),
        pipe_meta, dm0; tol = 1.0e-12, migration_rate = M_isl
    )
    @test rep_isl.pass && rep_isl.is_exact && rep_isl.max_defect <= 1.0e-13
    @test rep_isl.steps[end].step === :migrate && rep_isl.steps[end].defect <= 1.0e-13

    # 3. Circular stepping stone: rotation is exact (0 defect), non-automorphism fails ONLY at :migrate
    k4 = 4
    zs4, vs4 = [0.6, -0.4, 0.2, -0.1], [0.2, 0.4, 0.3, 0.5]
    cov4 = Ext.DemeCov(p, fill(float(p.PopSize), k4), vs4; drift = false)
    dm4 = Ext.DemeMoments([Ext.Moments(p; zbar = zs4[i], VG = vs4[i], cov = cov4, idx = i) for i in 1:k4])
    M_ring = stepping_stone(k4, 0.06; circular = true)
    pipe4 = (g ⊗ g ⊗ g ⊗ g) ⋅ L.migrate(k4)
    rep_rot = check_naturality(
        deme_permutation_morphism([2, 3, 4, 1]; functor = :moments),
        pipe4, dm4; tol = 1.0e-12, migration_rate = M_ring
    )
    @test rep_rot.pass && rep_rot.is_exact && rep_rot.max_defect <= 1.0e-13
    rep_nonauto = check_naturality(
        deme_permutation_morphism([1, 3, 2, 4]; functor = :moments),
        pipe4, dm4; tol = 1.0e-12, migration_rate = M_ring
    )
    @test !rep_nonauto.pass && rep_nonauto.first_failure.step === :migrate && rep_nonauto.first_failure.defect > 1.0e-4
    @test rep_nonauto.steps[1].defect <= 1.0e-13

    # 4. Exact plasticity conjugacy natural transformation (plastic rate k ⇒ plain rate (1 - φ)k)
    p_pl = Params(
        p; MoveFitnessSDGen = 0, MoveType = :continuous, MoveFitnessSD = 0.04,
        Plasticity = 1.5, OptimumSlope = 2.0
    )
    p_no = Params(p; MoveFitnessSDGen = 0, MoveType = :continuous, MoveFitnessSD = 0.01)
    m_pl = Ext.Moments(p_pl; zbar = 0.1, VG = 0.4, cov = Ext.DemeCov(p_pl, [float(p.PopSize)], [0.4]; drift = false))
    rep_conj = check_naturality(moments_conjugacy_morphism(p_pl, p_no), g, m_pl; tol = 1.0e-12)
    @test rep_conj.pass && rep_conj.is_exact && rep_conj.max_defect <= 1.0e-12

    # 5. Exact closure reductions: haploid :multilocus ⇒ :aggregate and 1-deme :rare_local ⇒ :rare_alleles
    ph = Params(p; Ploidy = 1, NoQTL = 10)
    mh = Ext.Moments(ph; zbar = 0.2, VG = 0.3, cov = Ext.DemeCov(ph, [float(ph.PopSize)], [0.3]; drift = false))
    rep_hap = check_naturality(moments_closure_morphism(:multilocus, :aggregate), g, mh; tol = 1.0e-12)
    @test rep_hap.pass && rep_hap.is_exact && rep_hap.max_defect <= 1.0e-12

    α2_1 = QTLSim.rare_alleles_effect(p, :rare_local)
    m_rl = Ext.Moments(p; zbar = 0.2, VG = 0.4, cov = Ext.DemeCov(p, [float(p.PopSize)], [0.4]; α2 = α2_1, drift = false, localal = true))
    rep_rl = check_naturality(moments_closure_morphism(:rare_local, :rare_alleles), g, m_rl; tol = 1.0e-12)
    @test rep_rl.pass && rep_rl.is_exact && rep_rl.max_defect <= 1.0e-12

    # 6. Exact :eidos ⇒ :eidos natural transformations (identity and bijective pop renaming, including swap)
    e0 = EidosState(:Zygotes, "", ["p1"])
    rep_e_id = check_naturality(id_morphism(:eidos), g, e0; tol = 1.0e-12)
    @test rep_e_id.pass && rep_e_id.is_exact && rep_e_id.max_defect == 0.0
    e2 = EidosState(:Zygotes, "", ["p1", "p2"])
    pipe_e2 = (L.develop ⊗ L.develop) ⋅ (L.select ⊗ L.select) ⋅ (L.reproduce ⊗ L.reproduce) ⋅
        (L.mutate ⊗ L.mutate) ⋅ (L.swap ⊗ L.swap) ⋅ L.migrate(2)
    rep_e_ren = check_naturality(
        eidos_rename_morphism(Dict("p1" => "north", "p2" => "south")),
        pipe_e2, e2; tol = 1.0e-12, migration_rate = 0.05
    )
    @test rep_e_ren.pass && rep_e_ren.is_exact && rep_e_ren.max_defect == 0.0
    rep_e_swap = check_naturality(
        eidos_rename_morphism(Dict("p1" => "p2", "p2" => "p1")),
        pipe_e2, e2; tol = 1.0e-12, migration_rate = 0.05
    )
    @test rep_e_swap.pass && rep_e_swap.is_exact && rep_e_swap.max_defect == 0.0

    # 7. Exact :kernel ⇒ :kernel identity
    w0 = World(p); rng = Xoshiro(9); setgenomes!(w0, 0.05 .* randn(rng, p.NoQTL, p.Ploidy, p.PopSize)); init_env!(w0, rng)
    rep_k_id = check_naturality(id_morphism(:kernel), g, w0; tol = 1.0e-12, seed = 42)
    @test rep_k_id.pass && rep_k_id.is_exact && rep_k_id.max_defect == 0.0
end

@testset "ModelMorphism check_naturality: explicit quantitative moment-closure defects" begin
    L = lifecycle(); g = L.generation

    # 1. Diploid :multilocus ⇒ :aggregate: exact 0 everywhere except explicit LD closure defect at :reproduce
    p = Params(
        PopSize = 500, NoQTL = 20, Ploidy = 2, PhenotypeVar = 1.0, Heritability = 0.5,
        MutationScalar = 0.02, MutationRatePerGamete = 0.01, InitFitnessSD = 2.0, RecombPoissonMean = 3.0
    )
    m_ml = Ext.Moments(p; zbar = 0.0, VG = 1.5, cov = Ext.DemeCov(p, [float(p.PopSize)], [1.5]; drift = false))
    rep_ml_ag = check_naturality(moments_closure_morphism(:multilocus, :aggregate), g, m_ml; tol = 1.0e-6)
    @test !rep_ml_ag.pass && !rep_ml_ag.is_exact
    @test rep_ml_ag.first_failure !== nothing && rep_ml_ag.first_failure.step === :reproduce
    @test rep_ml_ag.first_failure.defect > 1.0e-2
    @test all(s -> s.defect <= 1.0e-12, filter(s -> s.step !== :reproduce, rep_ml_ag.steps))

    # 2. House-of-cards :rare_alleles ⇒ :multilocus: exact 0 everywhere except explicit fourth-cumulant defect at :select
    p_hoc = Params(
        PopSize = 500, NoQTL = 20, Ploidy = 2, PhenotypeVar = 1.0, Heritability = 0.5,
        MutationScalar = 0.05, MutationRatePerGamete = 1.0e-4, InitFitnessSD = 2.0
    )
    α2_hoc = QTLSim.rare_alleles_effect(p_hoc, :rare_alleles)
    m_ra = Ext.Moments(p_hoc; zbar = 0.0, VG = 0.5, cov = Ext.DemeCov(p_hoc, [float(p_hoc.PopSize)], [0.5]; α2 = α2_hoc, drift = false))
    rep_ra_ml = check_naturality(moments_closure_morphism(:rare_alleles, :multilocus), g, m_ra; tol = 1.0e-6)
    @test !rep_ra_ml.pass && rep_ra_ml.first_failure.step === :select
    @test rep_ra_ml.first_failure.defect > 1.0e-4
    @test all(s -> s.defect <= 1.0e-12, filter(s -> s.step !== :select, rep_ra_ml.steps))

    # 3. :rare_local ⇒ :rare_alleles on 2 demes with divergent local optima & migration: defect at :select
    p_loc = Params(
        PopSize = 200, NoQTL = 20, Ploidy = 2, PhenotypeVar = 2.0, Heritability = 0.5,
        MutationScalar = 1.0e-3, MutationRatePerGamete = 2.0e-4, InitFitnessSD = 3.0
    )
    α2_loc = fill(QTLSim.rare_alleles_effect(p_loc, :rare_local), 2)
    cov_loc = Ext.DemeCov(p_loc, [200.0, 200.0], [0.4, 0.4]; α2 = α2_loc, drift = false, localal = true)
    dm_loc = Ext.DemeMoments(
        [
            Ext.Moments(p_loc; zbar = -0.5, VG = 0.4, cov = cov_loc, idx = 1),
            Ext.Moments(p_loc; zbar = 0.5, VG = 0.4, cov = cov_loc, idx = 2),
        ]
    )
    # Populate sinv via one select, then migrate to compute local gain Λ > 0, then check select
    dm_loc.demes[1].θ = -2.0; dm_loc.demes[2].θ = 2.0
    dm_loc.demes[1].sinv = 1.0 / (3.0^2 + 1.4); dm_loc.demes[2].sinv = 1.0 / (3.0^2 + 1.4)
    pipe_loc = L.migrate(2) ⋅ (L.develop ⊗ L.develop) ⋅
        (withparams(L.select, p_loc; θ = -2.0) ⊗ withparams(L.select, p_loc; θ = 2.0))
    rep_loc = check_naturality(
        moments_closure_morphism(:rare_local, :rare_alleles),
        pipe_loc, dm_loc; tol = 1.0e-8, migration_rate = 0.05
    )
    @test !rep_loc.pass && rep_loc.max_defect > 1.0e-6
    @test rep_loc.steps[1].step === :migrate && rep_loc.steps[1].defect <= 1.0e-12

    # 4. :kernel ⇒ :moments step-level naturality via naturality_steps + vertical composition
    ps = Params(
        PopSize = 1000, NoQTL = 100, Ploidy = 2, PhenotypeVar = 1.0, Heritability = 0.5,
        MutationScalar = 0.02, MutationRatePerGamete = 0.01, InitFitnessSD = 4.0, RecombPoissonMean = 3.0
    )
    rng = Xoshiro(1)
    w0 = World(Params(ps; NoGenerations = 2000)); run!(w0, rng; record = false)
    Ext.linkage_equilibrium!(w0, rng)

    k2m_agg = kernel_to_moments_morphism(; loci = :aggregate)
    k2m_ml = kernel_to_moments_morphism(; loci = :multilocus)
    k2m_comp = compose_morphisms(k2m_ml, moments_closure_morphism(:multilocus, :aggregate))

    rep_agg = check_naturality(k2m_agg, g, w0; tol = 0.1, replicates = 60, seed = 1, relative = true)
    @test !rep_agg.pass && rep_agg.first_failure !== nothing && rep_agg.first_failure.step === :reproduce
    @test rep_agg.first_failure.relative_defect > 0.1
    @test all(
        s -> s.defect == 0.0 && s.se == 0.0,
        filter(s -> s.step in (:develop, :record, :rescale, :swap), rep_agg.steps)
    )

    rep_ml = check_naturality(k2m_ml, g, w0; tol = 0.1, replicates = 60, seed = 1, relative = true)
    @test rep_ml.pass
    @test rep_ml.steps[3].relative_defect < rep_agg.steps[3].relative_defect

    # Vertical composite (moments_closure ⋅ kernel_to_moments(:multilocus)) reproduces kernel_to_moments(:aggregate)
    rep_comp = check_naturality(k2m_comp, g, w0; tol = 0.1, replicates = 60, seed = 1, relative = true)
    @test !rep_comp.pass && rep_comp.first_failure.step === :reproduce
    @test isapprox(rep_comp.first_failure.defect, rep_agg.first_failure.defect; rtol = 1.0e-12)

    # Pretty-printing smoke test
    txt = sprint(show, MIME"text/plain"(), rep_agg)
    @test occursin("NaturalityReport", txt) && occursin("reproduce", txt)
end
