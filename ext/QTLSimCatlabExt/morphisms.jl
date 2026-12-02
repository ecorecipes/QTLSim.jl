# Morphisms between models, and the order of the closures, declared as data (roadmap C7;
# the types are in src/closures.jl). Each declaration says what it maps, when its
# reductions hold and which Lean theorem (if any) proves them, and lists the reductions on
# small cases; test/runtests.jl generates one test per reduction ("declared model
# morphisms"). Several of them repeat hand tests written before the declarations
# (`covers`); those stay.

using QTLSim: ModelMorphism, Reduction, LIFECYCLE_STAGES, check_semantic_functor
import QTLSim: model_morphisms, closure_order

# --- helpers for copying and projecting Moments / DemeMoments states --------------------

function _copy_demecov(c::DemeCov)
    return DemeCov(
        copy(c.T), copy(c.R), copy(c.Q), copy(c.ω), copy(c.ρ), c.origins,
        Dict{Any, Any}(), c.ploidy, c.drift, copy(c.α2),
        c.gain === nothing ? nothing : copy(c.gain)
    )
end
_copy_demecov(::Nothing) = nothing

function _copy_moments(m::Moments; cov = _copy_demecov(m.cov))
    return Moments(
        m.p, m.gen, m.zbar, m.VG, m.VP, m.θ, m.ω, m.nsurv, m.Wbar, m.S,
        m.zs, m.VGs, m.zoff, m.VGoff, m.extinct, m.N, m.Noff, m.θ0,
        m.erosion, m.VE, m.weighted, m.W2bar, cov, m.idx, m.sinv,
        m.shift, copy(m.cues), m.cuegen
    )
end

function _copy_deme_moments(s::DemeMoments)
    isempty(s.demes) && return DemeMoments(Moments[])
    cov = _copy_demecov(s.demes[1].cov)
    return DemeMoments([_copy_moments(m; cov = cov) for m in s.demes])
end

function _copy_state(x::Moments)
    return _copy_moments(x)
end
_copy_state(x::DemeMoments) = _copy_deme_moments(x)
_copy_state(x::EidosState) = EidosState(x.stage, x.code, copy(x.pops))
_copy_state(x) = deepcopy(x)

# --- empirical haplotype moments from a kernel World (for :kernel ⇒ :moments) -----------

function _empirical_cov(
        p::Params, G::Array{Float64, 3}, VG_target::Float64;
        loci::Symbol = :multilocus, erosion::Bool = false
    )
    loci === :aggregate && return nothing
    n = size(G, 3)
    L, P = p.NoQTL, p.Ploidy
    α2 = loci in (:rare_alleles, :rare_local) ? QTLSim.rare_alleles_effect(p, loci) : 0.0
    v_init = isfinite(VG_target) ? max(VG_target, 0.0) : 0.0
    cov = DemeCov(p, [float(max(n, 2))], [v_init]; α2, drift = erosion, localal = loci === :rare_local)
    (n <= 1 || !isfinite(VG_target) || VG_target <= 0.0) && return cov
    nc = length(cov.ω)
    w_ld = nc > 1 ? sum(view(cov.ω, 2:nc)) : 0.0
    if P == 2
        h1 = vec(sum(view(G, :, 1, :); dims = 1))
        h2 = vec(sum(view(G, :, 2, :); dims = 1))
        hbar = (sum(h1) + sum(h2)) / (2n)
        T_tot = (sum(abs2, h1 .- hbar) + sum(abs2, h2 .- hbar)) / (2n)
        R_tot = sum((h1 .- hbar) .* (h2 .- hbar)) / n
        T_gen = 0.0
        R_gen = 0.0
        @inbounds for l in 1:L
            a1 = view(G, l, 1, :)
            a2 = view(G, l, 2, :)
            ab = (sum(a1) + sum(a2)) / (2n)
            T_gen += (sum(abs2, a1 .- ab) + sum(abs2, a2 .- ab)) / (2n)
            R_gen += sum((a1 .- ab) .* (a2 .- ab)) / n
        end
        v_emp = 2 * (T_tot + R_tot)
        sc = v_emp > 0 ? VG_target / v_emp : 1.0
        T_gen *= sc; R_gen *= sc
        T_ld = (T_tot - T_gen / sc) * sc
        R_ld = (R_tot - R_gen / sc) * sc
        if w_ld > 0 && nc > 1
            cov.T[1, 1] = T_gen
            cov.R[1, 1] = R_gen
            for k in 2:nc
                frac = cov.ω[k] / w_ld
                cov.T[1, k] = T_ld * frac
                cov.R[1, k] = R_ld * frac
            end
        else
            cov.T[1, 1] = T_tot * sc
            cov.R[1, 1] = R_tot * sc
        end
        if erosion
            Nf = max(float(n), 2.0)
            for k in 1:nc
                cov.Q[1, 1, k] = -(cov.T[1, k] + cov.R[1, k]) / (2Nf - 2)
            end
        else
            cov.Q .= 0.0
        end
    else
        h1 = vec(sum(view(G, :, 1, :); dims = 1))
        hbar = mean(h1)
        T_tot = sum(abs2, h1 .- hbar) / n
        T_gen = 0.0
        @inbounds for l in 1:L
            a1 = view(G, l, 1, :)
            ab = mean(a1)
            T_gen += sum(abs2, a1 .- ab) / n
        end
        sc = T_tot > 0 ? VG_target / T_tot : 1.0
        T_gen *= sc
        T_ld = (T_tot - T_gen / sc) * sc
        if w_ld > 0 && nc > 1
            cov.T[1, 1] = T_gen
            for k in 2:nc
                cov.T[1, k] = T_ld * (cov.ω[k] / w_ld)
            end
        else
            cov.T[1, 1] = T_tot * sc
        end
        cov.R .= 0.0
        if erosion
            Nf = max(float(n), 2.0)
            for k in 1:nc
                cov.Q[1, 1, k] = -cov.T[1, k] / (Nf - 1)
            end
        else
            cov.Q .= 0.0
        end
    end
    return cov
end

function _world_to_moments(w::World, stage::Symbol; loci::Symbol = :multilocus, erosion::Bool = false)
    p = w.p
    p.NoTraits == 1 || throw(ArgumentError("_world_to_moments supports one-trait Worlds; got NoTraits = $(p.NoTraits)"))
    VE = QTLSim.envVar(p)
    if stage === :Zygotes
        g = chr_genotypes(w, w.chr, w.N)
        zbar = isempty(g) ? NaN : mean(g)
        VG = length(g) > 1 ? var(g) : 0.0
        cov = _empirical_cov(p, genomes(w), VG; loci, erosion)
        m = Moments(p; zbar, VG, erosion, cov)
        m.VP = VG + VE
    elseif stage === :Adults
        g = view(w.genotype, 1:w.N)
        zbar = isempty(g) ? NaN : mean(g)
        VG = length(g) > 1 ? var(g) : 0.0
        cov = _empirical_cov(p, genomes(w), VG; loci, erosion)
        m = Moments(p; zbar, VG, erosion, cov)
        m.VP = VG + VE
    elseif stage === :Survivors
        surv = w.survivors
        g_all = view(w.genotype, 1:w.N)
        zbar = isempty(g_all) ? NaN : mean(g_all)
        VG = length(g_all) > 1 ? var(g_all) : 0.0
        g_surv = isempty(surv) ? Float64[] : w.genotype[surv]
        zs = isempty(g_surv) ? NaN : mean(g_surv)
        VGs = length(g_surv) > 1 ? var(g_surv) : 0.0
        G_all = genomes(w)
        G_surv = isempty(surv) ? zeros(Float64, p.NoQTL, p.Ploidy, 0) : G_all[:, :, surv]
        cov = _empirical_cov(p, G_surv, VGs; loci, erosion)
        m = Moments(p; zbar, VG, erosion, cov)
        m.VP = VG + VE
        m.zs = zs
        m.VGs = VGs
        m.nsurv = float(length(surv))
        m.weighted = w.weighted
        m.Wbar = w.weighted ? (w.N > 0 ? w.wsum / w.N : 0.0) : (w.N > 0 ? length(surv) / w.N : 0.0)
        m.W2bar = w.N > 0 ? mean(abs2, view(w.fitness, 1:w.N)) : 0.0
    elseif stage === :Offspring
        g = chr_genotypes(w, w.schr, w.Noff)
        zoff = isempty(g) ? NaN : mean(g)
        VGoff = length(g) > 1 ? var(g) : 0.0
        cov = _empirical_cov(p, genomes(w; offspring = true), VGoff; loci, erosion)
        m = Moments(p; zbar = zoff, VG = VGoff, erosion, cov)
        m.zoff = zoff
        m.VGoff = VGoff
        m.Noff = float(w.Noff)
    else
        throw(ArgumentError("unknown life-cycle stage :$stage"))
    end
    m.θ = w.θ
    m.ω = w.ω
    m.gen = w.gen
    m.N = float(w.N)
    m.VE = VE
    m.extinct = w.extinct
    m.θ0 = w.θ0
    m.shift = w.plastic
    m.cues = copy(w.cues)
    m.cuegen = w.cuegen
    return m
end

function _stratified_to_moments(s::Stratified, stage::Symbol; loci::Symbol = :multilocus, erosion::Bool = false)
    k = length(s.demes)
    ms = [_world_to_moments(w, stage; loci, erosion) for w in s.demes]
    if loci === :aggregate || k == 0
        for (i, m) in enumerate(ms)
            m.idx = i
        end
        return DemeMoments(ms)
    end
    c1 = ms[1].cov
    nc = length(c1.ω)
    T = zeros(Float64, k, nc)
    R = zeros(Float64, k, nc)
    Q = zeros(Float64, k, k, nc)
    α2 = zeros(Float64, k)
    for d in 1:k
        cd = ms[d].cov
        T[d, :] .= cd.T[1, :]
        R[d, :] .= cd.R[1, :]
        Q[d, d, :] .= cd.Q[1, 1, :]
        α2[d] = cd.α2[1]
    end
    shared = DemeCov(
        T, R, Q, copy(c1.ω), copy(c1.ρ), c1.origins, Dict{Any, Any}(),
        c1.ploidy, c1.drift, α2, loci === :rare_local ? zeros(Float64, k) : nothing
    )
    for (i, m) in enumerate(ms)
        m.cov = shared
        m.idx = i
    end
    return DemeMoments(ms)
end

function _kernel_to_moments_component(stage::Symbol, loci::Symbol, erosion::Bool)
    return function (st)
        st isa World && return _world_to_moments(st, stage; loci, erosion)
        st isa Stratified && return _stratified_to_moments(st, stage; loci, erosion)
        throw(ArgumentError("kernel_to_moments component at :$stage expects World or Stratified; got $(typeof(st))"))
    end
end

function kernel_to_moments_morphism(;
        loci::Symbol = :multilocus, erosion::Bool = false,
        model = OneTraitModel(), between::Bool = false
    )
    loci in (:aggregate, :multilocus, :rare_alleles, :rare_local) ||
        throw(ArgumentError("loci must be :aggregate, :multilocus, :rare_alleles or :rare_local; got :$loci"))
    drift = erosion || between
    comps = Dict{Symbol, Function}(
        s => _kernel_to_moments_component(s, loci, drift) for s in LIFECYCLE_STAGES
    )
    return ModelMorphism(
        :kernel, :moments, comps;
        name = "kernel ⇒ moments(:$loci)",
        from = ":kernel",
        to = ":moments(:$loci)",
        kind = :natural_transformation,
        statement = "sample mean, genetic variance, and empirical haplotype second moments from :kernel to :moments(:$loci)",
        condition = loci === :aggregate ? "exact on develop/record/rescale/swap; approximate on select/reproduce" :
            "exact on develop/record/rescale/swap; Gaussian/multilocus closure on select/reproduce",
        source_options = (model = model_of(model),),
        target_options = (model = model_of(model), loci = loci, erosion = drift, between = between)
    )
end

# --- moments closure projection natural transformations (:moments ⇒ :moments) -----------

const _CLOSURE_RANK = Dict(:aggregate => 1, :multilocus => 2, :rare_alleles => 3, :rare_local => 4)

function _sync_stage_var!(m_dst::Moments, m_src::Moments, stage::Symbol)
    m_src.cov === nothing && return m_dst
    v = cov_vpop(m_src, m_src.cov)
    if stage === :Zygotes
        m_dst.VG = v
    elseif stage === :Adults
        m_dst.VG = v
        m_dst.VP = v + m_dst.VE
    elseif stage === :Survivors
        m_dst.VGs = v
    elseif stage === :Offspring
        m_dst.VGoff = v
    end
    return m_dst
end

function _project_moments_state(m::Moments, stage::Symbol, to_loci::Symbol)
    if to_loci === :aggregate
        m2 = _copy_moments(m; cov = nothing)
        return _sync_stage_var!(m2, m, stage)
    end
    m2 = _copy_moments(m)
    if m2.cov !== nothing
        if to_loci === :multilocus
            m2.cov.α2 .= 0.0
            m2.cov.gain = nothing
        elseif to_loci === :rare_alleles
            m2.cov.gain = nothing
        end
    end
    return m2
end

function _project_moments_state(s::DemeMoments, stage::Symbol, to_loci::Symbol)
    isempty(s.demes) && return DemeMoments(Moments[])
    if to_loci === :aggregate
        ms2 = [_sync_stage_var!(_copy_moments(m; cov = nothing), m, stage) for m in s.demes]
        return DemeMoments(ms2)
    end
    cov = _copy_demecov(s.demes[1].cov)
    if cov !== nothing
        if to_loci === :multilocus
            cov.α2 .= 0.0
            cov.gain = nothing
        elseif to_loci === :rare_alleles
            cov.gain = nothing
        end
    end
    return DemeMoments([_copy_moments(m; cov = cov) for m in s.demes])
end

function moments_closure_morphism(from_loci::Symbol, to_loci::Symbol; model = OneTraitModel())
    haskey(_CLOSURE_RANK, from_loci) ||
        throw(ArgumentError("unknown closure :$from_loci; expected one of :aggregate, :multilocus, :rare_alleles, :rare_local"))
    haskey(_CLOSURE_RANK, to_loci) ||
        throw(ArgumentError("unknown closure :$to_loci; expected one of :aggregate, :multilocus, :rare_alleles, :rare_local"))
    _CLOSURE_RANK[from_loci] >= _CLOSURE_RANK[to_loci] ||
        throw(ArgumentError("closure projection must go from finer to coarser closure; got :$from_loci ⇒ :$to_loci"))
    comps = Dict{Symbol, Function}(
        s => (
            let st = s, tl = to_loci
                x -> _project_moments_state(x, st, tl)
            end
        ) for s in LIFECYCLE_STAGES
    )
    return ModelMorphism(
        :moments, :moments, comps;
        name = ":$from_loci ⇒ :$to_loci",
        from = ":$from_loci",
        to = ":$to_loci",
        kind = :refinement,
        statement = "closure projection from :$from_loci to :$to_loci moments semantics",
        condition = from_loci === to_loci ? "always (identity)" :
            (from_loci === :rare_local && to_loci === :rare_alleles) ? "exact when gain Λ = 0 (one deme, common optimum, or zero migration)" :
            (from_loci === :rare_alleles && to_loci === :multilocus) ? "exact as α² → 0; closure defect β²α²/(2s) on select" :
            (from_loci === :multilocus && to_loci === :aggregate) ? "exact for haploids without drift; LD closure defect on reproduce for diploids" :
            "composite closure refinement",
        source_options = (model = model_of(model), loci = from_loci),
        target_options = (model = model_of(model), loci = to_loci)
    )
end

# --- exact plasticity conjugacy natural transformation (:moments ⇒ :moments) ------------

function moments_conjugacy_morphism(p_plastic::Params, p_plain::Params)
    p_plastic.NoTraits == 1 && p_plain.NoTraits == 1 ||
        throw(ArgumentError("moments_conjugacy_morphism is for one-trait models"))
    p_plastic.CueLag == 0 && isinf(p_plastic.PlasticityCostSD) ||
        throw(ArgumentError("exact plasticity conjugacy requires CueLag = 0 and PlasticityCostSD = Inf"))
    p_plain.Plasticity == 0.0 ||
        throw(ArgumentError("target Params must have Plasticity = 0.0; got $(p_plain.Plasticity)"))
    p_plastic.MoveType === :continuous && p_plain.MoveType === :continuous ||
        throw(ArgumentError("exact plasticity conjugacy requires MoveType = :continuous on both Params"))
    φ = QTLSim.plasticity_ratio(p_plastic)
    expected_rate = (1.0 - φ) * p_plastic.MoveFitnessSD
    isapprox(p_plain.MoveFitnessSD, expected_rate; atol = 1.0e-12, rtol = 1.0e-9) ||
        throw(ArgumentError("expected plain MoveFitnessSD = (1 - φ)*k = $expected_rate; got $(p_plain.MoveFitnessSD)"))
    scale = 1.0 - φ
    map_one = function (m::Moments)
        m2 = _copy_moments(m)
        m2.p = p_plain
        m2.θ = scale * m.θ
        m2.shift = 0.0
        empty!(m2.cues)
        m2.cuegen = -1
        return m2
    end
    comps = Dict{Symbol, Function}(s => map_one for s in LIFECYCLE_STAGES)
    return ModelMorphism(
        :moments, :moments, comps;
        name = "plastic conjugacy (1 - φ = $(round(scale; sigdigits = 4)))",
        from = "OneTraitModel(), Plasticity = $(p_plastic.Plasticity)",
        to = "OneTraitModel(), Plasticity = 0",
        kind = :conjugacy,
        statement = "exact state conjugacy subtracting plastic shift φθ and rescaling θ ↦ (1 - φ)θ",
        condition = "CueLag = 0, PlasticityCostSD = Inf, MoveType = :continuous",
        lean = "Plasticity.lean: lower_conj, plastic_generation_conj",
        source_options = (model = OneTraitModel(),),
        target_options = (model = OneTraitModel(),)
    )
end

# --- deme permutation natural transformation (:moments, :kernel, :eidos) ----------------

function _permute_deme_moments(s::DemeMoments, perm::Vector{Int})
    k = length(s.demes)
    length(perm) == k || throw(ArgumentError("permutation of length $(length(perm)) for $k demes"))
    c0 = s.demes[1].cov
    cov = if c0 === nothing
        nothing
    else
        DemeCov(
            c0.T[perm, :], c0.R[perm, :], c0.Q[perm, perm, :],
            copy(c0.ω), copy(c0.ρ), c0.origins, Dict{Any, Any}(),
            c0.ploidy, c0.drift, c0.α2[perm],
            c0.gain === nothing ? nothing : c0.gain[perm]
        )
    end
    ms2 = Moments[]
    for (new_i, old_i) in enumerate(perm)
        m = _copy_moments(s.demes[old_i]; cov = cov)
        m.idx = new_i
        push!(ms2, m)
    end
    return DemeMoments(ms2)
end

function deme_permutation_morphism(perm::AbstractVector{<:Integer}; functor::Symbol = :moments)
    check_semantic_functor(functor)
    p = collect(Int, perm)
    k = length(p)
    (k >= 2 && sort(p) == collect(1:k)) ||
        throw(ArgumentError("perm must be a permutation of 1:k with k ≥ 2; got $p"))
    fn = if functor === :moments
        x -> x isa DemeMoments ? _permute_deme_moments(x, p) :
            throw(ArgumentError("deme_permutation_morphism(:moments) expects DemeMoments; got $(typeof(x))"))
    elseif functor === :kernel
        x -> x isa Stratified ? Stratified([deepcopy(x.demes[i]) for i in p]) :
            throw(ArgumentError("deme_permutation_morphism(:kernel) expects Stratified; got $(typeof(x))"))
    else
        x -> x isa EidosState ? EidosState(x.stage, x.code, x.pops[p]) :
            throw(ArgumentError("deme_permutation_morphism(:eidos) expects EidosState; got $(typeof(x))"))
    end
    comps = Dict{Symbol, Function}(s => fn for s in LIFECYCLE_STAGES)
    return ModelMorphism(
        functor, functor, comps;
        name = "deme_perm($(p))",
        from = ":$functor($k demes)",
        to = ":$functor($k demes)",
        kind = :conjugacy,
        statement = "deme relabelling by permutation $p on :$functor semantics",
        condition = "exact when deme parameters and migration matrix are invariant under $p"
    )
end

# --- Eidos renaming and :kernel ⇒ :eidos natural transformations ------------------------

function _rename_eidos_code(code::AbstractString, pop_map::Dict{String, String})
    isempty(pop_map) && return String(code)
    keys_sorted = sort(collect(keys(pop_map)); by = length, rev = true)
    escaped = [replace(k, r"([\\^$.|?*+()\[\]{}])" => s"\\\1") for k in keys_sorted]
    rx = Regex("(?<![A-Za-z0-9])(" * join(escaped, "|") * ")(?![A-Za-z0-9_])")
    return replace(String(code), rx => m -> pop_map[m])
end

function eidos_rename_morphism(pop_map::AbstractDict{<:AbstractString, <:AbstractString})
    pmap = Dict{String, String}(String(k) => String(v) for (k, v) in pairs(pop_map))
    length(unique(values(pmap))) == length(pmap) ||
        throw(ArgumentError("pop_map must be injective (bijective renaming of subpopulation identifiers)"))
    fn = function (st::EidosState)
        new_pops = String[get(pmap, p, p) for p in st.pops]
        return EidosState(st.stage, _rename_eidos_code(st.code, pmap), new_pops)
    end
    comps = Dict{Symbol, Function}(s => fn for s in LIFECYCLE_STAGES)
    return ModelMorphism(
        :eidos, :eidos, comps;
        name = "eidos_rename($(join(("$k→$v" for (k, v) in sort!(collect(pmap))), ", ")))",
        from = ":eidos",
        to = ":eidos",
        kind = :conjugacy,
        statement = "bijective subpopulation identifier renaming on :eidos code states",
        condition = "always (exact)"
    )
end

function kernel_to_eidos_morphism(; pops = nothing)
    mk(stage::Symbol) = function (st)
        ps = if pops !== nothing
            String[String(p) for p in pops]
        elseif st isa World
            ["p1"]
        elseif st isa Stratified
            ["p$i" for i in 1:length(st.demes)]
        else
            throw(ArgumentError("kernel_to_eidos_morphism expects World or Stratified; got $(typeof(st))"))
        end
        return EidosState(stage, "", ps)
    end
    comps = Dict{Symbol, Function}(s => mk(s) for s in LIFECYCLE_STAGES)
    return ModelMorphism(
        :kernel, :eidos, comps;
        name = "kernel ⇒ eidos",
        from = ":kernel",
        to = ":eidos",
        kind = :natural_transformation,
        statement = "structural stage/deme correspondence from :kernel states to :eidos states",
        condition = "stage and deme-label structure matches on every life-cycle morphism"
    )
end

# small cases, fast enough for the tests
const MORPH_P = Params(
    PopSize = 200, NoQTL = 20, Ploidy = 2, NoGenerations = 400, PhenotypeVar = 1.0, Heritability = 0.5,
    MutationScalar = 0.01, MutationRatePerGamete = 0.01, InitFitnessSD = 2.0, Sample = 10
)
const MORPH_MOVE = Params(MORPH_P; MoveFitnessSDGen = 200, MoveType = :continuous, MoveFitnessSD = 0.01)
g11(o) = [G[1, 1] for G in o.gmatrix]

function model_morphisms()
    L = lifecycle(); g = L.generation
    p, pm = MORPH_P, MORPH_MOVE
    two(q; kw...) = Params(q; NoTraits = 2, MutCorr = 0.0, SelCorr = 0.0, kw...)
    return ModelMorphism[
        ModelMorphism(
            "one trait ↪ two independent traits", "OneTraitModel()", "TraitModel(2)", :embedding,
            "a trait is trait 1 of two traits that share nothing: uncorrelated mutations (MutCorr = 0), a fitness " *
                "function without correlation (SelCorr = 0), the optimum moving along trait 1 (MoveDirection = [1, 0])",
            "the moments lowering of the multilocus model without drift (erosion = false): the second trait's selection " *
                "changes only the expected survivors N·W̄, which drift and the population size read",
            "not in Lean (the 2 × 2 recursion with diagonal matrices is two copies of the 1 × 1 one)",
            [
                Reduction(
                    "G₁₁ is the one-trait V_G at a fixed optimum", :moments, :tolerance, 1.0e-12,
                    () -> (g11(run_moments(two(p); loci = :multilocus))[2:end], run_moments(p; loci = :multilocus).geno_var[2:end])
                ),
                Reduction(
                    "G₁₁ and the mean of trait 1 under a continuous move along trait 1", :moments, :tolerance, 1.0e-12,
                    () -> (
                        let a = run_moments(two(pm; MoveDirection = [1.0, 0.0]); loci = :multilocus)
                            (g11(a)[2:end], first.(a.trait_mean)[2:end])
                        end,
                        let b = run_moments(pm; loci = :multilocus)
                            (b.geno_var[2:end], b.pheno_mean[2:end])
                        end,
                    )
                ),
                Reduction(
                    "the n-trait recursion with one trait (1 × 1 matrices) is the one-trait recursion", :moments, :tolerance, 1.0e-10,
                    () -> (
                        (x = run_trait_moments(pm; loci = :multilocus); (x.geno_var, x.pheno_mean, x.theta)),
                        (y = run_moments(pm; loci = :multilocus); (y.geno_var, y.pheno_mean, y.theta)),
                    );
                    covers = "several traits: the moments lowering, a second table for the same syntax"
                ),
            ]
        ),
        ModelMorphism(
            "n traits → trait 1 (QTSim's columns)", "TraitModel(n)", "OneTraitModel() records", :projection,
            "the records of n traits project to QTSim's columns: pheno_mean, geno_var and theta are those of trait 1",
            "always (a statistic map, not a model reduction)",
            "not in Lean (a definition of the records)",
            [
                Reduction(
                    "kernel: pheno_mean and geno_var are trait 1's mean phenotype and G₁₁", :kernel, :tolerance, 1.0e-12,
                    () -> (
                        o = simulate(two(pm; MutCorr = 0.4, SelCorr = -0.2, MoveDirection = [1.0, 1.0], NoGenerations = 300); seed = 3);
                        ((o.pheno_mean, o.geno_var), (first.(o.trait_mean), g11(o)))
                    );
                    covers = "several traits: parameters and the kernel"
                ),
                Reduction(
                    "moments: pheno_mean and geno_var are trait 1's", :moments, :bitwise, 0.0,
                    () -> (
                        o = run_moments(two(pm; MutCorr = 0.4, SelCorr = -0.2, MoveDirection = [1.0, 1.0]));
                        ((o.pheno_mean, o.geno_var), (first.(o.trait_mean), g11(o)))
                    )
                ),
            ]
        ),
        ModelMorphism(
            "k demes → one deme", "k demes (Zygotes^⊗k)", "one deme", :restriction,
            "a metapopulation whose demes are not coupled is k copies of one deme, and one deme with the statistics " *
                "among demes is one deme",
            "no migration (no migrate step, or rate 0), the same parameters in every deme; for the kernel, one deme",
            "Demes.lean: demes_iterate, tensor_iterate (demes without migration iterate independently); " *
                "Differentiation.lean for the neutral between-deme recursion",
            [
                Reduction(
                    "kernel: a metapopulation of one deme (p ⊗ demes(1)) is the World", :kernel, :bitwise, 0.0,
                    () -> (
                        a = run_composed(World(p), Xoshiro(5)); b = run_composed(p ⊗ demes(1), Xoshiro(5); cycle = g);
                        ((a.geno_var, a.pheno_mean, a.nsurv), (b.geno_var, b.pheno_mean, b.nsurv))
                    )
                ),
                Reduction(
                    "moments: three demes without a migrate step are three copies of one deme (erosion)", :moments, :bitwise, 0.0,
                    () -> (
                        a = run_moments(p; erosion = true); b = run_moments(p; cycle = g ⊗ g ⊗ g, erosion = true);
                        (b.geno_var[b.deme .== 2], a.geno_var)
                    )
                ),
                Reduction(
                    "moments: migrate at rate 0 is the identity (erosion; :auto is :rare_local for 3 demes, :rare_alleles for 1)",
                    :moments, :bitwise, 0.0,
                    () -> (
                        a = run_moments(p; erosion = true);
                        b = run_moments(p; cycle = g ⊗ g ⊗ g ⋅ L.migrate(3), migration_rate = 0.0, erosion = true);
                        (b.geno_var[b.deme .== 3], a.geno_var)
                    )
                ),
                Reduction(
                    "moments: between = true for one deme is erosion = true", :moments, :bitwise, 0.0,
                    () -> (run_moments(p; between = true).geno_var, run_moments(p; erosion = true).geno_var);
                    covers = "the moments of several demes with drift among them (between = true)"
                ),
            ]
        ),
        ModelMorphism(
            "plastic at rate k → plain at rate (1 − φ)k", "OneTraitModel(), Plasticity = b, OptimumSlope = B",
            "OneTraitModel() without plasticity", :conjugacy,
            "with φ = b/B, a population expressing (b/B)·θ of its phenotype, under a continuous move of k per generation, " *
                "is a population without plasticity under a move of (1 − φ)k; the map of states subtracts φθ from every " *
                "expressed phenotype, so genotypes, survivors, population sizes and the lag θ − z̄ are the same",
            "CueLag = 0, no cost (PlasticityCostSD = Inf), MoveType = :continuous",
            "Plasticity.lean: lower_conj, plastic_generation_conj, plastic_run_conj, plastic_statistic_law",
            [
                Reduction(
                    "kernel, the same seed: survivors and V_G", :kernel, :bitwise, 0.0,
                    () -> (
                        a = simulate(
                            Params(
                                p; MoveFitnessSDGen = 100, MoveType = :continuous, MoveFitnessSD = 0.04,
                                Plasticity = 1.5, OptimumSlope = 2.0
                            ); seed = 6
                        );
                        b = simulate(Params(p; MoveFitnessSDGen = 100, MoveType = :continuous, MoveFitnessSD = 0.01); seed = 6);
                        ((a.nsurv, a.geno_var), (b.nsurv, b.geno_var))
                    );
                    covers = "phenotypic plasticity: a reaction norm of fixed slope"
                ),
                Reduction(
                    "kernel, the same seed: mean fitness and the lag", :kernel, :tolerance, 1.0e-10,
                    () -> (
                        a = simulate(
                            Params(
                                p; MoveFitnessSDGen = 100, MoveType = :continuous, MoveFitnessSD = 0.04,
                                Plasticity = 1.5, OptimumSlope = 2.0
                            ); seed = 6
                        );
                        b = simulate(Params(p; MoveFitnessSDGen = 100, MoveType = :continuous, MoveFitnessSD = 0.01); seed = 6);
                        ((a.mean_fitness, a.theta .- a.pheno_mean), (b.mean_fitness, b.theta .- b.pheno_mean))
                    )
                ),
                Reduction(
                    "moments: V_G, survivors and the lag", :moments, :tolerance, 1.0e-12,
                    () -> (
                        a = run_moments(
                            Params(
                                p; MoveFitnessSDGen = 100, MoveType = :continuous, MoveFitnessSD = 0.04,
                                Plasticity = 1.5, OptimumSlope = 2.0
                            )
                        );
                        b = run_moments(Params(p; MoveFitnessSDGen = 100, MoveType = :continuous, MoveFitnessSD = 0.01));
                        ((a.geno_var, a.nsurv, a.theta .- a.pheno_mean), (b.geno_var, b.nsurv, b.theta .- b.pheno_mean))
                    )
                ),
            ]
        ),
    ]
end

function closure_order()
    L = lifecycle(); g = L.generation
    p = Params(
        Ploidy = 2, NoQTL = 20, PhenotypeVar = 2.0, Heritability = 0.5, MutationScalar = 1.0e-3,
        MutationRatePerGamete = 2.0e-4, PopSize = 100, NoGenerations = 600, Sample = 10, InitFitnessSD = 5.0
    )
    p2 = Params(p; NoTraits = 2, MutCorr = 0.3, SelCorr = 0.2)
    cyc(θs) = foldl(⊗, [withparams(g, p; θ = t) for t in θs]) ⋅ L.migrate(length(θs))
    within(l, θs, rate) = run_moments(p; cycle = cyc(θs), migration_rate = rate, between = true, loci = l).metapop.within
    sp = Params(
        PopSize = 1000, Ploidy = 2, NoQTL = 100, PhenotypeVar = 0.022, Heritability = 0.32, MutationScalar = 0.004,
        MutationRatePerGamete = 1.0e-4, RecombPoissonMean = 3.0, InitFitnessSD = 5.0
    )
    rl_ra = moments_closure_morphism(:rare_local, :rare_alleles)
    ra_ml = moments_closure_morphism(:rare_alleles, :multilocus)
    ml_ag = moments_closure_morphism(:multilocus, :aggregate)
    return ModelMorphism[
        ModelMorphism(
            ":rare_local → :rare_alleles", ":rare_local", ":rare_alleles", :refinement,
            "the closure with locally favoured alleles uses [s⁻¹ − 2Λ]₊ for s⁻¹; Λ = 0 reduces it to the rare-alleles closure",
            "one deme, demes that lag alike (a common optimum), or no migration (Λ = 0)",
            "LocalAdaptation.lean: local_fixed_point_zero, gain_const, gain_zero_weights",
            [
                Reduction(
                    "one deme (erosion)", :moments, :tolerance, 1.0e-12,
                    () -> (
                        run_moments(p; erosion = true, loci = :rare_local).geno_var,
                        run_moments(p; erosion = true, loci = :rare_alleles).geno_var,
                    );
                    covers = "rare alleles with locally favoured alleles"
                ),
                Reduction(
                    "one deme, two traits (erosion)", :moments, :tolerance, 1.0e-12,
                    () -> (
                        run_moments(p2; erosion = true, loci = :rare_local).gmatrix,
                        run_moments(p2; erosion = true, loci = :rare_alleles).gmatrix,
                    )
                ),
                Reduction(
                    "four demes, a common optimum, migration 0.01", :moments, :tolerance, 1.0e-12,
                    () -> (within(:rare_local, zeros(4), 0.01), within(:rare_alleles, zeros(4), 0.01))
                ),
                Reduction(
                    "four demes, local optima, no migration", :moments, :tolerance, 1.0e-12,
                    () -> (within(:rare_local, [2.0, 1, -1, -2], 0.0), within(:rare_alleles, [2.0, 1, -1, -2], 0.0))
                ),
            ];
            source_functor = :moments, target_functor = :moments, components = rl_ra.components,
            source_options = rl_ra.source_options, target_options = rl_ra.target_options
        ),
        ModelMorphism(
            ":rare_alleles → :multilocus", ":rare_alleles", ":multilocus", :refinement,
            "the rare-alleles closure adds the loss β²α²/(2s) of the genic variance; α² → 0 (many small mutations) removes it",
            "a limit: α² = V_m/(Ploidy·L·μ) → 0 as μ → ∞; at μ = 1 per locus the equilibria differ by less than 0.1%",
            "RareAlleles.lean: rare_gaussian_limit (a filter limit); rareFixedPoint_le_gauss, houseOfGauss_le_gaussian",
            [
                Reduction(
                    "equilibrium V_G at μ = 1 (no drift and with drift)", :theory, :tolerance, 1.0e-3,
                    () -> (
                        q = Params(MORPH_P; MutationRatePerGamete = 1.0, PopSize = 1000);
                        (
                            (rare_alleles_vg(q), rare_alleles_vg(q; drift = true)),
                            (gaussian_vg_loci(q), gaussian_vg_loci(q; drift = true)),
                        )
                    )
                ),
            ];
            source_functor = :moments, target_functor = :moments, components = ra_ml.components,
            source_options = ra_ml.source_options, target_options = ra_ml.target_options
        ),
        ModelMorphism(
            ":multilocus → :aggregate", ":multilocus", ":aggregate", :refinement,
            "the multilocus model's haplotype moments carry LD that recombination breaks up; a haploid genome is inherited " *
                "whole (clones), so all of selection's reduction is inherited, as the aggregate recursion assumes",
            "haploid (any number of loci), without drift (the two models put drift in differently)",
            "Theory.lean (the aggregate fixed point gaussian_fixed_point); Multilocus.lean (multilocus_fixed_point_iff); " *
                "the haploid reduction itself is not in Lean",
            [
                Reduction(
                    "haploid, one locus", :moments, :tolerance, 1.0e-12,
                    () -> (
                        q = Params(MORPH_P; Ploidy = 1, NoQTL = 1);
                        (run_moments(q; loci = :multilocus).geno_var[2:end], run_moments(q; loci = :aggregate).geno_var[2:end])
                    )
                ),
                Reduction(
                    "haploid clones, ten loci", :moments, :tolerance, 1.0e-12,
                    () -> (
                        q = Params(MORPH_P; Ploidy = 1, NoQTL = 10);
                        (run_moments(q; loci = :multilocus).geno_var[2:end], run_moments(q; loci = :aggregate).geno_var[2:end])
                    )
                ),
            ];
            source_functor = :moments, target_functor = :moments, components = ml_ag.components,
            source_options = ml_ag.source_options, target_options = ml_ag.target_options
        ),
        ModelMorphism(
            ":spectrum → :rare_alleles", ":spectrum", ":rare_alleles", :refinement,
            "at a fixed optimum the spectrum's stationary V_G is close to the rare-alleles closure in linkage equilibrium " *
                "(house_of_gauss_vg), and neutral it holds 2N·V_m",
            "approximate: rare mutations (4Nμ ≲ 1 per locus), a fixed optimum, one deme",
            "not in Lean (the spectrum's diffusion is not formalised)",
            [
                Reduction(
                    "stationary V_G within 5% of house_of_gauss_vg", :theory, :tolerance, 0.05,
                    () -> (e = spectrum_equilibrium(sp); (e.VG, house_of_gauss_vg(sp; nsurv = e.nparents)));
                    covers = "allele-frequency spectrum (loci = :spectrum)"
                ),
                Reduction(
                    "neutral: 2N·V_m within 1%", :theory, :tolerance, 0.01,
                    () -> (spectrum_equilibrium(Params(sp; Drift = true)).VG, 2 * 1000 * muteVar(sp))
                ),
            ]
        ),
    ]
end
