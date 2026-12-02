# The naturality harness (roadmap C2; the data types and the comparisons are in
# src/naturality.jl): the runners of the backends of a square, `check_naturality`, and the
# per-step squares of one generation, `naturality_steps`.

using QTLSim: NaturalityCase, NaturalityResult, Statistic, statvalue, compare_stat, check_case, STOCHASTIC_BACKENDS
import QTLSim: check_naturality, naturality_steps

# --- runners: the output of one run of a backend ----------------------------------------

case_params(c::NaturalityCase) =
    c.horizon === nothing ? c.params :
    c.params isa Params ? Params(c.params; NoGenerations = c.horizon) : [Params(q; NoGenerations = c.horizon) for q in c.params]
case_ndemes(c::NaturalityCase) = c.params isa Params ? (c.cycle === nothing ? 1 : nfactors(dom(c.cycle))) : length(c.params)
case_cycle(c::NaturalityCase) = c.cycle === nothing ? lifecycle().generation : c.cycle
option(c::NaturalityCase, k, default = (;)) = get(c.options, k, default)

# The kernel: QTSim's columns (`records`) plus each deme's mean genotype at the census
# (`geno_mean`, which the variance among deme means needs) and a `deme` column, recorded
# by the image of `record`.
function run_backend(::Val{:kernel}, c::NaturalityCase, seed)
    p, k, cyc = case_params(c), case_ndemes(c), case_cycle(c)
    rate = option(c, :migration_rate, 0.0)
    p1 = p isa Params ? p : first(p)
    gm = Float64[]
    obs(rec) = operator(
        :record, function (w, rng)
            if w.gen % w.p.Sample == 0
                record!(rec, w)
                push!(gm, mean(view(w.genotype, 1:w.N)))
            end
            return w
        end
    )
    if k == 1
        w = World(p isa Params ? p : only(p))
        rec = records(; traits = p1.NoTraits)
        o = run_composed(w, Xoshiro(seed); cycle = cyc, images = Dict(:record => obs(rec)), record = false, option(c, :kernel)...)
        return (; extinct = o.extinct, extinct_gen = o.extinct_gen, rec..., deme = fill(1, length(rec.gen)), geno_mean = gm)
    end
    s = (p isa Params ? p : collect(Params, p)) ⊗ demes(k)
    rec = records(; demes = s.demes, traits = p1.NoTraits)
    o = run_composed(
        s, Xoshiro(seed); cycle = cyc, images = Dict(:record => obs(rec)), migration_rate = rate,
        record = false, option(c, :kernel)...
    )
    cols = NamedTuple(n => getproperty(rec, n) for n in keys(rec) if n !== :demeof)
    return (; extinct = o.extinct, extinct_gen = o.extinct_gen, cols..., geno_mean = gm)
end

function run_backend(::Val{:moments}, c::NaturalityCase, seed)
    p, cyc = case_params(c), case_cycle(c)
    kw = option(c, :moments)
    rate = case_ndemes(c) > 1 ? (migration_rate = option(c, :migration_rate, 0.0),) : (;)
    return p isa Params ? run_moments(p; cycle = cyc, rate..., kw...) : run_moments(collect(Params, p); cycle = cyc, rate..., kw...)
end

run_backend(::Val{:theory}, c::NaturalityCase, seed) = option(c, :theory, nothing)(c)

"The SLiM executable for the harness: `ENV[\"SLIM\"]`, `slim/build/slim` beside the package, or `slim` on the path."
function harness_slim()
    for path in (
            get(ENV, "SLIM", ""), joinpath(dirname(dirname(pathof(QTLSim))), "..", "slim", "build", "slim"),
            something(Sys.which("slim"), ""),
        )
        isfile(path) && return path
    end
    return nothing
end

const SLIM_COLUMNS = Dict(
    "gen" => :gen, "phenoMean" => :pheno_mean, "genoVar" => :geno_var, "nSurv" => :nsurv,
    "theta" => :theta, "omega" => :omega, "deme" => :deme, "popsize" => :popsize
)

# SLiM's table: QTSim's columns, as the generated model prints them (eidos.jl's `record`)
function run_backend(::Val{:slim}, c::NaturalityCase, seed; script)
    slim = get(option(c, :slim), :slim, harness_slim())
    slim === nothing && throw(ArgumentError("SLiM not found: set ENV[\"SLIM\"] or options.slim.slim"))
    out = read(`$slim -s $seed $script`, String)
    lines = split(out, '\n')
    h = findfirst(l -> startswith(l, "gen\t"), lines)
    h === nothing && error("no table in SLiM's output:\n", first(out, 2000))
    names = [get(SLIM_COLUMNS, n, Symbol(n)) for n in split(lines[h], '\t')]
    rows = [split(l, '\t') for l in lines[(h + 1):end] if occursin(r"^\d+\t", l)]
    # the last column, the population size, is printed only under density regulation
    cols = Dict{Symbol, Vector}()
    for (j, n) in enumerate(names)
        cols[n] = [n in (:gen, :nsurv, :deme, :popsize) ? parse(Int, r[j]) : parse(Float64, r[j]) for r in rows if length(r) >= j]
    end
    return (; (n => cols[n] for n in names)..., extinct = occursin("Pop all died.", out))
end

"""
The QTSim executable for the harness: `ENV["QTSIM"]`, the build of the bundled source
(`reference/QTSim/build/QTSim`), or the binary in the paper's code beside the package
(`../Repository/Code/QTSim/src/QTSim`), as validate/qtsim.jl's `find_qtsim`; `nothing` if
none is found.
"""
function harness_qtsim()
    pkg = dirname(dirname(pathof(QTLSim)))
    for path in (
            get(ENV, "QTSIM", ""), joinpath(pkg, "reference", "QTSim", "build", "QTSim"),
            joinpath(pkg, "..", "Repository", "Code", "QTSim", "src", "QTSim"),
        )
        isfile(path) && return path
    end
    return nothing
end

# The :qtsim backend runs the C reference on QTSim's own model only: one deme, QTSim's
# generation, and none of the Julia-only parameters (QTSim would silently run another model).
function check_qtsim_case(c::NaturalityCase)
    case_ndemes(c) == 1 || throw(ArgumentError("the :qtsim backend runs one deme; this case has $(case_ndemes(c))"))
    c.cycle === nothing || c.cycle == lifecycle().generation ||
        throw(
        ArgumentError(
            "the :qtsim backend runs QTSim's generation only (cycle = nothing or lifecycle().generation); " *
                "QTSim cannot run another life cycle or steps with their own parameters"
        )
    )
    p = case_params(c)
    p = p isa Params ? p : only(p)
    bad = String[]
    p.NoTraits == 1 || push!(bad, "NoTraits = $(p.NoTraits)")
    p.ReactionNorm && push!(bad, "ReactionNorm = true")
    p.Plasticity == 0 || push!(bad, "Plasticity = $(p.Plasticity)")
    isinf(p.PlasticityCostSD) || push!(bad, "PlasticityCostSD = $(p.PlasticityCostSD)")
    p.MoveType in (:phenotype, :fitness, :continuous) || push!(bad, "MoveType = :$(p.MoveType)")
    p.CrossoverModel === :qtsim || push!(bad, "CrossoverModel = :$(p.CrossoverModel)")
    p.Drift && push!(bad, "Drift = true")
    p.Demography === :fixed || push!(bad, "Demography = :$(p.Demography)")
    p.Selection === :viability || push!(bad, "Selection = :$(p.Selection)")
    isempty(bad) || throw(
        ArgumentError(
            "QTSim cannot express the Julia-only setting(s) " * join(bad, ", ") *
                "; the :qtsim backend runs QTSim's model only"
        )
    )
    exe = get(option(c, :qtsim), :qtsim, harness_qtsim())
    exe === nothing && throw(
        ArgumentError(
            "QTSim not found: set ENV[\"QTSIM\"] or options.qtsim.qtsim, or build it with " *
                "`make -C reference/QTSim`"
        )
    )
    return exe
end

"""
    parse_qtsim(out::AbstractString, p::Params)

QTSim's printed table (`Output`: generation, mean phenotype, mean/SD, genetic variance,
survivors, optimum, width, …) as the kernel's columns `gen`, `pheno_mean`, `geno_var`,
`nsurv`, `theta`, `omega` and `popsize` (QTSim's size is fixed), with `extinct` true if
it printed `Pop all died.` QTSim prints with six decimals (`%f`) and does not print the
generation in which the population died.
"""
function parse_qtsim(out::AbstractString, p::Params)
    lines = split(out, '\n')
    h = findfirst(l -> startswith(l, "Generation\t"), lines)
    h === nothing && error("no table in QTSim's output:\n", first(out, 2000))
    rows = [split(l, '\t') for l in lines[(h + 1):end] if occursin(r"^\d+\t", l)]
    col(j, T) = T[parse(T, r[j]) for r in rows]
    return (
        gen = col(1, Int), pheno_mean = col(2, Float64), geno_var = col(4, Float64), nsurv = col(5, Int),
        theta = col(6, Float64), omega = col(7, Float64), popsize = fill(p.PopSize, length(rows)),
        extinct = any(l -> startswith(l, "Pop all died."), lines),
    )
end

# one run of QTSim: an options file written by `write_qtsim_options` with the replicate's seed
function run_backend(::Val{:qtsim}, c::NaturalityCase, seed; exe)
    p = case_params(c)
    p = p isa Params ? p : only(p)
    opts = tempname() * ".txt"
    write_qtsim_options(opts, p; seed)
    out = try
        read(`$exe $opts`, String)
    finally
        rm(opts; force = true)
    end
    return parse_qtsim(out, p)
end

function slim_file(c::NaturalityCase)
    p, cyc = case_params(c), case_cycle(c)
    path = tempname() * ".slim"
    write(path, slim_script(cyc, p isa Params ? p : collect(Params, p); migration_rate = option(c, :migration_rate, 0.0)))
    return path
end

# the outputs of `backend` for the case: one per replicate, or one for a deterministic backend
function backend_outputs(backend::Symbol, c::NaturalityCase, seed, ntasks)
    backend in STOCHASTIC_BACKENDS || return Any[run_backend(Val(backend), c, seed)]
    script = backend === :slim ? slim_file(c) : nothing
    exe = backend === :qtsim ? check_qtsim_case(c) : nothing
    outs = Vector{Any}(undef, c.replicates)
    next = Threads.Atomic{Int}(1)
    work() = while true
        r = Threads.atomic_add!(next, 1)
        r > c.replicates && break
        outs[r] = backend === :slim ? run_backend(Val(:slim), c, seed + r; script) :
            backend === :qtsim ? run_backend(Val(:qtsim), c, seed + r; exe) : run_backend(Val(backend), c, seed + r)
    end
    tasks = [Threads.@spawn work() for _ in 1:max(1, min(ntasks, c.replicates))]
    foreach(wait, tasks)
    script === nothing || rm(script; force = true)
    return outs
end

function check_naturality(c::NaturalityCase; seed::Integer = c.seed, ntasks::Integer = Threads.nthreads(), verbose::Bool = false)
    check_case(c)
    :qtsim in (c.from, c.to) && check_qtsim_case(c)       # before anything runs
    t0 = time()
    fouts = backend_outputs(c.from, c, seed, ntasks)
    touts = backend_outputs(c.to, c, seed + 1_000_000, ntasks)
    rows = NamedTuple[compare_stat(c.criterion, s, tol, c.from, c.to, fouts, touts) for (s, tol) in c.statistics]
    ok = all(r -> r.pass, rows)
    r = NaturalityResult(c, rows, ok, ok == (c.expected === :pass), Dict{Symbol, Any}(c.from => fouts, c.to => touts), time() - t0)
    verbose && show(stdout, MIME"text/plain"(), r)
    return r
end

function check_naturality(
        cycle, p; from::Symbol = :kernel, to::Symbol = :moments, statistic, tolerance,
        criterion::Symbol = :band, replicates::Integer = 20, generations = nothing, seed::Integer = 1,
        options::NamedTuple = (;), name::AbstractString = "", expected::Symbol = :pass, kw...
    )
    stats = statistic isa Statistic ? [statistic => Float64(tolerance)] :
        [s => Float64(t) for (s, t) in zip(statistic, tolerance isa Real ? fill(tolerance, length(statistic)) : tolerance)]
    c = NaturalityCase(;
        name = isempty(name) ? "$(from) → $(to)" : String(name), cycle, params = p, from, to, criterion,
        statistics = stats, replicates, horizon = generations, options, expected, seed
    )
    return check_naturality(c; kw...)
end

# --- the square of each step of one generation ------------------------------------------

"The generators of a composite, in the order they apply (`f ⋅ g`: f first)."
stepsequence(f) = head(f) === :compose ? reduce(vcat, (stepsequence(a) for a in args(f))) : Any[f]

# the genotypes of the first `n` individuals of the chromosomes `chr` (block ids) of `w`
function chr_genotypes(w::World, chr, n)
    sums = w.pool.sums
    m = size(chr, 1) * size(chr, 2)
    return [sum(sums[chr[t]] for t in (m * (i - 1) + 1):(m * i)) for i in 1:n]
end

# the kernel's observables at the codomain `stage` of a step: the individuals there and their genotypes
function kernel_observables(w::World, stage::Symbol)
    g = stage === :Zygotes ? chr_genotypes(w, w.chr, w.N) :
        stage === :Adults ? w.genotype[1:w.N] :
        stage === :Survivors ? w.genotype[w.survivors] :
        chr_genotypes(w, w.schr, w.Noff)            # Offspring
    return (mean = isempty(g) ? NaN : mean(g), VG = length(g) > 1 ? var(g) : NaN, N = float(length(g)))
end

# the moments' observables at `stage` (Moments, one deme)
function moment_observables(m::Moments, stage::Symbol)
    vc() = cov_vpop(m, m.cov)
    return stage in (:Zygotes, :Adults) ? (mean = m.zbar, VG = m.VG, N = m.N) :
        stage === :Survivors ? (mean = m.zs, VG = m.cov === nothing ? m.VGs : vc(), N = m.nsurv) :
        (mean = m.zoff, VG = m.cov === nothing ? m.VGoff : vc(), N = m.Noff)
end

# shuffle each locus's alleles among all chromosomes: no LD, Hardy–Weinberg proportions
function linkage_equilibrium!(w::World, rng)
    G = genomes(w)
    L, P, N = size(G)
    for l in 1:L
        v = vec(G[l, :, :])
        G[l, :, :] = reshape(v[randperm(rng, length(v))], P, N)
    end
    setgenomes!(w, G)
    return w
end

function naturality_steps(
        p::Params; cycle = lifecycle().generation, loci::Symbol = :multilocus, erosion::Bool = false,
        replicates::Integer = 200, world = nothing, burnin::Integer = 1000, linkage_equilibrium::Bool = true,
        tolerance::Real = 0.05, seed::Integer = 1
    )
    p.NoTraits == 1 || throw(ArgumentError("naturality_steps is for one trait; NoTraits = $(p.NoTraits)"))
    dom(cycle) == LifeCycle[:Zygotes] && codom(cycle) == LifeCycle[:Zygotes] ||
        throw(ArgumentError("naturality_steps checks a generation of one deme, Zygotes → Zygotes"))
    loci in (:aggregate, :multilocus, :rare_alleles) ||
        throw(ArgumentError("naturality_steps builds the moments from a mean and a variance: loci is :aggregate, :multilocus or :rare_alleles"))
    rng = Xoshiro(seed)
    w0 = world === nothing ? (w = World(Params(p; NoGenerations = burnin)); run!(w, rng; record = false); w) : deepcopy(world)
    w0.extinct && throw(ArgumentError("the starting population died"))
    linkage_equilibrium && linkage_equilibrium!(w0, rng)
    # σ(w0): the moments state with the population's mean genotype and genetic variance
    z0 = chr_genotypes(w0, w0.chr, w0.N)
    loci2, α2 = resolve_loci([p], cycle, loci)
    cov = loci2 === :aggregate ? nothing : DemeCov(p, [float(w0.N)], [var(z0)]; α2, drift = erosion)
    m = Moments(p; zbar = mean(z0), VG = var(z0), erosion, cov)
    m.θ, m.ω, m.gen, m.N = w0.θ, w0.ω, w0.gen, w0.N
    model = model_of(p)
    ws = [deepcopy(w0) for _ in 1:replicates]
    rngs = [Xoshiro(seed + r) for r in 1:replicates]
    rows = NamedTuple[]
    for g in stepsequence(cycle)
        kop = lower(g, :kernel; model)
        mop = lower(g, :moments; model)
        stage = Symbol(head(codom(g)) === :generator ? first(args(codom(g))) : codom(g))
        for (w, r) in zip(ws, rngs)
            w.extinct || kop(w, r)
        end
        m.extinct || mop(m, nothing)
        ko = [kernel_observables(w, stage) for w in ws if !w.extinct]
        mo = moment_observables(m, stage)
        for obs in (:mean, :VG, :N)
            x = [getproperty(o, obs) for o in ko]
            k, se = mean(x), std(x) / sqrt(length(x))
            pred = getproperty(mo, obs)
            scale = obs === :mean ? sqrt(max(mo.VG, 0.0)) : abs(pred)
            measure = (k - pred) / scale
            push!(
                rows, (
                    step = stepname(g), stage, observable = obs, kernel = k, se, moments = pred, measure,
                    pass = isfinite(k - pred) && !(abs(k - pred) - 1.96se > tolerance * scale),
                )
            )
        end
    end
    return rows
end


# =======================================================================================
# Step-level naturality squares for ModelMorphism natural transformations (Phase D.2)
# =======================================================================================

function _stage_symbol(ob)
    ns = obnames(ob)
    isempty(ns) && return :munit
    return length(ns) == 1 ? ns[1] : Symbol(join(ns, "⊗"))
end

function _stage_list(stage::Symbol, k::Int)
    ps = Symbol.(split(String(stage), '⊗'))
    return length(ps) == k ? ps : fill(ps[1], k)
end

function _step_label(g)
    h = head(g)
    h === :generator && return stepname(g)
    h === :otimes && return Symbol(join((string(_step_label(a)) for a in args(g)), "⊗"))
    h === :braid && return :braid
    h === :id && return :id
    return Symbol(string(h))
end

function _infer_model(m::ModelMorphism, init_state, model)
    model !== nothing && return model_of(model)
    haskey(m.source_options, :model) && return model_of(m.source_options.model)
    haskey(m.target_options, :model) && return model_of(m.target_options.model)
    init_state isa World && return model_of(init_state.p)
    init_state isa Stratified && return model_of(first(init_state.demes).p)
    init_state isa Moments && return model_of(init_state.p)
    init_state isa DemeMoments && return model_of(first(init_state.demes).p)
    init_state isa TraitMoments && return model_of(init_state.p)
    init_state isa TraitDemeMoments && return model_of(first(init_state.demes).p)
    init_state isa Params && return model_of(init_state)
    return OneTraitModel()
end

function _init_state_for_functor(functor::Symbol, init_state, m::ModelMorphism, pipeline, seed::Integer)
    if init_state isa Params
        p = init_state
        k = nfactors(dom(pipeline))
        if functor === :kernel
            rng = Xoshiro(seed)
            if k <= 1
                w = World(p); init_env!(w, rng); return w
            else
                s = p ⊗ demes(k); foreach(w -> init_env!(w, rng), s.demes); return s
            end
        elseif functor === :moments
            loci = get(m.source_options, :loci, :multilocus)
            erosion = get(m.source_options, :erosion, false)
            VG0 = max(QTLSim.geneticVar(p), 0.0)
            if k <= 1
                loci2, α2 = resolve_loci([p], pipeline, loci)
                cov = loci2 === :aggregate ? nothing :
                    DemeCov(p, [float(p.PopSize)], [VG0]; α2, drift = erosion, localal = loci2 === :rare_local)
                return Moments(p; VG = VG0, erosion, cov)
            else
                ps = fill(p, k)
                loci2, α2 = resolve_loci(ps, pipeline, loci)
                cov = loci2 === :aggregate ? nothing :
                    DemeCov(p, [float(p.PopSize) for _ in 1:k], fill(VG0, k); α2, drift = erosion, localal = loci2 === :rare_local)
                return DemeMoments([Moments(p; VG = VG0, erosion, cov, idx = i) for i in 1:k])
            end
        elseif functor === :eidos
            return EidosState(_stage_symbol(dom(pipeline)), "", ["p$i" for i in 1:max(k, 1)])
        end
    elseif functor === :eidos && init_state isa AbstractString
        k = max(nfactors(dom(pipeline)), 1)
        return EidosState(_stage_symbol(dom(pipeline)), String(init_state), ["p$i" for i in 1:k])
    end
    return _copy_state(init_state)
end

function _apply_semantic_step(functor::Symbol, op, state, codom_stage::Symbol, rng)
    if functor === :kernel
        st = _copy_state(state)
        if op isa Operator
            isextinct(st) || op(st, rng)
            return st
        elseif op isa DemeOp
            k = op.n
            d = collect(1:k)
            op.act(st, d, rng)
            return op.perm == d ? st : Stratified([st.demes[i] for i in op.perm])
        end
        throw(ArgumentError("unexpected :kernel lowered operator type $(typeof(op))"))
    elseif functor === :moments
        st = _copy_state(state)
        if op isa Operator
            isextinct(st) || op(st, nothing)
            return st
        elseif op isa DemeOp
            k = op.n
            d = collect(1:k)
            op.act(st, d, nothing)
            return op.perm == d ? st : _permute_deme_moments(st, op.perm)
        end
        throw(ArgumentError("unexpected :moments lowered operator type $(typeof(op))"))
    elseif functor === :eidos
        st = state isa EidosState ? state : EidosState(:Zygotes, String(state), ["p1"])
        if op isa EidosCode
            pop = isempty(st.pops) ? "p1" : st.pops[1]
            chunk = replace(op.code, "@POP@" => pop)
            return EidosState(codom_stage, st.code * chunk, copy(st.pops))
        elseif op isa EidosMeta
            chunk = op.emit(st.pops)
            new_pops = op.perm == collect(1:op.n) ? copy(st.pops) : st.pops[op.perm]
            return EidosState(codom_stage, st.code * chunk, new_pops)
        end
        throw(ArgumentError("unexpected :eidos lowered operator type $(typeof(op))"))
    end
    throw(ArgumentError("unknown semantic functor :$functor"))
end

function _trait_moment_observables(m::TraitMoments, stage::Symbol)
    if stage in (:Zygotes, :Adults)
        return (mean = copy(m.zbar), G = copy(m.G), N = m.N)
    elseif stage === :Survivors
        G = m.cov === nothing ? m.Gs : _vpop(m.cov, m.idx, m.N)
        return (mean = copy(m.zs), G = copy(G), N = m.nsurv)
    else
        G = m.cov === nothing ? m.Goff : _vpop(m.cov, m.idx, m.N)
        return (mean = copy(m.zoff), G = copy(G), N = m.Noff)
    end
end

function _state_obs_vector(x::Moments, stage::Symbol)
    o = moment_observables(x, _stage_list(stage, 1)[1])
    return Float64[o.mean, o.VG, o.N]
end
function _state_obs_vector(x::DemeMoments, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    v = Float64[]
    for (m, st) in zip(x.demes, sts)
        o = moment_observables(m, st)
        push!(v, o.mean, o.VG, o.N)
    end
    return v
end
function _state_obs_vector(x::TraitMoments, stage::Symbol)
    o = _trait_moment_observables(x, _stage_list(stage, 1)[1])
    return vcat(o.mean, vec(o.G), [o.N])
end
function _state_obs_vector(x::TraitDemeMoments, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    return reduce(vcat, (_state_obs_vector(m, st) for (m, st) in zip(x.demes, sts)); init = Float64[])
end
function _state_obs_vector(x::World, stage::Symbol)
    o = kernel_observables(x, _stage_list(stage, 1)[1])
    return Float64[o.mean, o.VG, o.N]
end
function _state_obs_vector(x::Stratified, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    v = Float64[]
    for (w, st) in zip(x.demes, sts)
        o = kernel_observables(w, st)
        push!(v, o.mean, o.VG, o.N)
    end
    return v
end
_state_obs_vector(x::Real, ::Symbol) = Float64[Float64(x)]
_state_obs_vector(x::AbstractArray{<:Real}, ::Symbol) = Float64[Float64(v) for v in vec(x)]
_state_obs_vector(x::Tuple, s::Symbol) = reduce(vcat, (_state_obs_vector(y, s) for y in x); init = Float64[])
_state_obs_vector(x::NamedTuple, s::Symbol) = reduce(vcat, (_state_obs_vector(y, s) for y in values(x)); init = Float64[])

function _obs_scales(x::Moments, stage::Symbol)
    o = moment_observables(x, _stage_list(stage, 1)[1])
    return Float64[max(sqrt(max(o.VG, 0.0)), 1.0e-12), max(abs(o.VG), 1.0e-12), max(abs(o.N), 1.0e-12)]
end
function _obs_scales(x::DemeMoments, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    return reduce(vcat, (_obs_scales(m, st) for (m, st) in zip(x.demes, sts)); init = Float64[])
end
function _obs_scales(x::World, stage::Symbol)
    o = kernel_observables(x, _stage_list(stage, 1)[1])
    return Float64[max(sqrt(max(o.VG, 0.0)), 1.0e-12), max(abs(o.VG), 1.0e-12), max(abs(o.N), 1.0e-12)]
end
function _obs_scales(x::Stratified, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    return reduce(vcat, (_obs_scales(w, st) for (w, st) in zip(x.demes, sts)); init = Float64[])
end
function _obs_scales(x, stage::Symbol)
    v = _state_obs_vector(x, stage)
    return Float64[max(abs(y), 1.0e-12) for y in v]
end

function _obs_summary(x::Moments, stage::Symbol)
    return moment_observables(x, _stage_list(stage, 1)[1])
end
function _obs_summary(x::DemeMoments, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    return [moment_observables(m, st) for (m, st) in zip(x.demes, sts)]
end
function _obs_summary(x::World, stage::Symbol)
    return kernel_observables(x, _stage_list(stage, 1)[1])
end
function _obs_summary(x::Stratified, stage::Symbol)
    sts = _stage_list(stage, length(x.demes))
    return [kernel_observables(w, st) for (w, st) in zip(x.demes, sts)]
end
_obs_summary(x, ::Symbol) = x

function _state_defect(lhs, rhs, stage::Symbol, state_distance)
    if state_distance !== nothing
        d = Float64(state_distance(lhs, rhs, stage))
        return (defect = d, relative_defect = d)
    end
    if lhs isa EidosState && rhs isa EidosState
        d = lhs == rhs ? 0.0 : 1.0
        return (defect = d, relative_defect = d)
    elseif lhs isa AbstractString && rhs isa AbstractString
        d = lhs == rhs ? 0.0 : 1.0
        return (defect = d, relative_defect = d)
    end
    va = _state_obs_vector(lhs, stage)
    vb = _state_obs_vector(rhs, stage)
    length(va) == length(vb) || return (defect = Inf, relative_defect = Inf)
    diff = va .- vb
    d = norm(diff)
    if d == 0.0
        return (defect = 0.0, relative_defect = 0.0)
    end
    sc = _obs_scales(rhs, stage)
    rel = maximum(abs(diff[i]) / sc[i] for i in eachindex(diff); init = 0.0)
    return (defect = d, relative_defect = rel)
end

function naturality_steps(
        m::ModelMorphism, pipeline, init_state;
        tol::Real = 1.0e-6,
        replicates::Integer = 200,
        seed::Integer = 1,
        migration_rate::Union{Real, AbstractMatrix} = 0.0,
        model = nothing,
        images = Dict{Symbol, Any}(),
        state_distance = nothing,
        relative::Bool = false
    )
    (m.source_functor === :unspecified || m.target_functor === :unspecified) &&
        throw(ArgumentError("ModelMorphism \"$(m.name)\" has unspecified semantic functors; construct it with explicit source_functor and target_functor"))
    F, G = m.source_functor, m.target_functor
    mod = _infer_model(m, init_state, model)
    src_mod = model_of(get(m.source_options, :model, mod))
    tgt_mod = model_of(get(m.target_options, :model, mod))
    mig_src = migration_rate == 0.0 ? get(m.source_options, :migration_rate, migration_rate) : migration_rate
    mig_tgt = migration_rate == 0.0 ? get(m.target_options, :migration_rate, migration_rate) : migration_rate

    x0 = _init_state_for_functor(F, init_state, m, pipeline, seed)
    steps_seq = stepsequence(pipeline)
    is_stochastic_to_det = (F === :kernel && G === :moments)
    rows = NaturalityStepReport[]

    if is_stochastic_to_det
        R = max(Int(replicates), 1)
        xs = [_copy_state(x0) for _ in 1:R]
        rngs = [Xoshiro(seed + r) for r in 1:R]
        for g in steps_seq
            X_sym = _stage_symbol(dom(g))
            Y_sym = _stage_symbol(codom(g))
            αX = component(m, X_sym)
            αY = component(m, Y_sym)
            F_op = lower(g, F; model = src_mod, migration_rate = mig_src, images)
            G_op = lower(g, G; model = tgt_mod, migration_rate = mig_tgt, images)

            diffs = Vector{Vector{Float64}}()
            lhs_vecs = Vector{Vector{Float64}}()
            rhs_vecs = Vector{Vector{Float64}}()
            rel_diffs = Vector{Vector{Float64}}()
            xs_next = Vector{Any}(undef, R)
            last_rhs = nothing
            for r in 1:R
                xr = xs[r]
                xr_next = _apply_semantic_step(F, F_op, xr, Y_sym, rngs[r])
                xs_next[r] = xr_next
                if (xr isa World && xr.extinct) || (xr isa Stratified && isextinct(xr))
                    continue
                end
                u = αY(_copy_state(xr_next))
                v = _apply_semantic_step(G, G_op, αX(_copy_state(xr)), Y_sym, nothing)
                last_rhs = v
                if state_distance === nothing
                    vu = _state_obs_vector(u, Y_sym)
                    vv = _state_obs_vector(v, Y_sym)
                    sc = _obs_scales(v, Y_sym)
                    d = vu .- vv
                    push!(diffs, d)
                    push!(lhs_vecs, vu)
                    push!(rhs_vecs, vv)
                    push!(rel_diffs, d ./ sc)
                else
                    dval = Float64(state_distance(u, v, Y_sym))
                    push!(diffs, Float64[dval])
                    push!(lhs_vecs, Float64[dval])
                    push!(rhs_vecs, Float64[0.0])
                    push!(rel_diffs, Float64[dval])
                end
            end
            xs = xs_next
            n_used = length(diffs)
            if n_used == 0
                push!(rows, NaturalityStepReport(_step_label(g), X_sym, Y_sym, NaN, NaN, NaN, nothing, nothing, false))
                continue
            end
            dbar = mean(diffs)
            defect = norm(dbar)
            se = n_used > 1 ? sqrt(sum(var([d[j] for d in diffs]) / n_used for j in eachindex(dbar); init = 0.0)) : 0.0
            rbar = mean(rel_diffs)
            rel_defect = defect == 0.0 ? 0.0 : maximum(abs, rbar; init = 0.0)
            rel_se = if n_used > 1 && defect > 0.0
                jmax = argmax(abs.(rbar))
                std([rd[jmax] for rd in rel_diffs]) / sqrt(n_used)
            else
                0.0
            end
            metric = relative ? rel_defect : defect
            metric_se = relative ? rel_se : se
            pass = isfinite(metric) && (metric_se == 0.0 ? metric <= tol : !(metric - 1.96 * metric_se > tol))
            lhs_mean = mean(lhs_vecs)
            rhs_mean = mean(rhs_vecs)
            push!(
                rows, NaturalityStepReport(
                    _step_label(g), X_sym, Y_sym, defect, rel_defect,
                    relative ? rel_se : se, lhs_mean, rhs_mean, pass
                )
            )
        end
    else
        x_curr = x0
        for (step_idx, g) in enumerate(steps_seq)
            X_sym = _stage_symbol(dom(g))
            Y_sym = _stage_symbol(codom(g))
            αX = component(m, X_sym)
            αY = component(m, Y_sym)
            F_op = lower(g, F; model = src_mod, migration_rate = mig_src, images)
            G_op = lower(g, G; model = tgt_mod, migration_rate = mig_tgt, images)
            # matched step seed when both F and G use an RNG (e.g. :kernel ⇒ :kernel)
            rng_f = Xoshiro(seed + step_idx)
            rng_g = Xoshiro(seed + step_idx)
            x_next = _apply_semantic_step(F, F_op, x_curr, Y_sym, rng_f)
            lhs = αY(_copy_state(x_next))
            rhs = _apply_semantic_step(G, G_op, αX(_copy_state(x_curr)), Y_sym, rng_g)
            res = _state_defect(lhs, rhs, Y_sym, state_distance)
            metric = relative ? res.relative_defect : res.defect
            pass = isfinite(metric) && metric <= tol
            push!(
                rows, NaturalityStepReport(
                    _step_label(g), X_sym, Y_sym, res.defect, res.relative_defect,
                    0.0, _obs_summary(lhs, Y_sym), _obs_summary(rhs, Y_sym), pass
                )
            )
            x_curr = x_next
        end
    end
    return rows
end

function check_naturality(
        m::ModelMorphism, pipeline, init_state;
        tol::Real = 1.0e-6,
        replicates::Integer = 200,
        seed::Integer = 1,
        migration_rate::Union{Real, AbstractMatrix} = 0.0,
        model = nothing,
        images = Dict{Symbol, Any}(),
        state_distance = nothing,
        relative::Bool = false
    )
    steps = naturality_steps(
        m, pipeline, init_state;
        tol, replicates, seed, migration_rate, model, images,
        state_distance, relative
    )
    max_def = isempty(steps) ? 0.0 : maximum(s.defect for s in steps)
    tot_def = isempty(steps) ? 0.0 : sum(s.defect for s in steps)
    is_ex = isfinite(max_def) && max_def <= 1.0e-12 && all(s -> s.se == 0.0, steps)
    ok = all(s -> s.pass, steps)
    ff = findfirst(s -> !s.pass, steps)
    return NaturalityReport(
        m, m.source_functor, m.target_functor, Float64(tol), steps,
        max_def, tot_def, is_ex, ok, ff === nothing ? nothing : steps[ff]
    )
end
