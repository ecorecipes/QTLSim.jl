# Naturality as the validation harness (roadmap C2).
#
# The life cycle is one morphism `f` of a free symmetric monoidal category, lowered by
# functors to backends: the kernel (`lower(f, :kernel)`, a random map of `World`s), SLiM
# (`lower(f, :eidos)`), the moments of a Gaussian population (`lower(f, :moments)`), and
# closed forms of theory. A statistic σ maps the states (or the output tables) of one
# backend to those of another: the sample moments of a kernel population are a moments
# state, the kernel's records are the columns SLiM prints. The package's central empirical
# claims are naturality squares
#
#     σ ∘ K(f) = M(f) ∘ σ        (in distribution, or in expectation),
#
# exact for some steps and lifecycles (the neutral recursion is `deme_coalescence`'s, to
# rounding; the kernel and SLiM agree in law) and true up to a closure's error for others
# (Gaussian selection, the rare-alleles closure). Each validation script of `validate/`
# checks one such square, by hand, on some cells. Here a square is data, a
# `NaturalityCase`: the life cycle, the parameters, the two backends, the statistics, the
# criterion and its tolerance, written before the run, and the replicates. `check_naturality`
# runs it; `naturality_steps` checks the square of every step of one generation from
# matched states, so a disagreement is localised to the step whose square fails. A new
# step, model or closure gets its validation by adding a row (validate/naturality_cases.jl).
#
# The exact version is proved in Lean: `stochastic_lowerings_agree` (Lowering.lean, two
# lowerings that agree in distribution on every step agree on every life cycle) and
# `lower_conj` (Plasticity.lean, the same for lowerings that agree after a map of states).
# The lax version this harness tests is the same statement with an error: if the square of
# each step s commutes up to ε_s in a metric on the laws of the statistic, and each step's
# image is L_s-Lipschitz in that metric, the square of a composite of n steps commutes up
# to Σ_s ε_s Π_{s' after s} L_{s'} (a telescoping sum over the steps); this is not proved
# in Lean (see docs/src/naturality_design.md for the claims that would need lemmas).

"""
    QTLSim.Statistic(name, f; kernel = f, moments = f, slim = f, qtsim = f, theory = f, scale = nothing)

A statistic σ of a naturality square: for each backend, a function from the output of
one run (the columns of [`run!`](@ref) or [`run_moments`](@ref), SLiM's or QTSim's printed
table, or a theory table) to a number, or for an exact comparison a vector. `scale`, a
function of the target backend's output, sets the width of the tolerance band (default:
the absolute value of the target's statistic). A statistic may return `missing` for a
replicate it does not apply to (an extinct run, see [`QTLSim.surviving`](@ref)): such
replicates are left out of the mean, and the result reports how many were used.
Ready-made statistics: [`QTLSim.window_mean`](@ref), [`QTLSim.metapop_mean`](@ref),
[`QTLSim.gmatrix_mean`](@ref), [`QTLSim.qst_stat`](@ref), [`QTLSim.lag_mean`](@ref),
[`QTLSim.persistence`](@ref).
"""
struct Statistic
    name::String
    of::Dict{Symbol, Function}
    scale::Union{Nothing, Function}
    parts::Vector{Statistic}        # a derived statistic: `combine` of the parts' means
    combine::Union{Nothing, Function}
end

Statistic(name::AbstractString, f::Function; kernel = f, moments = f, slim = f, qtsim = f, theory = f, scale = nothing) =
    Statistic(
    String(name), Dict{Symbol, Function}(
        :kernel => kernel, :moments => moments, :slim => slim, :qtsim => qtsim,
        :theory => theory
    ), scale, Statistic[], nothing
)

"""
    QTLSim.Statistic(name, parts::Vector{Statistic}, combine; scale = nothing)

A derived statistic: `combine` applied to the values of `parts`, for a stochastic
backend to their means over replicates (its standard error by a bootstrap over
replicates), as Q_ST is computed from the mean within-deme variance and the mean variance
among deme means.
"""
Statistic(name::AbstractString, parts::Vector{Statistic}, combine::Function; scale = nothing) =
    Statistic(String(name), Dict{Symbol, Function}(), scale, parts, combine)

Base.show(io::IO, s::Statistic) = print(io, "Statistic(\"", s.name, "\")")

isderived(s::Statistic) = s.combine !== nothing

"The value of `s` on the output `out` of one run of `backend`."
function statvalue(s::Statistic, backend::Symbol, out)
    isderived(s) && return s.combine(map(q -> statvalue(q, backend, out), s.parts)...)
    f = get(s.of, backend, nothing)
    f === nothing && throw(ArgumentError("the statistic $(s.name) has no value for the backend :$backend"))
    return f(out)
end

# the rows of a table whose generation is in `window`
inwindow(out, window) = findall(in(window), out.gen)

"""
    QTLSim.window_mean(column, window; name)

The mean of the column `column` (for example `:geno_var`, `:popsize`, `:nsurv`) over the
recorded generations in `window` (and over the demes): the same function of the kernel's
records, SLiM's table and the moments lowering's prediction.
"""
window_mean(col::Symbol, window; name = "mean $col over $window") =
    Statistic(name, out -> (ix = inwindow(out, window); isempty(ix) ? NaN : mean(getproperty(out, col)[ix])))

"""
    QTLSim.metapop_mean(what, window)

A statistic of the demes of a metapopulation over the census generations in `window`:
`what = :within`, the mean within-deme genetic variance (the kernel's sample variances;
the moments' `metapop.within`), or `:among`, the variance of the deme mean genotypes (the
kernel's sample variance of the demes' mean genotypes at each census, which needs the
`geno_mean` column the harness records; the moments' `metapop.var_among`). For several
traits `:within` is the mean within-deme G matrix.
"""
function metapop_mean(what::Symbol, window; name = "$(what == :within ? "V_W (within demes)" : "var of deme means") over $window")
    what in (:within, :among) || throw(ArgumentError("what is :within or :among; got :$what"))
    kernel = what === :within ?
        (out -> (ix = inwindow(out, window); haskey(out, :gmatrix) ? mean(out.gmatrix[ix]) : mean(out.geno_var[ix]))) :
        (out -> mean(var(out.geno_mean[findall(==(t), out.gen)]) for t in unique(out.gen[inwindow(out, window)])))
    moments = out -> (
        mp = out.metapop; ix = inwindow(mp, window);
        what === :within ? mean(mp.within[ix]) : mean(mp.var_among[ix])
    )
    return Statistic(name, kernel; moments, slim = kernel)
end

"""
    QTLSim.lag_mean(window; squared = false, name)

The mean lag θ − z̄ of the mean phenotype behind the optimum over the recorded generations
in `window` (with `squared = true`, the mean squared lag (θ − z̄)², as
validate/slim/compare_fluctuating.jl measures tracking of a fluctuating optimum): the same
function of the `theta` and `pheno_mean` columns of the kernel, SLiM, QTSim and the
moments lowering.
"""
lag_mean(window; squared::Bool = false, name = squared ? "mean (θ − z̄)² over $window" : "mean θ − z̄ over $window") =
    Statistic(
    name, out -> (
        ix = inwindow(out, window); isempty(ix) ? NaN :
            mean(squared ? (out.theta[i] - out.pheno_mean[i])^2 : out.theta[i] - out.pheno_mean[i] for i in ix)
    )
)

"""
    QTLSim.persistence(start; name)

The number of generations from `start` (the generation the optimum starts to move) to the
last recorded generation, plus one: for a population that died, its time to extinction
after `start` (the "generations after the move" of validate/slim/compare_demography.jl and
compare_plasticity.jl); for one that survived, the run's length after `start`. Meaningful
with `Sample = 1`.
"""
persistence(start::Integer; name = "generations after $start") = Statistic(name, out -> out.gen[end] + 1 - start)

"""
    QTLSim.surviving(s::Statistic; name)

The statistic `s` on the runs that did not die (`missing` on an extinct run, which the
harness then leaves out), as validate/compare_to_qtsim.jl summarises only surviving runs.
"""
surviving(s::Statistic; name = s.name) =
    isderived(s) ? Statistic(name, map(q -> surviving(q), s.parts), s.combine; scale = s.scale) :
    Statistic(
        name, Dict{Symbol, Function}(b => (out -> get(out, :extinct, false) ? missing : f(out)) for (b, f) in s.of),
        s.scale, Statistic[], nothing
    )

"""
    QTLSim.gmatrix_mean(i, j, window; within = false, scale = nothing)

Entry `(i, j)` of the mean G matrix over the recorded generations in `window` (the
kernel's sample covariances, `gmatrix`; with `within = true` and the moments lowering of
several demes, `metapop.within`). `scale = :geometric` measures the tolerance on an
off-diagonal entry relative to `√(G_ii G_jj)` of the prediction, as
validate/rare_alleles_traits.jl does.
"""
function gmatrix_mean(i::Integer, j::Integer, window; within::Bool = false, scale = nothing, name = "G$i$j over $window")
    G(out) = (ix = inwindow(out, window); mean(out.gmatrix[ix]))
    Gm(out) = within && haskey(out, :metapop) ? (mp = out.metapop; mean(mp.within[inwindow(mp, window)])) : G(out)
    sc = scale === :geometric ? (out -> (g = Gm(out); sqrt(g[i, i] * g[j, j]))) : scale
    return Statistic(name, out -> G(out)[i, j]; moments = out -> Gm(out)[i, j], scale = sc)
end

"""
    QTLSim.qst_stat(window, k, N)

Q_ST = σ²/(σ² + 2V_W), σ² = (k − 1)/k·(among − V_W/N), from the means of
[`QTLSim.metapop_mean`](@ref)`(:within)` and `(:among)` over `window`, for `k` demes of
`N` (as validate/moments_demes.jl computes it).
"""
qst_stat(window, k, N; name = "Q_ST over $window") =
    Statistic(
    name, [metapop_mean(:within, window), metapop_mean(:among, window)],
    (w, a) -> (σ2 = (k - 1) / k * (a - w / N); σ2 / (σ2 + 2w))
)

"""
    NaturalityCase(; name, source = "", cycle = nothing, params, from = :kernel, to = :moments,
                   criterion = :band, statistics, replicates = 20, horizon = nothing,
                   options = (;), expected = :pass, seed = 1, note = "")

A naturality square as data: one row of the table of validation cases
(validate/naturality_cases.jl). `cycle` is the life-cycle morphism (`nothing`: QTSim's
generation; for `k` demes a morphism on `Zygotes^⊗k`), `params` a `Params` or one per
deme, `from` and `to` two of the backends `:kernel`, `:slim`, `:qtsim` (stochastic:
replicated; `:qtsim` is the C reference, for QTSim's generation of one deme with
parameters QTSim can express) and `:moments` and `:theory` (deterministic: run once). `statistics` is a vector of
`statistic => tolerance` pairs ([`QTLSim.Statistic`](@ref)), and `criterion` how each is
compared, with its tolerance written before the run:

- `:band`: a stochastic backend against a deterministic one; FAILS only if the whole 95%
  CI of the replicates' mean lies outside the band `prediction·(1 ± tol)`, i.e.
  `|mean − pred| − 1.96 SE > tol·scale` (the rule of validate/moments_loci.jl and its
  successors);
- `:z`: the same pair, `|mean − pred|/SE < tol` (for exact predictions: neutral cases);
- `:diff`: the same pair, the point estimate alone, `|mean − pred| ≤ tol·scale`, with no
  allowance for sampling error (the rule of validate/reaction_norm.jl; give the statistic
  `scale = _ -> 1.0` for an absolute tolerance);
- `:exact`: two deterministic backends, the largest relative difference over the
  statistic's values (a vector: every generation) at most `tol`;
- `:ks`: two stochastic backends, a two-sample Kolmogorov–Smirnov test of the replicates'
  values, p ≥ `tol` (the rule of validate/slim/compare_*.jl);
- `:welch`: two stochastic backends, Welch's t of the replicates' means, `|t| < tol` (the
  rule of validate/compare_to_qtsim.jl).

`horizon` replaces `NoGenerations`; `options` passes keywords to the backends:
`options.kernel` and `options.moments` (for example `(loci = :multilocus, erosion = true)`,
`between = true`), `options.slim` (`slim`, the executable), `options.qtsim` (`qtsim`, the
executable), `options.migration_rate` (both), and `options.theory`, a function of the
case giving the theory's table. `expected` is the verdict of the script the case was
ported from on the same cell (`:pass` or `:fail`), so [`check_naturality`](@ref) reports
whether it was reproduced. `note` is printed with the result (for example, that the case
runs fewer replicates than the script).
"""
Base.@kwdef struct NaturalityCase
    name::String
    source::String = ""
    cycle::Any = nothing
    params::Any
    from::Symbol = :kernel
    to::Symbol = :moments
    criterion::Symbol = :band
    statistics::Vector{Pair{Statistic, Float64}}
    replicates::Int = 20
    horizon::Union{Nothing, Int} = nothing
    options::NamedTuple = (;)
    expected::Symbol = :pass
    seed::Int = 1
    note::String = ""
end

Base.show(io::IO, c::NaturalityCase) = print(
    io, "NaturalityCase(\"", c.name, "\": :", c.from, " → :", c.to, ", ",
    length(c.statistics), " statistic", length(c.statistics) == 1 ? "" : "s", ")"
)

const STOCHASTIC_BACKENDS = (:kernel, :slim, :qtsim)
const BACKENDS = (:kernel, :slim, :qtsim, :moments, :theory)

"""
    NaturalityResult

What [`check_naturality`](@ref) returns: the `case`, one row per statistic (`statistic`,
`tolerance`, the `from` backend's value, standard error and number of replicates used
(`from_n`; fewer than `replicates` when the statistic is `missing` on some), the `to`
backend's, the `measure` the criterion uses — relative error, z, largest relative
difference, KS p or Welch's t — and `pass`), whether every statistic passed (`pass`), whether that is the verdict the case
expected (`reproduced`), the replicates' values (`values`) and the time taken.
"""
struct NaturalityResult
    case::NaturalityCase
    rows::Vector{NamedTuple}
    pass::Bool
    reproduced::Bool
    values::Dict{Symbol, Any}
    seconds::Float64
end

sig(x::Real, d = 5) = isfinite(x) ? string(round(x; sigdigits = d)) : string(x)

function Base.show(io::IO, ::MIME"text/plain", r::NaturalityResult)
    c = r.case
    println(
        io, c.name, "  (:", c.from, " → :", c.to, ", ", c.criterion, ", ", c.replicates, " replicates",
        isempty(c.source) ? "" : "; from $(c.source)", ")"
    )
    isempty(c.note) || println(io, "  note: ", c.note)
    for x in r.rows
        m = c.criterion === :band ? string(sig(100x.measure, 3), "%") :
            c.criterion === :diff ? string("Δ/scale = ", sig(x.measure, 3)) :
            c.criterion === :z ? string("z = ", sig(x.measure, 3)) :
            c.criterion === :welch ? string("t = ", sig(x.measure, 3)) :
            c.criterion === :ks ? string("p = ", sig(x.measure, 3)) : string("max rel. diff. ", sig(x.measure, 2))
        println(
            io, "  ", rpad(x.statistic, 36), " ", rpad(string(c.from), 8), rpad(fmtvalue(x.from, x.from_se), 24),
            rpad(string(c.to), 8), rpad(fmtvalue(x.to, x.to_se), 24), rpad(m, 24), " tol ", x.tolerance, "  ",
            x.pass ? "ok" : "FAIL", fmtused(x, c)
        )
    end
    return print(
        io, "  verdict ", r.pass ? "PASS" : "FAIL", "; expected ", c.expected === :pass ? "PASS" : "FAIL", ": ",
        r.reproduced ? "reproduced" : "NOT reproduced", " (", round(Int, r.seconds), " s)"
    )
end
Base.show(io::IO, r::NaturalityResult) = print(io, "NaturalityResult(\"", r.case.name, "\", ", r.pass ? "pass" : "fail", ")")

fmtvalue(x::Real, se) = isnan(se) ? sig(x) : string(sig(x), " ± ", sig(se, 2))
# the replicates a statistic was computed on, when some were left out (`missing`)
function fmtused(x, c)
    parts = String[]
    for (b, n) in ((c.from, get(x, :from_n, -1)), (c.to, get(x, :to_n, -1)))
        b in STOCHASTIC_BACKENDS && 0 <= n < c.replicates && push!(parts, "$b $n of $(c.replicates)")
    end
    return isempty(parts) ? "" : string("  (replicates used: ", join(parts, ", "), ")")
end
fmtvalue(x, se) = string("[", length(x), " values]")

# --- comparing the two sides of a square (no Catlab needed) -----------------------------

# the mean and standard error of a statistic over replicates' outputs; for a derived
# statistic, `combine` of the parts' means and a bootstrap standard error
function replicate_estimate(s::Statistic, backend, outs; nboot = 2000, rng = Xoshiro(20261111))
    if isderived(s)
        P = [statvalue(q, backend, o) for o in outs, q in s.parts]
        P = P[[!any(ismissing, P[i, :]) for i in axes(P, 1)], :]       # the replicates where every part applies
        n = size(P, 1)
        n == 0 && return (value = NaN, se = NaN, samples = Float64[], n = 0)
        v = s.combine((mean(P[:, j]) for j in axes(P, 2))...)
        boot = [(ix = rand(rng, 1:n, n); s.combine((mean(P[ix, j]) for j in axes(P, 2))...)) for _ in 1:nboot]
        return (value = v, se = std(boot), samples = Float64[], n = n)
    end
    x = Float64[v for v in (statvalue(s, backend, o) for o in outs) if !ismissing(v)]
    isempty(x) && return (value = NaN, se = NaN, samples = Float64[], n = 0)
    return (value = mean(x), se = length(x) > 1 ? std(x) / sqrt(length(x)) : NaN, samples = x, n = length(x))
end

"""
    QTLSim.ks_pvalue(x, y)

The asymptotic p-value of the two-sample Kolmogorov–Smirnov test of samples `x` and `y`
(as HypothesisTests' `ApproximateTwoSampleKSTest`): `P(K > √(nm/(n + m))·D)` with `D`
the largest distance between the empirical distribution functions and `K` Kolmogorov's
distribution.
"""
function ks_pvalue(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    n, m = length(x), length(y)
    xs, ys = sort(x), sort(y)
    D = 0.0
    for v in vcat(xs, ys)
        D = max(D, abs(searchsortedlast(xs, v) / n - searchsortedlast(ys, v) / m))
    end
    return ccdf(Kolmogorov(), sqrt(n * m / (n + m)) * D)
end

"""
    QTLSim.welch_t(x, y)

Welch's t statistic of samples `x` and `y`, `(x̄ − ȳ)/√(s²_x/n + s²_y/m + eps())`, as
validate/compare_to_qtsim.jl computes it (`NaN` if either has fewer than two values).
"""
function welch_t(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    (length(x) < 2 || length(y) < 2) && return NaN
    return (mean(x) - mean(y)) / sqrt(var(x) / length(x) + var(y) / length(y) + eps())
end

function relerr_max(a, b)
    a, b = vec(collect(Float64, a)), vec(collect(Float64, b))
    length(a) == length(b) || return Inf
    return maximum(abs(x - y) / max(abs(y), 1.0e-300) for (x, y) in zip(a, b); init = 0.0)
end

# one row of a result: the statistic `s` with tolerance `tol` compared under `criterion`
function compare_stat(criterion, s::Statistic, tol, from, to, fouts, touts)
    if criterion === :exact
        a, b = statvalue(s, from, only(fouts)), statvalue(s, to, only(touts))
        d = relerr_max(a, b)
        return (statistic = s.name, tolerance = tol, from = a, from_se = NaN, to = b, to_se = NaN, measure = d, pass = isfinite(d) && d <= tol)
    elseif criterion === :ks
        x = replicate_estimate(s, from, fouts); y = replicate_estimate(s, to, touts)
        pv = x.n > 0 && y.n > 0 ? ks_pvalue(x.samples, y.samples) : NaN
        return (
            statistic = s.name, tolerance = tol, from = x.value, from_se = x.se, from_n = x.n, to = y.value, to_se = y.se,
            to_n = y.n, measure = pv, pass = pv >= tol,
        )
    elseif criterion === :welch
        x = replicate_estimate(s, from, fouts); y = replicate_estimate(s, to, touts)
        t = welch_t(x.samples, y.samples)
        return (
            statistic = s.name, tolerance = tol, from = x.value, from_se = x.se, from_n = x.n, to = y.value, to_se = y.se,
            to_n = y.n, measure = t, pass = isfinite(t) && abs(t) < tol,
        )
    end
    x = replicate_estimate(s, from, fouts)
    pred = statvalue(s, to, only(touts))
    scale = s.scale === nothing ? abs(pred) : s.scale(only(touts))
    d = x.value - pred
    if criterion === :band
        return (
            statistic = s.name, tolerance = tol, from = x.value, from_se = x.se, from_n = x.n, to = pred, to_se = NaN,
            measure = d / scale, pass = isfinite(d) && !(abs(d) - 1.96x.se > tol * scale),
        )
    elseif criterion === :diff
        return (
            statistic = s.name, tolerance = tol, from = x.value, from_se = x.se, from_n = x.n, to = pred, to_se = NaN,
            measure = d / scale, pass = isfinite(d) && abs(d) <= tol * scale,
        )
    elseif criterion === :z
        z = d / x.se
        return (
            statistic = s.name, tolerance = tol, from = x.value, from_se = x.se, from_n = x.n, to = pred, to_se = NaN,
            measure = z, pass = isfinite(z) && abs(z) < tol,
        )
    end
    throw(ArgumentError("criterion is :band, :diff, :z, :exact, :ks or :welch; got :$criterion"))
end

function check_case(c::NaturalityCase)
    c.from in BACKENDS && c.to in BACKENDS || throw(ArgumentError("the backends are $(join(BACKENDS, ", ")); got :$(c.from), :$(c.to)"))
    c.expected in (:pass, :fail) || throw(ArgumentError("expected is :pass or :fail; got :$(c.expected)"))
    sf, st = c.from in STOCHASTIC_BACKENDS, c.to in STOCHASTIC_BACKENDS
    want = sf && st ? (:ks, :welch) : sf ? (:band, :diff, :z) : st ? () : (:exact,)
    isempty(want) && throw(ArgumentError("put the stochastic backend first: from = :$(c.to), to = :$(c.from)"))
    c.criterion in want ||
        throw(ArgumentError("from :$(c.from) to :$(c.to) the criterion is $(join((":$w" for w in want), " or ")); got :$(c.criterion)"))
    return c
end

"""
    EidosState(stage::Symbol, code::AbstractString, pops::Vector{String} = ["p1"])

A semantic state for the `:eidos` lowering functor at life-cycle `stage`, holding the
emitted Eidos code accumulated so far and the ordered SLiM subpopulation labels `pops`
(one per deme; braidings permute `pops`).
"""
struct EidosState
    stage::Symbol
    code::String
    pops::Vector{String}
end

EidosState(stage::Symbol = :Zygotes, code::AbstractString = ""; pops::AbstractVector{<:AbstractString} = ["p1"]) =
    EidosState(stage, String(code), String[String(p) for p in pops])

Base.:(==)(a::EidosState, b::EidosState) = a.stage == b.stage && a.code == b.code && a.pops == b.pops
Base.hash(s::EidosState, h::UInt) = hash(s.pops, hash(s.code, hash(s.stage, hash(:EidosState, h))))
Base.show(io::IO, s::EidosState) =
    print(
    io, "EidosState(:", s.stage, ", ", length(s.pops), " pop", length(s.pops) == 1 ? "" : "s",
    ", ", length(s.code), " chars)"
)

"""
    NaturalityStepReport

Step-level naturality square measurement for one step ``s_k : X_k \\to Y_k`` under a
[`ModelMorphism`](@ref) ``\\alpha : F \\Rightarrow G``:
- `step`: step label (e.g. `:develop`, `:select`, `:reproduce`, `:migrate`);
- `dom_stage`, `codom_stage`: domain and codomain stage objects ``X_k, Y_k``;
- `defect`: step-level naturality defect ``\\|\\alpha_{Y_k}(F(s_k)(x_k)) - G(s_k)(\\alpha_{X_k}(x_k))\\|``;
- `relative_defect`: `defect` scaled by the norm of the target side (0 when exact);
- `se`: Monte Carlo standard error of `defect` (`0.0` for deterministic functors);
- `lhs`, `rhs`: observable summaries of the two paths around the square;
- `pass`: whether the square commutes within `tol` (allowing 1.96 SE for stochastic functors).
"""
struct NaturalityStepReport
    step::Symbol
    dom_stage::Symbol
    codom_stage::Symbol
    defect::Float64
    relative_defect::Float64
    se::Float64
    lhs::Any
    rhs::Any
    pass::Bool
end

Base.show(io::IO, r::NaturalityStepReport) =
    print(
    io, "NaturalityStepReport(:", r.step, " (", r.dom_stage, " → ", r.codom_stage,
    "), defect=", sig(r.defect, 4), ", ", r.pass ? "pass" : "FAIL", ")"
)

"""
    NaturalityReport

Structured report returned by `check_naturality(m::ModelMorphism, pipeline, init_state; tol = ...)`:
- `morphism`: the [`ModelMorphism`](@ref) checked;
- `source_functor`, `target_functor`: `:kernel`, `:eidos`, or `:moments`;
- `tol`: tolerance threshold;
- `steps`: per-step [`NaturalityStepReport`](@ref)s along `pipeline`;
- `max_defect`: maximum step-level naturality defect across `pipeline`;
- `total_defect`: sum of step-level defects (telescoping upper bound when steps are 1-Lipschitz);
- `is_exact`: `true` when `max_defect <= 1e-12` (exact natural transformation);
- `pass`: `true` when every step passes within `tol`;
- `first_failure`: first failing [`NaturalityStepReport`](@ref), or `nothing`.
"""
struct NaturalityReport
    morphism::ModelMorphism
    source_functor::Symbol
    target_functor::Symbol
    tol::Float64
    steps::Vector{NaturalityStepReport}
    max_defect::Float64
    total_defect::Float64
    is_exact::Bool
    pass::Bool
    first_failure::Union{Nothing, NaturalityStepReport}
end

function Base.show(io::IO, ::MIME"text/plain", r::NaturalityReport)
    println(
        io, "NaturalityReport(\"", r.morphism.name, "\": :", r.source_functor, " ⇒ :", r.target_functor,
        ", tol = ", r.tol, ", ", r.is_exact ? "EXACT" : (r.pass ? "PASS" : "FAIL"), ")"
    )
    for s in r.steps
        println(
            io, "  ", rpad(string(s.step), 22), " ",
            rpad(string(s.dom_stage, " → ", s.codom_stage), 26),
            " defect = ", rpad(sig(s.defect, 4), 12),
            s.se > 0 ? string(" (± ", sig(s.se, 2), ") ") : " ",
            "rel = ", rpad(sig(s.relative_defect, 3), 10), " ",
            s.pass ? "ok" : "FAIL"
        )
    end
    return print(
        io, "  max_defect = ", sig(r.max_defect, 4), ", total_defect = ", sig(r.total_defect, 4),
        ", verdict = ", r.pass ? "PASS" : "FAIL"
    )
end
Base.show(io::IO, r::NaturalityReport) =
    print(
    io, "NaturalityReport(\"", r.morphism.name, "\", max_defect=", sig(r.max_defect, 4),
    ", ", r.pass ? "pass" : "FAIL", ")"
)

"""
    check_naturality(case::NaturalityCase; seed = case.seed, ntasks = Threads.nthreads(), verbose = false) -> NaturalityResult
    check_naturality(cycle, p; from = :kernel, to = :moments, statistic, tolerance, criterion = :band,
                     replicates = 20, generations = nothing, seed = 1, options = (;), name = "") -> NaturalityResult
    check_naturality(m::ModelMorphism, pipeline, init_state; tol = 1e-6, replicates = 200,
                     seed = 1, migration_rate = 0.0, model = nothing, images = Dict(),
                     state_distance = nothing, relative = false) -> NaturalityReport

Check naturality of semantic lowerings of a life-cycle morphism.

The first two forms run a [`NaturalityCase`](@ref) across backends (`:kernel`, `:slim`,
`:qtsim`, `:moments`, `:theory`) and compare statistics over trajectories, returning a
[`NaturalityResult`](@ref).

The third form checks a [`ModelMorphism`](@ref) ``\\alpha : F \\Rightarrow G`` directly
against a `pipeline` starting from `init_state`, executing the step-level naturality
squares ``\\|\\alpha_{Y_k}(F(s_k)(x_k)) - G(s_k)(\\alpha_{X_k}(x_k))\\|`` via
[`naturality_steps`](@ref) and returning a [`NaturalityReport`](@ref) (exact `0.0` defect
for exact natural transformations, and explicit quantitative closure defect for
moment-closure approximations). Requires Catlab.
"""
function check_naturality end

"""
    naturality_steps(p; cycle = lifecycle().generation, loci = :multilocus, erosion = false, replicates = 200,
                     world = nothing, burnin = 1000, linkage_equilibrium = true, tolerance = 0.05, seed = 1)
    naturality_steps(m::ModelMorphism, pipeline, init_state; tol = 1e-6, replicates = 200, seed = 1,
                     migration_rate = 0.0, model = nothing, images = Dict(), state_distance = nothing,
                     relative = false) -> Vector{NaturalityStepReport}

Evaluate the naturality square of each step of a life-cycle pipeline from matched states.

With `p::Params`, compares the kernel against the moments lowering step by step over one
generation from a burned-in population in linkage equilibrium, returning a vector of
`(step, stage, observable, kernel, se, moments, measure, pass)` rows.

With `m::ModelMorphism`, evaluates each step ``s_k : X_k \\to Y_k`` of `pipeline` from
`init_state` by computing ``\\|\\alpha_{Y_k}(F(s_k)(x_k)) - G(s_k)(\\alpha_{X_k}(x_k))\\|``,
returning a `Vector{NaturalityStepReport}`. Requires Catlab.
"""
function naturality_steps end

"""
    QTLSim.first_failure(rows) -> Union{Nothing,NamedTuple,NaturalityStepReport}

The first step of [`naturality_steps`](@ref) (or a [`NaturalityReport`](@ref)) that fails:
the step whose square does not commute within tolerance.
"""
first_failure(rows) = (i = findfirst(r -> !r.pass, rows); i === nothing ? nothing : rows[i])
first_failure(r::NaturalityReport) = r.first_failure
