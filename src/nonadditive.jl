# Non-additive quantitative genetic architectures: locus-level dominance deviations
# (Falconer & Mackay mid-parent deviations or scale-invariant dominance degrees) and
# pairwise / higher-order epistasis (additive×additive, additive×dominance,
# dominance×dominance, and general multi-locus interactions).
#
# Full backwards compatibility: all existing additive-only APIs (`develop!(w)`, `Params`,
# `World`, `run!`, `simulate`) are untouched.

"""
    DominanceArchitecture(dominance::AbstractVector{<:Real};
                          additive=nothing, mode::Symbol=:deviation, tol::Real=0.0)

Locus-level dominance architecture specifying heterozygote deviations ``d_l`` from the
mid-parent value for ``L`` diploid loci.

# Modes
- `mode = :deviation` (default, Falconer & Mackay): a heterozygote at locus ``l``
  (``|x_{l,1} - x_{l,2}| > \\text{tol}`` on phased alleles, or dosage ``1`` on a biallelic
  matrix) receives additive mid-parent value plus ``d_l``.
- `mode = :degree`: ``d_l`` is the degree of dominance ``k_l = d_l / a_l`` (`0` additive,
  `+1` complete dominance of the larger allele, `-1` complete recessiveness, `|k_l| > 1`
  overdominance); on continuous phased alleles ``(x_1, x_2)``, a heterozygote adds
  ``k_l |x_1 - x_2|``, and on biallelic dosages adds ``k_l |a_l|``.

When `additive` is provided (length ``L``), it supplies explicit locus additive effects
``a_l`` for biallelic dosage matrices (`0 -> -a_l`, `1 -> d_l`, `2 -> +a_l`) or scales
continuous allele values.
"""
struct DominanceArchitecture
    dominance::Vector{Float64}
    additive::Union{Nothing, Vector{Float64}}
    mode::Symbol
    tol::Float64
    function DominanceArchitecture(
            dominance::AbstractVector{<:Real};
            additive::Union{Nothing, AbstractVector{<:Real}} = nothing,
            mode::Symbol = :deviation, tol::Real = 0.0
        )
        isempty(dominance) &&
            throw(ArgumentError("DominanceArchitecture requires at least one locus"))
        d = Float64.(dominance)
        all(isfinite, d) ||
            throw(ArgumentError("dominance deviations must be finite"))
        mode in (:deviation, :degree) ||
            throw(ArgumentError("mode must be :deviation or :degree, got :$mode"))
        t = Float64(tol)
        (isfinite(t) && t >= 0.0) ||
            throw(ArgumentError("tol must be finite and non-negative, got $tol"))
        a = if additive === nothing
            nothing
        else
            length(additive) == length(d) ||
                throw(ArgumentError("additive length ($(length(additive))) must match dominance length ($(length(d)))"))
            av = Float64.(additive)
            all(isfinite, av) || throw(ArgumentError("additive effects must be finite"))
            av
        end
        return new(d, a, mode, t)
    end
end

"""
    EpistasisTerm(l1::Integer, l2::Integer, kind::Symbol, coefficient::Real)
    EpistasisTerm(loci::AbstractVector{<:Integer}, modes::AbstractVector{Symbol},
                  coefficient::Real)
    EpistasisTerm(loci::AbstractVector{<:Integer}, coefficient::Real;
                  modes=fill(:a, length(loci)))

Single pairwise or higher-order epistatic interaction term across distinct `loci`.

For pairwise interactions (`l1`, `l2`), `kind` must be one of:
- `:aa` — additive × additive (``\\epsilon A_{l_1} A_{l_2}``)
- `:ad` — additive × dominance (``\\epsilon A_{l_1} D_{l_2}``)
- `:da` — dominance × additive (``\\epsilon D_{l_1} A_{l_2}``)
- `:dd` — dominance × dominance (``\\epsilon D_{l_1} D_{l_2}``)

For higher-order interactions, `modes` specifies `:a` (additive score ``A_l``) or `:d`
(heterozygote indicator ``D_l \\in \\{0, 1\\}``) at each interacting locus, contributing
``\\epsilon \\prod_k S_{l_k, m_k}``.
"""
struct EpistasisTerm
    loci::Vector{Int}
    modes::Vector{Symbol}
    coefficient::Float64
    function EpistasisTerm(
            loci::AbstractVector{<:Integer}, modes::AbstractVector{Symbol},
            coefficient::Real
        )
        length(loci) >= 2 ||
            throw(ArgumentError("EpistasisTerm requires at least two loci, got $(length(loci))"))
        length(modes) == length(loci) ||
            throw(ArgumentError("modes length ($(length(modes))) must match loci length ($(length(loci)))"))
        ls = Int.(loci)
        all(>=(1), ls) || throw(ArgumentError("locus indices must be >= 1"))
        length(unique(ls)) == length(ls) ||
            throw(ArgumentError("epistasis loci must be distinct, got $ls"))
        ms = Symbol.(modes)
        all(m -> m === :a || m === :d, ms) ||
            throw(ArgumentError("each epistasis mode must be :a or :d, got $ms"))
        c = Float64(coefficient)
        isfinite(c) || throw(ArgumentError("epistasis coefficient must be finite"))
        return new(ls, ms, c)
    end
end

function EpistasisTerm(l1::Integer, l2::Integer, kind::Symbol, coefficient::Real)
    modes = if kind === :aa
        Symbol[:a, :a]
    elseif kind === :ad
        Symbol[:a, :d]
    elseif kind === :da
        Symbol[:d, :a]
    elseif kind === :dd
        Symbol[:d, :d]
    else
        throw(ArgumentError("pairwise epistasis kind must be :aa, :ad, :da, or :dd; got :$kind"))
    end
    return EpistasisTerm(Int[l1, l2], modes, coefficient)
end

function EpistasisTerm(
        loci::AbstractVector{<:Integer}, coefficient::Real;
        modes::AbstractVector{Symbol} = fill(:a, length(loci))
    )
    return EpistasisTerm(loci, modes, coefficient)
end

"""
    EpistasisArchitecture(terms::AbstractVector{EpistasisTerm}; additive=nothing, tol=0.0)

Collection of pairwise and/or higher-order [`EpistasisTerm`](@ref) interactions evaluated
on phased diploid/haploid genomes or biallelic dosage matrices.
"""
struct EpistasisArchitecture
    terms::Vector{EpistasisTerm}
    additive::Union{Nothing, Vector{Float64}}
    tol::Float64
    function EpistasisArchitecture(
            terms::AbstractVector{EpistasisTerm};
            additive::Union{Nothing, AbstractVector{<:Real}} = nothing,
            tol::Real = 0.0
        )
        t = Float64(tol)
        (isfinite(t) && t >= 0.0) ||
            throw(ArgumentError("tol must be finite and non-negative, got $tol"))
        a = if additive === nothing
            nothing
        else
            av = Float64.(additive)
            all(isfinite, av) || throw(ArgumentError("additive effects must be finite"))
            av
        end
        return new(collect(EpistasisTerm, terms), a, t)
    end
end

"""
    TraitArchitecture(; additive=nothing, dominance=nothing, epistasis=nothing,
                      mode=:deviation, tol=0.0)

Combined quantitative trait architecture integrating optional additive locus effects,
locus-level [`DominanceArchitecture`](@ref), and [`EpistasisArchitecture`](@ref).

`dominance` may be `nothing`, a `DominanceArchitecture`, or a `Vector{<:Real}` of locus
dominance values. `epistasis` may be `nothing`, an `EpistasisArchitecture`, or a
`Vector{EpistasisTerm}`.
"""
struct TraitArchitecture
    additive::Union{Nothing, Vector{Float64}}
    dominance::Union{Nothing, DominanceArchitecture}
    epistasis::Union{Nothing, EpistasisArchitecture}
end

function TraitArchitecture(;
        additive::Union{Nothing, AbstractVector{<:Real}} = nothing,
        dominance::Union{
            Nothing, DominanceArchitecture,
            AbstractVector{<:Real},
        } = nothing,
        epistasis::Union{
            Nothing, EpistasisArchitecture,
            AbstractVector{EpistasisTerm},
        } = nothing,
        mode::Symbol = :deviation, tol::Real = 0.0
    )
    a = if additive === nothing
        dominance isa DominanceArchitecture ? dominance.additive :
            (epistasis isa EpistasisArchitecture ? epistasis.additive : nothing)
    else
        av = Float64.(additive)
        all(isfinite, av) || throw(ArgumentError("additive effects must be finite"))
        av
    end
    dom = if dominance === nothing
        nothing
    elseif dominance isa DominanceArchitecture
        dominance
    else
        DominanceArchitecture(dominance; additive = a, mode, tol)
    end
    epi = if epistasis === nothing
        nothing
    elseif epistasis isa EpistasisArchitecture
        epistasis
    else
        EpistasisArchitecture(epistasis; additive = nothing, tol)
    end
    return TraitArchitecture(a, dom, epi)
end

# Internal helpers for phased (L × P × N) arrays and biallelic dosage (L × N) matrices.
function _additive_values_phased(
        G::AbstractArray{<:Real, 3},
        additive::Union{Nothing, Vector{Float64}}
    )
    L, P, N = size(G)
    if additive !== nothing
        length(additive) == L ||
            throw(ArgumentError("additive length ($(length(additive))) must match NoQTL ($L)"))
    end
    out = zeros(Float64, N)
    @inbounds for i in 1:N
        acc = 0.0
        for l in 1:L
            s = P == 2 ? (Float64(G[l, 1, i]) + Float64(G[l, 2, i])) : Float64(G[l, 1, i])
            acc += additive === nothing ? s : additive[l] * s
        end
        out[i] = acc
    end
    return out
end

function _additive_values_dosage(
        M::AbstractMatrix{<:Real},
        additive::Union{Nothing, Vector{Float64}}
    )
    L, N = size(M)
    if additive !== nothing
        length(additive) == L ||
            throw(ArgumentError("additive length ($(length(additive))) must match loci ($L)"))
    end
    out = zeros(Float64, N)
    @inbounds for i in 1:N
        acc = 0.0
        for l in 1:L
            x = Float64(M[l, i]) - 1.0
            acc += additive === nothing ? x : additive[l] * x
        end
        out[i] = acc
    end
    return out
end

"""
    dominance_deviation(G::AbstractArray{<:Real,3}, arch::DominanceArchitecture) -> Vector{Float64}
    dominance_deviation(M::AbstractMatrix{<:Real}, arch::DominanceArchitecture) -> Vector{Float64}
    dominance_deviation(w::World, arch::DominanceArchitecture) -> Vector{Float64}

Compute the per-individual sum of locus dominance deviations under `arch` for a phased
`(NoQTL, Ploidy, N)` genome array `G`, a biallelic `(NoQTL, N)` dosage matrix `M`
(entries in `{0, 1, 2}`), or the living population of a [`World`](@ref). Returns zeros for
haploid populations.
"""
function dominance_deviation(G::AbstractArray{<:Real, 3}, arch::DominanceArchitecture)
    L, P, N = size(G)
    length(arch.dominance) == L ||
        throw(ArgumentError("dominance length ($(length(arch.dominance))) must match NoQTL ($L)"))
    out = zeros(Float64, N)
    P == 2 || return out
    d = arch.dominance
    tol = arch.tol
    is_deg = arch.mode === :degree
    a = arch.additive
    @inbounds for i in 1:N
        acc = 0.0
        for l in 1:L
            dl = d[l]
            dl == 0.0 && continue
            diff = abs(Float64(G[l, 1, i]) - Float64(G[l, 2, i]))
            if diff > tol
                if is_deg
                    scale = a === nothing ? diff : abs(a[l]) * diff
                    acc += dl * scale
                else
                    acc += dl
                end
            end
        end
        out[i] = acc
    end
    return out
end

function dominance_deviation(M::AbstractMatrix{<:Real}, arch::DominanceArchitecture)
    L, N = size(M)
    length(arch.dominance) == L ||
        throw(ArgumentError("dominance length ($(length(arch.dominance))) must match loci ($L)"))
    out = zeros(Float64, N)
    d = arch.dominance
    a = arch.additive
    is_deg = arch.mode === :degree
    @inbounds for i in 1:N
        acc = 0.0
        for l in 1:L
            if M[l, i] == 1
                dl = d[l]
                if is_deg
                    acc += dl * (a === nothing ? 1.0 : abs(a[l]))
                else
                    acc += dl
                end
            end
        end
        out[i] = acc
    end
    return out
end

function dominance_deviation(w::World, arch::DominanceArchitecture)
    w.p.NoTraits == 1 ||
        throw(ArgumentError("dominance_deviation on World currently supports NoTraits == 1"))
    G = genomes(w)
    G isa Array{Float64, 3} ||
        throw(ArgumentError("dominance_deviation on World currently supports NoTraits == 1"))
    return dominance_deviation(G, arch)
end

"""
    epistasis_deviation(G::AbstractArray{<:Real,3}, arch::EpistasisArchitecture) -> Vector{Float64}
    epistasis_deviation(M::AbstractMatrix{<:Real}, arch::EpistasisArchitecture) -> Vector{Float64}
    epistasis_deviation(w::World, arch::EpistasisArchitecture) -> Vector{Float64}

Compute per-individual epistatic genotypic deviations across all [`EpistasisTerm`](@ref)s
in `arch` for a phased `(NoQTL, Ploidy, N)` genome array `G`, a biallelic `(NoQTL, N)`
dosage matrix `M`, or a [`World`](@ref).
"""
function epistasis_deviation(G::AbstractArray{<:Real, 3}, arch::EpistasisArchitecture)
    L, P, N = size(G)
    for term in arch.terms
        all(l -> 1 <= l <= L, term.loci) ||
            throw(ArgumentError("epistasis term references locus outside 1:$L: $(term.loci)"))
    end
    out = zeros(Float64, N)
    isempty(arch.terms) && return out
    tol = arch.tol
    a = arch.additive
    @inbounds for i in 1:N
        acc = 0.0
        for term in arch.terms
            prod_val = term.coefficient
            for k in eachindex(term.loci)
                l = term.loci[k]
                if term.modes[k] === :a
                    s = P == 2 ? (Float64(G[l, 1, i]) + Float64(G[l, 2, i])) :
                        Float64(G[l, 1, i])
                    prod_val *= (a === nothing ? s : a[l] * s)
                else
                    het = (P == 2 && abs(Float64(G[l, 1, i]) - Float64(G[l, 2, i])) > tol) ?
                        1.0 : 0.0
                    prod_val *= het
                end
                prod_val == 0.0 && break
            end
            acc += prod_val
        end
        out[i] = acc
    end
    return out
end

function epistasis_deviation(M::AbstractMatrix{<:Real}, arch::EpistasisArchitecture)
    L, N = size(M)
    for term in arch.terms
        all(l -> 1 <= l <= L, term.loci) ||
            throw(ArgumentError("epistasis term references locus outside 1:$L: $(term.loci)"))
    end
    out = zeros(Float64, N)
    isempty(arch.terms) && return out
    a = arch.additive
    @inbounds for i in 1:N
        acc = 0.0
        for term in arch.terms
            prod_val = term.coefficient
            for k in eachindex(term.loci)
                l = term.loci[k]
                if term.modes[k] === :a
                    x = Float64(M[l, i]) - 1.0
                    prod_val *= (a === nothing ? x : a[l] * x)
                else
                    prod_val *= (M[l, i] == 1 ? 1.0 : 0.0)
                end
                prod_val == 0.0 && break
            end
            acc += prod_val
        end
        out[i] = acc
    end
    return out
end

function epistasis_deviation(w::World, arch::EpistasisArchitecture)
    w.p.NoTraits == 1 ||
        throw(ArgumentError("epistasis_deviation on World currently supports NoTraits == 1"))
    G = genomes(w)
    G isa Array{Float64, 3} ||
        throw(ArgumentError("epistasis_deviation on World currently supports NoTraits == 1"))
    return epistasis_deviation(G, arch)
end

_as_trait_arch(a::TraitArchitecture) = a
_as_trait_arch(d::DominanceArchitecture) = TraitArchitecture(d.additive, d, nothing)
_as_trait_arch(e::EpistasisArchitecture) = TraitArchitecture(e.additive, nothing, e)

"""
    decompose_genetic_values(pop, arch) -> (; total, additive, dominance, epistasis)

Decompose per-individual genotypic values of `pop` (a [`World`](@ref), phased genome array
`(NoQTL, Ploidy, N)`, or biallelic dosage matrix `(NoQTL, N)`) under `arch`
([`DominanceArchitecture`](@ref), [`EpistasisArchitecture`](@ref), or
[`TraitArchitecture`](@ref)) into raw additive, dominance, epistatic, and total components.
"""
function decompose_genetic_values(
        G::AbstractArray{<:Real, 3},
        arch::Union{
            DominanceArchitecture, EpistasisArchitecture,
            TraitArchitecture,
        }
    )
    ta = _as_trait_arch(arch)
    N = size(G, 3)
    add = _additive_values_phased(G, ta.additive)
    dom = ta.dominance === nothing ? zeros(Float64, N) :
        dominance_deviation(G, ta.dominance)
    epi = ta.epistasis === nothing ? zeros(Float64, N) :
        epistasis_deviation(G, ta.epistasis)
    tot = add .+ dom .+ epi
    return (; total = tot, additive = add, dominance = dom, epistasis = epi)
end

function decompose_genetic_values(
        M::AbstractMatrix{<:Real},
        arch::Union{
            DominanceArchitecture, EpistasisArchitecture,
            TraitArchitecture,
        }
    )
    ta = _as_trait_arch(arch)
    N = size(M, 2)
    add = _additive_values_dosage(M, ta.additive)
    dom = ta.dominance === nothing ? zeros(Float64, N) :
        dominance_deviation(M, ta.dominance)
    epi = ta.epistasis === nothing ? zeros(Float64, N) :
        epistasis_deviation(M, ta.epistasis)
    tot = add .+ dom .+ epi
    return (; total = tot, additive = add, dominance = dom, epistasis = epi)
end

function decompose_genetic_values(
        w::World,
        arch::Union{
            DominanceArchitecture, EpistasisArchitecture,
            TraitArchitecture,
        }
    )
    w.p.NoTraits == 1 ||
        throw(ArgumentError("decompose_genetic_values on World currently supports NoTraits == 1"))
    G = genomes(w)
    G isa Array{Float64, 3} ||
        throw(ArgumentError("decompose_genetic_values on World currently supports NoTraits == 1"))
    return decompose_genetic_values(G, arch)
end

"""
    genetic_values(pop, arch) -> Vector{Float64}

Total genotypic values ``g_i = g_{A,i} + g_{D,i} + g_{I,i}`` for each individual in `pop`
under non-additive architecture `arch` ([`DominanceArchitecture`](@ref),
[`EpistasisArchitecture`](@ref), or [`TraitArchitecture`](@ref)).
"""
function genetic_values(
        pop,
        arch::Union{
            DominanceArchitecture, EpistasisArchitecture,
            TraitArchitecture,
        }
    )
    return decompose_genetic_values(pop, arch).total
end

"""
    genetic_variance_components(pop, arch; corrected=false) -> (; VG, VA, VD, VI)

Orthogonal statistical variance-component decomposition (Falconer & Mackay / Cockerham
least-squares projection) of total genotypic variance ``V_G = V_A + V_D + V_I`` into
additive breeding-value variance ``V_A``, dominance variance ``V_D``, and epistatic
interaction variance ``V_I``.

`corrected = false` (default) uses population divisor ``N`` (exact match to analytical
Hardy–Weinberg formulas ``V_A = 2pq[a + d(q - p)]^2``, ``V_D = (2pqd)^2``); set
`corrected = true` for sample variance divisor ``N - 1``.
"""
function genetic_variance_components(
        pop,
        arch::Union{
            DominanceArchitecture,
            EpistasisArchitecture, TraitArchitecture,
        };
        corrected::Bool = false
    )
    g = genetic_values(pop, arch)
    N = length(g)
    N <= 1 && return (; VG = 0.0, VA = 0.0, VD = 0.0, VI = 0.0)
    ta = _as_trait_arch(arch)
    tol = ta.dominance !== nothing ? ta.dominance.tol :
        (ta.epistasis !== nothing ? ta.epistasis.tol : 0.0)

    # Build locus additive design X_A (N × L) and dominance indicator design X_D (N × L)
    if pop isa World
        G = genomes(pop)
        L, P, _ = size(G)
        X_A = Matrix{Float64}(undef, N, L)
        X_D = Matrix{Float64}(undef, N, L)
        @inbounds for i in 1:N, l in 1:L
            X_A[i, l] = P == 2 ? (G[l, 1, i] + G[l, 2, i]) : G[l, 1, i]
            X_D[i, l] = (P == 2 && abs(G[l, 1, i] - G[l, 2, i]) > tol) ? 1.0 : 0.0
        end
    elseif pop isa AbstractArray{<:Real, 3}
        L, P, _ = size(pop)
        X_A = Matrix{Float64}(undef, N, L)
        X_D = Matrix{Float64}(undef, N, L)
        @inbounds for i in 1:N, l in 1:L
            X_A[i, l] = P == 2 ? (Float64(pop[l, 1, i]) + Float64(pop[l, 2, i])) :
                Float64(pop[l, 1, i])
            X_D[i, l] = (
                    P == 2 &&
                    abs(Float64(pop[l, 1, i]) - Float64(pop[l, 2, i])) > tol
                ) ? 1.0 :
                0.0
        end
    elseif pop isa AbstractMatrix{<:Real}
        L = size(pop, 1)
        X_A = Matrix{Float64}(undef, N, L)
        X_D = Matrix{Float64}(undef, N, L)
        @inbounds for i in 1:N, l in 1:L
            X_A[i, l] = Float64(pop[l, i]) - 1.0
            X_D[i, l] = pop[l, i] == 1 ? 1.0 : 0.0
        end
    else
        throw(ArgumentError("unsupported population type $(typeof(pop))"))
    end

    g_c = g .- mean(g)
    denom = corrected ? Float64(N - 1) : Float64(N)
    VG = dot(g_c, g_c) / denom

    # Center columns of X_A and X_D so intercept is orthogonal
    for col in axes(X_A, 2)
        m = mean(@view X_A[:, col])
        @view(X_A[:, col]) .-= m
    end
    for col in axes(X_D, 2)
        m = mean(@view X_D[:, col])
        @view(X_D[:, col]) .-= m
    end

    # Minimum-norm least-squares projection onto additive space: g_A = X_A * β_A
    β_A = X_A \ g_c
    g_A = X_A * β_A
    VA = dot(g_A, g_A) / denom

    # Projection onto additive + single-locus dominance space: g_{AD} = [X_A X_D] * β_{AD}
    X_AD = hcat(X_A, X_D)
    β_AD = X_AD \ g_c
    g_AD = X_AD * β_AD
    V_AD = dot(g_AD, g_AD) / denom

    VD = max(0.0, V_AD - VA)
    VI = max(0.0, VG - V_AD)
    return (; VG, VA, VD, VI)
end

"""
    develop!(w::World, arch::Union{DominanceArchitecture,EpistasisArchitecture,TraitArchitecture})

Compute non-additive genotypes (additive + dominance + epistasis) and phenotypes
`w.phenotype[i] = w.genotype[i] + w.env[i]` for individuals `1:w.N` of `w` under `arch`.
The 1-argument additive `develop!(w)` is completely unchanged.
"""
function develop!(
        w::World,
        arch::Union{
            DominanceArchitecture, EpistasisArchitecture,
            TraitArchitecture,
        }
    )
    w.p.NoTraits == 1 ||
        throw(ArgumentError("non-additive develop! currently supports NoTraits == 1"))
    g = genetic_values(w, arch)
    @inbounds for i in 1:w.N
        w.genotype[i] = g[i]
        w.phenotype[i] = g[i] + w.env[i]
    end
    w.plastic = 0.0
    return w
end
