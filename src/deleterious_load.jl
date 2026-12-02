# Deleterious recessive load, individual fitness multipliers, realised & masked genetic
# load (Morton-Crow-Muller / Bertorelle et al. 2022 lethal equivalents B), observed and
# expected heterozygosity, molecular & pedigree inbreeding coefficients F, and inbreeding
# depression δ(F) = 1 - exp(-B F).

"""
    DeleteriousLoadSpec(s::AbstractVector{<:Real}, h::AbstractVector{<:Real};
                        mutation_rate=1e-4, recomb_mean=1.0,
                        loci=nothing, allele_threshold=0.0)
    DeleteriousLoadSpec(n_loci::Integer; s=0.05, h=0.05,
                        mutation_rate=1e-4, recomb_mean=1.0)

Specification of `L` deleterious recessive loci with per-locus selection coefficients
``s_l \\in [0, 1]`` and dominance coefficients ``h_l \\in [0, 0.5]`` (where ``h_l = 0`` is
completely recessive and ``h_l = 0.5`` is additive).

Individual multiplicative fitness is
```math
w_i = \\prod_{l=1}^L (1 - h_l s_l)^{\\text{het}_{l,i}} (1 - s_l)^{\\text{hom}_{l,i}}.
```
`recomb_mean = Inf` denotes freely recombining (unlinked) loci; finite `recomb_mean >= 0`
draws `Poisson(recomb_mean)` crossovers per gamete.
"""
struct DeleteriousLoadSpec
    s::Vector{Float64}
    h::Vector{Float64}
    mutation_rate::Float64
    recomb_mean::Float64
    loci::Union{Nothing, Vector{Int}}
    allele_threshold::Float64
    function DeleteriousLoadSpec(
            s::AbstractVector{<:Real}, h::AbstractVector{<:Real};
            mutation_rate::Real = 1.0e-4, recomb_mean::Real = 1.0,
            loci::Union{Nothing, AbstractVector{<:Integer}} = nothing,
            allele_threshold::Real = 0.0
        )
        isempty(s) &&
            throw(ArgumentError("DeleteriousLoadSpec requires at least one locus"))
        length(s) == length(h) ||
            throw(ArgumentError("s length ($(length(s))) must match h length ($(length(h)))"))
        sv = Float64.(s)
        hv = Float64.(h)
        all(x -> isfinite(x) && 0.0 <= x <= 1.0, sv) ||
            throw(ArgumentError("selection coefficients s must lie in [0, 1]"))
        all(x -> isfinite(x) && 0.0 <= x <= 0.5, hv) ||
            throw(ArgumentError("dominance coefficients h must lie in [0, 0.5]"))
        mu = Float64(mutation_rate)
        (isfinite(mu) && mu >= 0.0) ||
            throw(ArgumentError("mutation_rate must be finite and non-negative, got $mutation_rate"))
        rm = Float64(recomb_mean)
        (!isnan(rm) && rm >= 0.0) ||
            throw(ArgumentError("recomb_mean must be non-negative (or Inf), got $recomb_mean"))
        ls = if loci === nothing
            nothing
        else
            lv = Int.(loci)
            length(lv) == length(sv) ||
                throw(ArgumentError("loci length ($(length(lv))) must match s length ($(length(sv)))"))
            all(>=(1), lv) || throw(ArgumentError("loci indices must be >= 1"))
            lv
        end
        th = Float64(allele_threshold)
        (isfinite(th) && th >= 0.0) ||
            throw(ArgumentError("allele_threshold must be finite and non-negative"))
        return new(sv, hv, mu, rm, ls, th)
    end
end

function DeleteriousLoadSpec(
        n_loci::Integer; s::Real = 0.05, h::Real = 0.05,
        mutation_rate::Real = 1.0e-4, recomb_mean::Real = 1.0
    )
    L = Int(n_loci)
    L >= 1 || throw(ArgumentError("n_loci must be >= 1, got $n_loci"))
    return DeleteriousLoadSpec(
        fill(Float64(s), L), fill(Float64(h), L); mutation_rate,
        recomb_mean
    )
end

"""
    DeleteriousLoadState

Mutable diploid population state carrying phased deleterious recessive haplotypes
`hap::Array{UInt8,3}` (`L × 2 × capacity`, `0x00` wild-type and `0x01` deleterious), a
double buffer `shap` for offspring generation, current population size `N`, and reference
founder heterozygosity `founder_het`. Construct via [`init_deleterious_load`](@ref).
"""
mutable struct DeleteriousLoadState
    spec::DeleteriousLoadSpec
    hap::Array{UInt8, 3}
    shap::Array{UInt8, 3}
    N::Int
    founder_het::Float64
end

"""
    init_deleterious_load(spec::DeleteriousLoadSpec, N::Integer, rng::AbstractRNG;
                          capacity=N, freqs=nothing, target_B=nothing) -> DeleteriousLoadState

Initialise a diploid [`DeleteriousLoadState`](@ref) of `N` individuals (buffer capacity
`capacity >= N`).

- If `freqs` (scalar or length-`L` vector in `[0, 1]`) is supplied, each haplotype copy is
  drawn independently as `Bernoulli(freqs[l])`.
- Else if `target_B` (non-negative haploid lethal equivalents ``B``) is supplied, solves
  for uniform allele frequency ``q \\in [0, 0.5]`` matching
  ``\\sum_l q(1 - q) s_l (1 - 2 h_l) = B``.
- Otherwise draws from deterministic mutation–selection equilibrium
  ``q_l \\approx \\mu / (h_l s_l)`` (or ``\\sqrt{\\mu / s_l}`` when ``h_l = 0``).
"""
function init_deleterious_load(
        spec::DeleteriousLoadSpec, N::Integer,
        rng::AbstractRNG = Xoshiro(1); capacity::Integer = N,
        freqs::Union{Nothing, Real, AbstractVector{<:Real}} = nothing,
        target_B::Union{Nothing, Real} = nothing
    )
    n = Int(N)
    cap = Int(capacity)
    n >= 1 || throw(ArgumentError("N must be >= 1, got $N"))
    cap >= n || throw(ArgumentError("capacity ($cap) must be >= N ($n)"))
    L = length(spec.s)
    qs = Vector{Float64}(undef, L)
    if freqs !== nothing
        if freqs isa Real
            qf = Float64(freqs)
            (isfinite(qf) && 0.0 <= qf <= 1.0) ||
                throw(ArgumentError("freqs must lie in [0, 1], got $freqs"))
            fill!(qs, qf)
        else
            length(freqs) == L ||
                throw(ArgumentError("freqs length ($(length(freqs))) must match n_loci ($L)"))
            for l in 1:L
                qf = Float64(freqs[l])
                (isfinite(qf) && 0.0 <= qf <= 1.0) ||
                    throw(ArgumentError("every entry of freqs must lie in [0, 1]"))
                qs[l] = qf
            end
        end
    elseif target_B !== nothing
        tb = Float64(target_B)
        (isfinite(tb) && tb >= 0.0) ||
            throw(ArgumentError("target_B must be finite and non-negative, got $target_B"))
        C = sum(spec.s[l] * (1.0 - 2.0 * spec.h[l]) for l in 1:L)
        if tb == 0.0 || C <= 0.0
            fill!(qs, 0.0)
        else
            r = tb / C
            q_uni = r >= 0.25 ? 0.5 : 0.5 * (1.0 - sqrt(1.0 - 4.0 * r))
            fill!(qs, q_uni)
        end
    else
        mu = spec.mutation_rate
        for l in 1:L
            sl, hl = spec.s[l], spec.h[l]
            if sl <= 0.0 || mu <= 0.0
                qs[l] = 0.0
            elseif hl > 0.0
                qs[l] = min(0.4, mu / (hl * sl))
            else
                qs[l] = min(0.4, sqrt(mu / sl))
            end
        end
    end

    hap = zeros(UInt8, L, 2, cap)
    @inbounds for i in 1:n, c in 1:2, l in 1:L
        if rand(rng) < qs[l]
            hap[l, c, i] = 0x01
        end
    end
    st = DeleteriousLoadState(spec, hap, zeros(UInt8, L, 2, cap), n, 0.0)
    st.founder_het = observed_heterozygosity(st)
    return st
end

function Base.copy(st::DeleteriousLoadState)
    return DeleteriousLoadState(st.spec, copy(st.hap), copy(st.shap), st.N, st.founder_het)
end

# Extract dosage (0, 1, 2) matrix from World under a DeleteriousLoadSpec.
function _world_deleterious_dosage(spec::DeleteriousLoadSpec, w::World)
    G = genomes(w)
    P = w.p.Ploidy
    P == 2 ||
        throw(ArgumentError("deleterious recessive load requires diploid World (Ploidy == 2)"))
    N = w.N
    loci = spec.loci === nothing ? collect(1:length(spec.s)) : spec.loci
    all(l -> 1 <= l <= w.p.NoQTL, loci) ||
        throw(ArgumentError("DeleteriousLoadSpec loci exceed World NoQTL ($(w.p.NoQTL))"))
    L = length(loci)
    th = spec.allele_threshold
    M = Matrix{UInt8}(undef, L, N)
    @inbounds for i in 1:N, (idx, l) in enumerate(loci)
        d1 = G[l, 1, i] < -th ? 0x01 : 0x00
        d2 = G[l, 2, i] < -th ? 0x01 : 0x00
        M[idx, i] = d1 + d2
    end
    return M
end

"""
    deleterious_fitness(spec::DeleteriousLoadSpec, pop) -> Vector{Float64}
    deleterious_fitness(state::DeleteriousLoadState) -> Vector{Float64}

Compute individual multiplicative fitness multipliers
``w_i = \\prod_l (1 - h_l s_l)^{\\text{het}} (1 - s_l)^{\\text{hom}}`` across all loci in
`spec` for a [`DeleteriousLoadState`](@ref), phased haplotype array `(L, 2, N)` (entries
`0`/`1`), dosage matrix `(L, N)` (entries `0`/`1`/`2`), or diploid [`World`](@ref).
"""
function deleterious_fitness(
        spec::DeleteriousLoadSpec, H::AbstractArray{<:Integer, 3};
        N::Int = size(H, 3)
    )
    L, P, cap = size(H)
    P == 2 || throw(ArgumentError("phased deleterious array must have ploidy 2, got $P"))
    length(spec.s) == L ||
        throw(ArgumentError("spec loci ($(length(spec.s))) must match array loci ($L)"))
    (0 <= N <= cap) || throw(BoundsError(H, (1, 1, N)))
    w = Vector{Float64}(undef, N)
    sv, hv = spec.s, spec.h
    @inbounds for i in 1:N
        wi = 1.0
        for l in 1:L
            g = Int(H[l, 1, i] != 0) + Int(H[l, 2, i] != 0)
            if g == 1
                wi *= (1.0 - hv[l] * sv[l])
            elseif g == 2
                wi *= (1.0 - sv[l])
            end
        end
        w[i] = wi
    end
    return w
end

function deleterious_fitness(spec::DeleteriousLoadSpec, M::AbstractMatrix{<:Integer})
    L, N = size(M)
    length(spec.s) == L ||
        throw(ArgumentError("spec loci ($(length(spec.s))) must match dosage loci ($L)"))
    w = Vector{Float64}(undef, N)
    sv, hv = spec.s, spec.h
    @inbounds for i in 1:N
        wi = 1.0
        for l in 1:L
            g = Int(M[l, i])
            if g == 1
                wi *= (1.0 - hv[l] * sv[l])
            elseif g == 2
                wi *= (1.0 - sv[l])
            elseif g != 0
                throw(ArgumentError("dosage entries must be 0, 1, or 2; got $g"))
            end
        end
        w[i] = wi
    end
    return w
end

function deleterious_fitness(st::DeleteriousLoadState)
    return deleterious_fitness(st.spec, st.hap; N = st.N)
end

function deleterious_fitness(spec::DeleteriousLoadSpec, st::DeleteriousLoadState)
    return deleterious_fitness(spec, st.hap; N = st.N)
end

function deleterious_fitness(spec::DeleteriousLoadSpec, w::World)
    return deleterious_fitness(spec, _world_deleterious_dosage(spec, w))
end

"""
    realized_load(spec::DeleteriousLoadSpec, pop; individual::Bool=false)
    realized_load(state::DeleteriousLoadState; individual::Bool=false)

Realised genetic load: individual load ``1 - w_i`` when `individual = true`, or population
realised load ``L_{\\text{real}} = 1 - \\bar{w}`` by default.
"""
function realized_load(spec::DeleteriousLoadSpec, pop; individual::Bool = false)
    w = deleterious_fitness(spec, pop)
    individual && return 1.0 .- w
    isempty(w) && return 0.0
    return 1.0 - mean(w)
end

function realized_load(st::DeleteriousLoadState; individual::Bool = false)
    return realized_load(st.spec, st; individual)
end

"""
    masked_load(spec::DeleteriousLoadSpec, pop; individual::Bool=false, expected::Bool=false)
    masked_load(state::DeleteriousLoadState; individual::Bool=false, expected::Bool=false)

Masked (inbreeding) load ``B`` (haploid lethal equivalents, the exact exponential slope in
``\\delta(F) = 1 - \\exp(-B F)``; diploid lethal equivalents equal ``2 B``):

- `individual = true`: per-individual masked load
  ``B_i = \\frac{1}{2} \\sum_{l \\in \\text{het}(i)} (1 - 2 h_l) s_l`` (Bertorelle et al.
  2022).
- `individual = false, expected = false` (default): population mean empirical masked load
  ``\\bar{B} = \\frac{1}{2} \\sum_l H_{o,l} (1 - 2 h_l) s_l``.
- `individual = false, expected = true`: Hardy–Weinberg inbreeding load
  ``B_{\\text{HWE}} = \\sum_l p_l q_l (1 - 2 h_l) s_l`` (Morton–Crow–Muller 1956).
"""
function masked_load(
        spec::DeleteriousLoadSpec, H::AbstractArray{<:Integer, 3};
        N::Int = size(H, 3), individual::Bool = false, expected::Bool = false
    )
    L, P, _ = size(H)
    P == 2 || throw(ArgumentError("masked_load requires diploid genomes (Ploidy == 2)"))
    length(spec.s) == L ||
        throw(ArgumentError("spec loci ($(length(spec.s))) must match array loci ($L)"))
    sv, hv = spec.s, spec.h
    if individual
        out = zeros(Float64, N)
        @inbounds for i in 1:N
            acc = 0.0
            for l in 1:L
                g = Int(H[l, 1, i] != 0) + Int(H[l, 2, i] != 0)
                if g == 1
                    acc += 0.5 * (1.0 - 2.0 * hv[l]) * sv[l]
                end
            end
            out[i] = acc
        end
        return out
    end
    N == 0 && return 0.0
    if expected
        B = 0.0
        inv_2N = 1.0 / (2.0 * N)
        @inbounds for l in 1:L
            cnt = 0
            for i in 1:N
                cnt += Int(H[l, 1, i] != 0) + Int(H[l, 2, i] != 0)
            end
            q = cnt * inv_2N
            B += q * (1.0 - q) * (1.0 - 2.0 * hv[l]) * sv[l]
        end
        return B
    end
    B = 0.0
    inv_N = 1.0 / N
    @inbounds for l in 1:L
        hets = 0
        for i in 1:N
            hets += Int((H[l, 1, i] != 0) != (H[l, 2, i] != 0))
        end
        B += 0.5 * (hets * inv_N) * (1.0 - 2.0 * hv[l]) * sv[l]
    end
    return B
end

function masked_load(
        spec::DeleteriousLoadSpec, M::AbstractMatrix{<:Integer};
        individual::Bool = false, expected::Bool = false
    )
    L, N = size(M)
    length(spec.s) == L ||
        throw(ArgumentError("spec loci ($(length(spec.s))) must match dosage loci ($L)"))
    sv, hv = spec.s, spec.h
    if individual
        out = zeros(Float64, N)
        @inbounds for i in 1:N
            acc = 0.0
            for l in 1:L
                if M[l, i] == 1
                    acc += 0.5 * (1.0 - 2.0 * hv[l]) * sv[l]
                end
            end
            out[i] = acc
        end
        return out
    end
    N == 0 && return 0.0
    if expected
        B = 0.0
        inv_2N = 1.0 / (2.0 * N)
        @inbounds for l in 1:L
            cnt = 0
            for i in 1:N
                cnt += Int(M[l, i])
            end
            q = cnt * inv_2N
            B += q * (1.0 - q) * (1.0 - 2.0 * hv[l]) * sv[l]
        end
        return B
    end
    B = 0.0
    inv_N = 1.0 / N
    @inbounds for l in 1:L
        hets = 0
        for i in 1:N
            hets += Int(M[l, i] == 1)
        end
        B += 0.5 * (hets * inv_N) * (1.0 - 2.0 * hv[l]) * sv[l]
    end
    return B
end

function masked_load(st::DeleteriousLoadState; individual::Bool = false, expected::Bool = false)
    return masked_load(st.spec, st.hap; N = st.N, individual, expected)
end

function masked_load(
        spec::DeleteriousLoadSpec, st::DeleteriousLoadState;
        individual::Bool = false, expected::Bool = false
    )
    return masked_load(spec, st.hap; N = st.N, individual, expected)
end

function masked_load(
        spec::DeleteriousLoadSpec, w::World; individual::Bool = false,
        expected::Bool = false
    )
    return masked_load(spec, _world_deleterious_dosage(spec, w); individual, expected)
end

"""
    observed_heterozygosity(pop; per_locus::Bool=false, tol::Real=0.0)

Mean observed heterozygosity ``H_o`` (or per-locus vector when `per_locus = true`) across
diploid individuals in a [`DeleteriousLoadState`](@ref), phased array `(L, 2, N)`,
biallelic dosage matrix `(L, N)`, or diploid [`World`](@ref).
"""
function observed_heterozygosity(
        H::AbstractArray{<:Real, 3}; N::Int = size(H, 3),
        per_locus::Bool = false, tol::Real = 0.0
    )
    L, P, _ = size(H)
    P == 2 || throw(ArgumentError("observed_heterozygosity requires diploid genomes"))
    N == 0 && return per_locus ? zeros(Float64, L) : 0.0
    t = Float64(tol)
    ho = Vector{Float64}(undef, L)
    inv_N = 1.0 / N
    @inbounds for l in 1:L
        hets = 0
        for i in 1:N
            hets += Int(abs(Float64(H[l, 1, i]) - Float64(H[l, 2, i])) > t)
        end
        ho[l] = hets * inv_N
    end
    return per_locus ? ho : mean(ho)
end

function observed_heterozygosity(M::AbstractMatrix{<:Integer}; per_locus::Bool = false)
    L, N = size(M)
    N == 0 && return per_locus ? zeros(Float64, L) : 0.0
    ho = Vector{Float64}(undef, L)
    inv_N = 1.0 / N
    @inbounds for l in 1:L
        hets = 0
        for i in 1:N
            hets += Int(M[l, i] == 1)
        end
        ho[l] = hets * inv_N
    end
    return per_locus ? ho : mean(ho)
end

function observed_heterozygosity(st::DeleteriousLoadState; per_locus::Bool = false)
    return observed_heterozygosity(st.hap; N = st.N, per_locus, tol = 0.0)
end

function observed_heterozygosity(w::World; per_locus::Bool = false, tol::Real = 0.0)
    w.p.Ploidy == 2 ||
        throw(ArgumentError("observed_heterozygosity requires diploid World (Ploidy == 2)"))
    w.p.NoTraits == 1 ||
        throw(ArgumentError("observed_heterozygosity on World currently supports NoTraits == 1"))
    G = genomes(w)
    G isa Array{Float64, 3} ||
        throw(ArgumentError("observed_heterozygosity on World currently supports NoTraits == 1"))
    return observed_heterozygosity(G; N = w.N, per_locus, tol)
end

"""
    expected_heterozygosity(pop; per_locus::Bool=false)

Expected Hardy–Weinberg heterozygosity ``H_e`` (``2 p_l q_l`` for biallelic loci, or
``1 - \\sum_a p_{l,a}^2`` for multi-allelic continuous `World` loci) across loci.
"""
function expected_heterozygosity(
        H::AbstractArray{<:Integer, 3}; N::Int = size(H, 3),
        per_locus::Bool = false
    )
    L, P, _ = size(H)
    P == 2 || throw(ArgumentError("expected_heterozygosity requires diploid genomes"))
    N == 0 && return per_locus ? zeros(Float64, L) : 0.0
    he = Vector{Float64}(undef, L)
    inv_2N = 1.0 / (2.0 * N)
    @inbounds for l in 1:L
        cnt = 0
        for i in 1:N
            cnt += Int(H[l, 1, i] != 0) + Int(H[l, 2, i] != 0)
        end
        q = cnt * inv_2N
        he[l] = 2.0 * q * (1.0 - q)
    end
    return per_locus ? he : mean(he)
end

function expected_heterozygosity(M::AbstractMatrix{<:Integer}; per_locus::Bool = false)
    L, N = size(M)
    N == 0 && return per_locus ? zeros(Float64, L) : 0.0
    he = Vector{Float64}(undef, L)
    inv_2N = 1.0 / (2.0 * N)
    @inbounds for l in 1:L
        cnt = 0
        for i in 1:N
            cnt += Int(M[l, i])
        end
        q = cnt * inv_2N
        he[l] = 2.0 * q * (1.0 - q)
    end
    return per_locus ? he : mean(he)
end

function expected_heterozygosity(st::DeleteriousLoadState; per_locus::Bool = false)
    return expected_heterozygosity(st.hap; N = st.N, per_locus)
end

function expected_heterozygosity(w::World; per_locus::Bool = false)
    w.p.Ploidy == 2 ||
        throw(ArgumentError("expected_heterozygosity requires diploid World (Ploidy == 2)"))
    w.p.NoTraits == 1 ||
        throw(ArgumentError("expected_heterozygosity on World currently supports NoTraits == 1"))
    G = genomes(w)
    L, _, N = size(G)
    N == 0 && return per_locus ? zeros(Float64, L) : 0.0
    he = Vector{Float64}(undef, L)
    inv_2N = 1.0 / (2.0 * N)
    counts = Dict{Float64, Int}()
    for l in 1:L
        empty!(counts)
        @inbounds for i in 1:N, c in 1:2
            v = G[l, c, i]
            counts[v] = get(counts, v, 0) + 1
        end
        sum_p2 = 0.0
        for cnt in values(counts)
            p = cnt * inv_2N
            sum_p2 += p * p
        end
        he[l] = max(0.0, 1.0 - sum_p2)
    end
    return per_locus ? he : mean(he)
end

# Exact Wright–Malécot tabular coancestry from chronological parent vectors p1, p2.
function _tabular_kinship(p1::AbstractVector{<:Integer}, p2::AbstractVector{<:Integer})
    n = length(p1)
    length(p2) == n || throw(ArgumentError("p1 and p2 must have equal length"))
    Φ = zeros(Float64, n, n)
    @inbounds for i in 1:n
        a = Int(p1[i])
        b = Int(p2[i])
        (0 <= a < i && 0 <= b < i) ||
            throw(ArgumentError("parent indices must precede offspring index $i (got $a, $b)"))
        for j in 1:(i - 1)
            fa = a == 0 ? 0.0 : Φ[a, j]
            fb = b == 0 ? 0.0 : Φ[b, j]
            v = 0.5 * (fa + fb)
            Φ[i, j] = v
            Φ[j, i] = v
        end
        fab = (a == 0 || b == 0) ? 0.0 : Φ[a, b]
        Φ[i, i] = 0.5 * (1.0 + fab)
    end
    return Φ
end

"""
    inbreeding_coefficient(pop; reference=:expected, H0=nothing, individual=false, method=:auto)

Compute pedigree or molecular inbreeding coefficient ``F``:

- On a [`Pedigree`](@ref) (or parent vectors `(p1, p2)`): exact Wright–Malécot pedigree
  inbreeding ``F_i = \\Phi(p_{1,i}, p_{2,i})`` (vector across `individuals` when
  `individual = true`, or mean when `individual = false`).
- On a [`DeleteriousLoadState`](@ref), phased haplotype array `(L, 2, N)`, or biallelic
  dosage matrix `(L, N)`:
  - `reference = :expected` (default): molecular Wright ``F_{\\text{IS}} = 1 - H_o / H_e``
    (returns `0.0` if ``H_e == 0``).
  - `reference = :founder` (or explicit `H0 > 0`): drift + non-random mating inbreeding
    ``F = \\operatorname{clamp}(1 - H_o / H_0, 0, 1)``.
- On a diploid [`World`](@ref):
  - `method = :pedigree` (or `:auto` when recording a pedigree): exact pedigree ``F`` of
    the current living adults.
  - `method = :blocks` (or `:auto` without pedigree): block-IBD individual autozygosity
    `ibd_sharing(w).ind[1]`.
  - `method = :molecular`: molecular ``1 - H_o / H_e`` (or ``1 - H_o / H_0`` if `H0` given).
"""
function inbreeding_coefficient(
        ped::Pedigree;
        individuals::Union{Nothing, AbstractVector{<:Integer}} = nothing,
        individual::Bool = false
    )
    Φ = _tabular_kinship(ped.ind_p1, ped.ind_p2)
    inds = individuals === nothing ? collect(1:length(ped.ind_p1)) : Int.(individuals)
    Fvec = Float64[2.0 * Φ[i, i] - 1.0 for i in inds]
    return individual ? Fvec : (isempty(Fvec) ? 0.0 : mean(Fvec))
end

function inbreeding_coefficient(
        p1::AbstractVector{<:Integer},
        p2::AbstractVector{<:Integer}; individual::Bool = true
    )
    Φ = _tabular_kinship(p1, p2)
    Fvec = Float64[2.0 * Φ[i, i] - 1.0 for i in axes(Φ, 1)]
    return individual ? Fvec : (isempty(Fvec) ? 0.0 : mean(Fvec))
end

function inbreeding_coefficient(
        st::DeleteriousLoadState; reference::Symbol = :expected,
        H0::Union{Nothing, Real} = nothing, individual::Bool = false
    )
    ref_h = if H0 !== nothing
        Float64(H0)
    elseif reference === :founder
        st.founder_het
    elseif reference === :expected
        expected_heterozygosity(st)
    else
        throw(ArgumentError("reference must be :expected or :founder, got :$reference"))
    end
    if individual
        L, N = size(st.hap, 1), st.N
        out = Vector{Float64}(undef, N)
        @inbounds for i in 1:N
            hets = 0
            for l in 1:L
                hets += Int((st.hap[l, 1, i] != 0) != (st.hap[l, 2, i] != 0))
            end
            hi = hets / L
            out[i] = ref_h > 0.0 ? (1.0 - hi / ref_h) : 0.0
        end
        return out
    end
    ho = observed_heterozygosity(st)
    if reference === :founder || H0 !== nothing
        return ref_h > 0.0 ? clamp(1.0 - ho / ref_h, 0.0, 1.0) : 0.0
    end
    return ref_h > 0.0 ? (1.0 - ho / ref_h) : 0.0
end

function inbreeding_coefficient(
        M::AbstractMatrix{<:Integer};
        H0::Union{Nothing, Real} = nothing, individual::Bool = false
    )
    ref_h = H0 === nothing ? expected_heterozygosity(M) : Float64(H0)
    if individual
        L, N = size(M)
        out = Vector{Float64}(undef, N)
        @inbounds for i in 1:N
            hets = 0
            for l in 1:L
                hets += Int(M[l, i] == 1)
            end
            hi = hets / L
            out[i] = ref_h > 0.0 ? (1.0 - hi / ref_h) : 0.0
        end
        return out
    end
    ho = observed_heterozygosity(M)
    return ref_h > 0.0 ? (1.0 - ho / ref_h) : 0.0
end

function inbreeding_coefficient(
        H::AbstractArray{<:Integer, 3}; N::Int = size(H, 3),
        H0::Union{Nothing, Real} = nothing, individual::Bool = false
    )
    ref_h = H0 === nothing ? expected_heterozygosity(H; N) : Float64(H0)
    if individual
        L = size(H, 1)
        out = Vector{Float64}(undef, N)
        @inbounds for i in 1:N
            hets = 0
            for l in 1:L
                hets += Int((H[l, 1, i] != 0) != (H[l, 2, i] != 0))
            end
            hi = hets / L
            out[i] = ref_h > 0.0 ? (1.0 - hi / ref_h) : 0.0
        end
        return out
    end
    ho = observed_heterozygosity(H; N)
    return ref_h > 0.0 ? (1.0 - ho / ref_h) : 0.0
end

function inbreeding_coefficient(
        w::World; method::Symbol = :auto,
        H0::Union{Nothing, Real} = nothing, individual::Bool = false
    )
    w.p.Ploidy == 2 ||
        throw(ArgumentError("inbreeding_coefficient requires diploid World (Ploidy == 2)"))
    eff = if method === :auto
        w.anc !== nothing ? :pedigree : :blocks
    else
        method
    end
    if eff === :pedigree
        w.anc === nothing &&
            throw(ArgumentError("method = :pedigree requires a recorded pedigree (call record_pedigree! first)"))
        return inbreeding_coefficient(w.anc.ped; individuals = w.anc.inds[1:w.N], individual)
    elseif eff === :blocks
        if individual
            return Float64[ibd_fraction(w, i, 1, i, 2) for i in 1:w.N]
        end
        v = ibd_sharing(w).ind[1]
        return isnan(v) ? 0.0 : v
    elseif eff === :molecular
        ref_h = H0 === nothing ? expected_heterozygosity(w) : Float64(H0)
        if individual
            G = genomes(w)
            L, _, N = size(G)
            out = Vector{Float64}(undef, N)
            @inbounds for i in 1:N
                hets = 0
                for l in 1:L
                    hets += Int(G[l, 1, i] != G[l, 2, i])
                end
                out[i] = ref_h > 0.0 ? (1.0 - (hets / L) / ref_h) : 0.0
            end
            return out
        end
        ho = observed_heterozygosity(w)
        return ref_h > 0.0 ? (1.0 - ho / ref_h) : 0.0
    else
        throw(ArgumentError("method must be :auto, :pedigree, :blocks, or :molecular; got :$method"))
    end
end

"""
    inbreeding_depression(B::Real, F::Real) -> Float64
    inbreeding_depression(spec::DeleteriousLoadSpec, pop, F::Real) -> Float64
    inbreeding_depression(state::DeleteriousLoadState, F::Real) -> Float64

Inbreeding depression ``\\delta(F) = 1 - \\exp(-B F)`` for inbreeding load (haploid lethal
equivalents) ``B \\ge 0`` and inbreeding coefficient ``F \\in [0, 1]``.
"""
function inbreeding_depression(B::Real, F::Real)
    b = Float64(B)
    f = Float64(F)
    (isfinite(b) && b >= 0.0) ||
        throw(ArgumentError("B must be finite and non-negative, got $B"))
    (isfinite(f) && 0.0 <= f <= 1.0) ||
        throw(ArgumentError("F must lie in [0, 1], got $F"))
    return 1.0 - exp(-b * f)
end

function inbreeding_depression(spec::DeleteriousLoadSpec, pop, F::Real)
    return inbreeding_depression(masked_load(spec, pop; expected = true), F)
end

function inbreeding_depression(st::DeleteriousLoadState, F::Real)
    return inbreeding_depression(masked_load(st; expected = true), F)
end

# Generate one gamete into `dest[:, c, j]` from parent `par` of `src`.
function _load_gamete!(
        dest::Array{UInt8, 3}, c::Int, j::Int, src::Array{UInt8, 3}, par::Int,
        recomb_mean::Float64, rng::AbstractRNG, pts::Vector{Int}
    )
    L = size(src, 1)
    if isinf(recomb_mean)
        @inbounds for l in 1:L
            s = rand(rng, Bool) ? 1 : 2
            dest[l, c, j] = src[l, s, par]
        end
        return nothing
    end
    npts = recomb_mean == 0.0 ? 0 : rand(rng, Poisson(recomb_mean))
    if npts == 0 || npts >= L
        s = rand(rng, Bool) ? 1 : 2
        @inbounds for l in 1:L
            dest[l, c, j] = src[l, s, par]
        end
        return nothing
    end
    empty!(pts)
    while length(pts) < npts
        x = rand(rng, 1:(L - 1))
        x in pts || push!(pts, x)
    end
    sort!(pts)
    s = rand(rng, Bool) ? 1 : 2
    ip = 1
    @inbounds for l in 1:L
        dest[l, c, j] = src[l, s, par]
        if ip <= npts && l == pts[ip]
            s = 3 - s
            ip += 1
        end
    end
    return nothing
end

"""
    mutate_load!(state::DeleteriousLoadState, rng::AbstractRNG;
                 target::Symbol=:current, n::Int=state.N,
                 rate::Real=state.spec.mutation_rate) -> DeleteriousLoadState

Introduce `Poisson(L * rate)` forward deleterious mutations (`0x00 -> 0x01`) per gamete in
`state.hap` (`target = :current`) or `state.shap` (`target = :offspring`).
"""
function mutate_load!(
        st::DeleteriousLoadState, rng::AbstractRNG; target::Symbol = :current,
        n::Int = st.N, rate::Real = st.spec.mutation_rate
    )
    mu = Float64(rate)
    mu <= 0.0 && return st
    buf = target === :current ? st.hap :
        (
            target === :offspring ? st.shap :
            throw(ArgumentError("target must be :current or :offspring, got :$target"))
        )
    L = size(buf, 1)
    λ = L * mu
    @inbounds for j in 1:n, c in 1:2
        k = rand(rng, Poisson(λ))
        for _ in 1:k
            pos = rand(rng, 1:L)
            buf[pos, c, j] = 0x01
        end
    end
    return st
end

"""
    reproduce_load!(state::DeleteriousLoadState,
                    parents::AbstractVector{<:Tuple{Integer,Integer}},
                    rng::AbstractRNG; mutate::Bool=true) -> DeleteriousLoadState

Produce `length(parents)` diploid offspring into `state`'s double buffer from the explicit
parent index pairs `(p1, p2)` using Mendelian segregation and recombination
(`state.spec.recomb_mean`), optionally apply forward deleterious mutation, and swap buffers.
"""
function reproduce_load!(
        st::DeleteriousLoadState,
        parents::AbstractVector{<:Tuple{Integer, Integer}},
        rng::AbstractRNG; mutate::Bool = true
    )
    noff = length(parents)
    cap = size(st.hap, 3)
    noff <= cap ||
        throw(ArgumentError("number of offspring ($noff) exceeds DeleteriousLoadState capacity ($cap)"))
    pts = sizehint!(Int[], 16)
    rm = st.spec.recomb_mean
    for (j, (p1, p2)) in enumerate(parents)
        (1 <= p1 <= st.N && 1 <= p2 <= st.N) ||
            throw(BoundsError(st.hap, (1, 1, max(p1, p2))))
        _load_gamete!(st.shap, 1, j, st.hap, Int(p1), rm, rng, pts)
        _load_gamete!(st.shap, 2, j, st.hap, Int(p2), rm, rng, pts)
    end
    if mutate && st.spec.mutation_rate > 0.0
        mutate_load!(st, rng; target = :offspring, n = noff)
    end
    st.hap, st.shap = st.shap, st.hap
    st.N = noff
    return st
end
