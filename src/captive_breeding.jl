# Coancestry / kinship matrices (pedigree, block-IBD, molecular IBS, VanRaden genomic),
# mean kinship (Ballou & Lacy 1995), minimum-kinship captive breeding mate pairing
# (exact Hungarian bipartite matching under sex constraints, greedy + 2-opt matching for
# unsexed populations, avoiding selfing and close kin with contribution balancing), and
# `breed_minimum_kinship!`.

# ==============================================================================
# 1. Kinship / Coancestry Matrix & Mean Kinship
# ==============================================================================

"""
    kinship_matrix(ped::Pedigree; individuals=nothing) -> Matrix{Float64}
    kinship_matrix(p1::AbstractVector{<:Integer}, p2::AbstractVector{<:Integer}) -> Matrix{Float64}
    kinship_matrix(w::World; method::Symbol=:auto) -> Matrix{Float64}
    kinship_matrix(st::DeleteriousLoadState; method::Symbol=:ibs) -> Matrix{Float64}
    kinship_matrix(H::AbstractArray{<:Real,3}; method::Symbol=:ibs, N=size(H, 3)) -> Matrix{Float64}
    kinship_matrix(M::AbstractMatrix{<:Real}; method::Symbol=:vanraden) -> Matrix{Float64}

Compute the symmetric ``N \\times N`` coancestry (kinship) matrix ``\\Phi`` whose entry
``\\Phi_{ij}`` is the probability that a random allele from individual ``i`` and a random
allele from individual ``j`` are identical by descent (or by state). Under Wright–Malécot
conventions, ``\\Phi_{ii} = \\frac{1}{2}(1 + F_i)`` (so ``0.5`` for a non-inbred
individual) and ``\\Phi_{ij}`` equals the expected inbreeding coefficient ``F`` of an
offspring produced by mating ``i`` and ``j``.

# Methods
- From a [`Pedigree`](@ref) or chronological parent vectors `(p1, p2)`: exact tabular
  Wright–Malécot coancestry.
- From a diploid [`World`](@ref):
  - `:pedigree`: exact pedigree kinship among living adults (`w.anc` required).
  - `:blocks`: exact block-IBD coancestry weighted by block lengths in `w.pool`.
  - `:molecular` (or `:ibs`): identity-by-state molecular coancestry across alleles.
  - `:auto` (default): uses `:pedigree` if recording a pedigree, else `:blocks`.
- From phased haplotypes `(L, 2, N)` or [`DeleteriousLoadState`](@ref): `:ibs`
  (Caballero & Toro 2002 molecular coancestry) or `:vanraden` (half of VanRaden 2008 GRM).
- From biallelic dosage matrix `(L, N)` (`0/1/2`): `:vanraden` (default) or `:ibs`.
"""
function kinship_matrix(p1::AbstractVector{<:Integer}, p2::AbstractVector{<:Integer})
    return _tabular_kinship(p1, p2)
end

function kinship_matrix(ped::Pedigree;
                        individuals::Union{Nothing,AbstractVector{<:Integer}}=nothing)
    Φ = _tabular_kinship(ped.ind_p1, ped.ind_p2)
    individuals === nothing && return Φ
    inds = Int.(individuals)
    return Φ[inds, inds]
end

function _block_kinship_matrix(w::World)
    w.p.Ploidy == 2 ||
        throw(ArgumentError("kinship_matrix requires diploid World (Ploidy == 2)"))
    N = w.N
    Φ = zeros(Float64, N, N)
    N == 0 && return Φ
    pool = w.pool
    chr = w.chr
    nb = pool.nb
    inv_4L = 1.0 / (4.0 * pool.L)
    wts = Float64[blocklen(pool, k) * inv_4L for k in 1:nb]
    @inbounds for i in 1:N
        for j in i:N
            acc = 0.0
            for k in 1:nb
                a1 = chr[k, 1, i]
                a2 = chr[k, 2, i]
                b1 = chr[k, 1, j]
                b2 = chr[k, 2, j]
                matches = Int(a1 == b1) + Int(a1 == b2) + Int(a2 == b1) + Int(a2 == b2)
                acc += wts[k] * matches
            end
            Φ[i, j] = acc
            Φ[j, i] = acc
        end
    end
    return Φ
end

function _ibs_kinship_phased(H::AbstractArray{<:Real,3}, N::Int)
    L, P, _ = size(H)
    P == 2 || throw(ArgumentError("phased kinship requires diploid array (Ploidy == 2)"))
    Φ = zeros(Float64, N, N)
    N == 0 && return Φ
    inv_4L = 1.0 / (4.0 * L)
    @inbounds for i in 1:N
        for j in i:N
            matches = 0
            for l in 1:L
                a1 = H[l, 1, i]
                a2 = H[l, 2, i]
                b1 = H[l, 1, j]
                b2 = H[l, 2, j]
                matches += Int(a1 == b1) + Int(a1 == b2) + Int(a2 == b1) + Int(a2 == b2)
            end
            v = matches * inv_4L
            Φ[i, j] = v
            Φ[j, i] = v
        end
    end
    return Φ
end

function _vanraden_kinship_dosage(M::AbstractMatrix{<:Real})
    L, N = size(M)
    N == 0 && return zeros(Float64, 0, 0)
    W = Matrix{Float64}(undef, L, N)
    denom = 0.0
    inv_2N = 1.0 / (2.0 * N)
    @inbounds for l in 1:L
        s = 0.0
        for i in 1:N
            s += Float64(M[l, i])
        end
        p = clamp(s * inv_2N, 0.0, 1.0)
        denom += 2.0 * p * (1.0 - p)
        two_p = 2.0 * p
        for i in 1:N
            W[l, i] = Float64(M[l, i]) - two_p
        end
    end
    denom <= 0.0 && return fill(0.5, N, N)
    # VanRaden GRM G = W'W / (2 Σ p(1-p)); kinship Φ = 0.5 * G
    Φ = (0.5 / denom) .* (W' * W)
    return 0.5 .* (Φ .+ Φ')
end

function _ibs_kinship_dosage(M::AbstractMatrix{<:Real})
    L, N = size(M)
    Φ = zeros(Float64, N, N)
    N == 0 && return Φ
    inv_4L = 1.0 / (4.0 * L)
    @inbounds for i in 1:N
        for j in i:N
            acc = 0.0
            for l in 1:L
                gi = Float64(M[l, i])
                gj = Float64(M[l, j])
                # Expected IBS allele matches between dosages gi, gj ∈ {0, 1, 2}:
                # (2 - gi)(2 - gj) + gi * gj
                acc += (2.0 - gi) * (2.0 - gj) + gi * gj
            end
            v = acc * inv_4L
            Φ[i, j] = v
            Φ[j, i] = v
        end
    end
    return Φ
end

function kinship_matrix(H::AbstractArray{<:Real,3}; method::Symbol=:ibs, N::Int=size(H, 3))
    if method === :ibs || method === :molecular
        return _ibs_kinship_phased(H, N)
    elseif method === :vanraden
        L = size(H, 1)
        M = Matrix{Float64}(undef, L, N)
        @inbounds for i in 1:N, l in 1:L
            M[l, i] = Float64(H[l, 1, i] != 0) + Float64(H[l, 2, i] != 0)
        end
        return _vanraden_kinship_dosage(M)
    else
        throw(ArgumentError("method must be :ibs, :molecular, or :vanraden; got :$method"))
    end
end

function kinship_matrix(M::AbstractMatrix{<:Real}; method::Symbol=:vanraden)
    if method === :vanraden
        return _vanraden_kinship_dosage(M)
    elseif method === :ibs || method === :molecular
        return _ibs_kinship_dosage(M)
    else
        throw(ArgumentError("method must be :vanraden, :ibs, or :molecular; got :$method"))
    end
end

function kinship_matrix(st::DeleteriousLoadState; method::Symbol=:ibs)
    return kinship_matrix(st.hap; method, N=st.N)
end

function kinship_matrix(w::World; method::Symbol=:auto)
    w.p.Ploidy == 2 ||
        throw(ArgumentError("kinship_matrix requires diploid World (Ploidy == 2)"))
    eff = method === :auto ? (w.anc !== nothing ? :pedigree : :blocks) : method
    if eff === :pedigree
        w.anc === nothing &&
            throw(ArgumentError("method = :pedigree requires a recorded pedigree (call record_pedigree! first)"))
        return kinship_matrix(w.anc.ped; individuals=w.anc.inds[1:w.N])
    elseif eff === :blocks || eff === :ibd
        return _block_kinship_matrix(w)
    elseif eff === :molecular || eff === :ibs
        w.p.NoTraits == 1 ||
            throw(ArgumentError("molecular kinship on World currently supports NoTraits == 1"))
        return _ibs_kinship_phased(genomes(w), w.N)
    else
        throw(ArgumentError("method must be :auto, :pedigree, :blocks, :ibd, :molecular, or :ibs; got :$method"))
    end
end

"""
    mean_kinship(K::AbstractMatrix{<:Real}; include_self::Bool=true) -> Vector{Float64}
    mean_kinship(w::World; method::Symbol=:auto, include_self::Bool=true) -> Vector{Float64}
    mean_kinship(ped::Pedigree; individuals=nothing, include_self::Bool=true) -> Vector{Float64}

Compute Ballou & Lacy (1995) individual mean kinships ``\\text{mk}_i`` from kinship matrix
`K`. With `include_self = true` (the captive-breeding standard),
``\\text{mk}_i = \\frac{1}{N} \\sum_{j=1}^N \\Phi_{ij}``; with `include_self = false`,
excludes ``j = i``.
"""
function mean_kinship(K::AbstractMatrix{<:Real}; include_self::Bool=true)
    N, M = size(K)
    N == M || throw(DimensionMismatch("kinship matrix must be square, got ($N, $M)"))
    N == 0 && return Float64[]
    mk = Vector{Float64}(undef, N)
    if include_self
        inv_N = 1.0 / N
        @inbounds for i in 1:N
            s = 0.0
            for j in 1:N
                s += Float64(K[i, j])
            end
            mk[i] = s * inv_N
        end
    else
        N == 1 && return Float64[NaN]
        inv_Nm1 = 1.0 / (N - 1)
        @inbounds for i in 1:N
            s = 0.0
            for j in 1:N
                j == i && continue
                s += Float64(K[i, j])
            end
            mk[i] = s * inv_Nm1
        end
    end
    return mk
end

function mean_kinship(w::World; method::Symbol=:auto, include_self::Bool=true)
    return mean_kinship(kinship_matrix(w; method); include_self)
end

function mean_kinship(ped::Pedigree;
                      individuals::Union{Nothing,AbstractVector{<:Integer}}=nothing,
                      include_self::Bool=true)
    return mean_kinship(kinship_matrix(ped; individuals); include_self)
end

# ==============================================================================
# 2. Exact Hungarian (Kuhn–Munkres) Bipartite Minimum-Weight Matching
# ==============================================================================

# Exact O(n^2 m) Hungarian algorithm for rectangular cost matrix C (n_rows × n_cols,
# n_rows <= n_cols). Returns row-to-column assignment `assign[r] = c`.
function _hungarian_min_weight(C::Matrix{Float64})
    n, m = size(C)
    transposed = n > m
    cost = transposed ? Matrix{Float64}(C') : C
    nr, nc = size(cost)
    u = zeros(Float64, nr + 1)
    v = zeros(Float64, nc + 1)
    p = zeros(Int, nc + 1)
    way = zeros(Int, nc + 1)
    minv = Vector{Float64}(undef, nc + 1)
    used = Vector{Bool}(undef, nc + 1)

    @inbounds for i in 1:nr
        p[1] = i
        j0 = 1
        fill!(minv, Inf)
        fill!(used, false)
        while true
            used[j0] = true
            i0 = p[j0]
            delta = Inf
            j1 = 1
            for j in 2:(nc + 1)
                used[j] && continue
                cur = cost[i0, j - 1] - u[i0 + 1] - v[j]
                if cur < minv[j]
                    minv[j] = cur
                    way[j] = j0
                end
                if minv[j] < delta
                    delta = minv[j]
                    j1 = j
                end
            end
            for j in 1:(nc + 1)
                if used[j]
                    u[p[j] + 1] += delta
                    v[j] -= delta
                else
                    minv[j] -= delta
                end
            end
            j0 = j1
            p[j0] == 0 && break
        end
        while true
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            j0 == 1 && break
        end
    end

    pairs = Tuple{Int,Int}[]
    @inbounds for j in 2:(nc + 1)
        if p[j] > 0
            r = p[j]
            c = j - 1
            push!(pairs, transposed ? (c, r) : (r, c))
        end
    end
    sort!(pairs)
    return pairs
end

# ==============================================================================
# 3. Minimum-Kinship Captive Breeding Mate Pairing
# ==============================================================================

"""
    MinimumKinshipPairing

Result of [`minimum_kinship_pairing`](@ref), containing selected breeding pairs `(p1, p2)`,
each pair's kinship (expected offspring inbreeding ``\\Phi_{p_1, p_2}``), mean pair kinship
versus expected kinship under random mating without selfing, inbreeding avoidance gain,
individual mean kinships, and per-individual mating contribution counts.
"""
struct MinimumKinshipPairing
    pairs::Vector{Tuple{Int,Int}}
    pair_kinships::Vector{Float64}
    mean_pair_kinship::Float64
    random_expected_kinship::Float64
    inbreeding_avoidance::Float64
    mean_kinships::Vector{Float64}
    contributions::Dict{Int,Int}
end

"""
    minimum_kinship_pairing(K::AbstractMatrix{<:Real};
                            candidates=1:size(K, 1),
                            n_pairs=nothing,
                            sexes=nothing,
                            max_kinship=Inf,
                            max_matings=1,
                            algorithm=:optimal) -> MinimumKinshipPairing
    minimum_kinship_pairing(w::World; method=:auto, kwargs...) -> MinimumKinshipPairing

Select non-selfing captive-breeding mate pairs from `candidates` to minimise expected
offspring inbreeding ``\\Phi_{ij}`` while balancing parental contributions (Ballou & Lacy
1995; Ivy & Lacy 2012).

# Options
- `sexes`: optional vector of length `size(K, 1)` (with two distinct sex labels, e.g.
  `:F`/`:M` or `true`/`false`). When supplied, every pair matches one individual from each
  sex; `algorithm = :optimal` solves the exact minimum-weight bipartite assignment via the
  Hungarian algorithm.
- `max_kinship`: reject any pair with ``\\Phi_{ij} > \\text{max\\_kinship}``.
- `max_matings`: maximum number of pairings per individual (default `1` for equalised
  contributions; increase when more pairs than `length(candidates) ÷ 2` are required).
- `algorithm`: `:optimal` (exact Hungarian for sexed bipartite matching; MK-ordered greedy
  plus 2-opt swap refinement for unsexed matching) or `:greedy` (Ballou & Lacy MK-ordered
  greedy matching).
"""
function minimum_kinship_pairing(K::AbstractMatrix{<:Real};
                                 candidates::AbstractVector{<:Integer}=1:size(K, 1),
                                 n_pairs::Union{Nothing,Integer}=nothing,
                                 sexes::Union{Nothing,AbstractVector}=nothing,
                                 max_kinship::Real=Inf, max_matings::Integer=1,
                                 algorithm::Symbol=:optimal)
    N, M = size(K)
    N == M || throw(DimensionMismatch("kinship matrix must be square, got ($N, $M)"))
    algorithm in (:optimal, :greedy) ||
        throw(ArgumentError("algorithm must be :optimal or :greedy, got :$algorithm"))
    mm = Int(max_matings)
    mm >= 1 || throw(ArgumentError("max_matings must be >= 1, got $max_matings"))
    mk_lim = Float64(max_kinship)
    !isnan(mk_lim) || throw(ArgumentError("max_kinship cannot be NaN"))

    cands = unique(Int.(candidates))
    all(i -> 1 <= i <= N, cands) ||
        throw(BoundsError(K, (maximum(cands; init=1), 1)))
    mk_all = mean_kinship(K; include_self=true)
    nc = length(cands)
    if nc < 2
        return MinimumKinshipPairing(Tuple{Int,Int}[], Float64[], NaN, NaN, 0.0, mk_all,
                                     Dict{Int,Int}())
    end

    # Expected kinship under random non-selfing mating among eligible candidates
    rand_k = 0.0
    if sexes === nothing
        s_k = 0.0
        cnt_k = 0
        @inbounds for a in 1:nc, b in (a + 1):nc
            s_k += Float64(K[cands[a], cands[b]])
            cnt_k += 1
        end
        rand_k = cnt_k > 0 ? s_k / cnt_k : NaN
    else
        length(sexes) == N ||
            throw(ArgumentError("sexes length ($(length(sexes))) must equal matrix size ($N)"))
        sex_vals = unique(sexes[cands])
        length(sex_vals) <= 2 ||
            throw(ArgumentError("sexes must have at most two distinct labels among candidates, got $(length(sex_vals))"))
        if length(sex_vals) < 2
            return MinimumKinshipPairing(Tuple{Int,Int}[], Float64[], NaN, NaN, 0.0, mk_all,
                                         Dict{Int,Int}())
        end
        g1 = Int[i for i in cands if sexes[i] == sex_vals[1]]
        g2 = Int[i for i in cands if sexes[i] == sex_vals[2]]
        s_k = 0.0
        @inbounds for i in g1, j in g2
            s_k += Float64(K[i, j])
        end
        rand_k = s_k / (length(g1) * length(g2))
    end

    pairs = Tuple{Int,Int}[]
    contrib = Dict{Int,Int}(i => 0 for i in cands)

    if sexes !== nothing
        sex_vals = unique(sexes[cands])
        g1 = Int[i for i in cands if sexes[i] == sex_vals[1]]
        g2 = Int[i for i in cands if sexes[i] == sex_vals[2]]
        # Order each sex by ascending mean kinship for priority & tie-breaking
        sort!(g1; by=i -> mk_all[i])
        sort!(g2; by=i -> mk_all[i])
        max_cap = min(length(g1) * mm, length(g2) * mm)
        target = n_pairs === nothing ? min(length(g1), length(g2)) :
                 min(Int(n_pairs), max_cap)
        target >= 0 || throw(ArgumentError("n_pairs must be >= 0, got $n_pairs"))

        if algorithm === :optimal && mm == 1 && target > 0
            # Choose the lowest-MK subset of size `target` from larger sex if needed,
            # or run exact Hungarian on full g1 × g2 and keep lowest-kinship pairs.
            big_penalty = 1e6
            n1, n2 = length(g1), length(g2)
            C = Matrix{Float64}(undef, n1, n2)
            @inbounds for a in 1:n1, b in 1:n2
                kval = Float64(K[g1[a], g2[b]])
                # Small tie-breaker favouring lower-mean-kinship individuals
                C[a, b] = kval <= mk_lim ?
                          (kval + 1e-9 * (mk_all[g1[a]] + mk_all[g2[b]])) : big_penalty
            end
            raw = _hungarian_min_weight(C)
            scored = Tuple{Float64,Int,Int}[]
            for (a, b) in raw
                kval = Float64(K[g1[a], g2[b]])
                if kval <= mk_lim
                    push!(scored, (kval, g1[a], g2[b]))
                end
            end
            sort!(scored; by=x -> (x[1], mk_all[x[2]] + mk_all[x[3]]))
            for idx in 1:min(target, length(scored))
                _, i, j = scored[idx]
                push!(pairs, (i, j))
                contrib[i] += 1
                contrib[j] += 1
            end
        else
            # Greedy MK-prioritised contribution-balanced bipartite matching
            while length(pairs) < target
                # Pick available sex-1 individual with lowest (contrib, mean_kinship)
                best_i = 0
                best_key = (typemax(Int), Inf)
                for i in g1
                    c_i = contrib[i]
                    c_i < mm || continue
                    k = (c_i, mk_all[i])
                    if k < best_key
                        best_key = k
                        best_i = i
                    end
                end
                best_i == 0 && break
                best_j = 0
                best_j_key = (Inf, typemax(Int), Inf)
                for j in g2
                    c_j = contrib[j]
                    c_j < mm || continue
                    kval = Float64(K[best_i, j])
                    kval <= mk_lim || continue
                    jk = (kval, c_j, mk_all[j])
                    if jk < best_j_key
                        best_j_key = jk
                        best_j = j
                    end
                end
                if best_j == 0
                    # No valid mate under max_kinship for best_i; retire it from further tries
                    contrib[best_i] = mm
                    continue
                end
                push!(pairs, (best_i, best_j))
                contrib[best_i] += 1
                contrib[best_j] += 1
            end
        end
    else
        # Unsexed / hermaphroditic population
        max_cap = (nc * mm) ÷ 2
        target = n_pairs === nothing ? (nc ÷ 2) : min(Int(n_pairs), max_cap)
        target >= 0 || throw(ArgumentError("n_pairs must be >= 0, got $n_pairs"))

        # Greedy Ballou & Lacy MK-ordered matching with contribution balancing
        ord = sort(cands; by=i -> mk_all[i])
        while length(pairs) < target
            best_i = 0
            best_key = (typemax(Int), Inf)
            for i in ord
                c_i = contrib[i]
                c_i < mm || continue
                k = (c_i, mk_all[i])
                if k < best_key
                    best_key = k
                    best_i = i
                end
            end
            best_i == 0 && break
            best_j = 0
            best_j_key = (Inf, typemax(Int), Inf)
            for j in ord
                j == best_i && continue
                c_j = contrib[j]
                c_j < mm || continue
                kval = Float64(K[best_i, j])
                kval <= mk_lim || continue
                jk = (kval, c_j, mk_all[j])
                if jk < best_j_key
                    best_j_key = jk
                    best_j = j
                end
            end
            if best_j == 0
                contrib[best_i] = mm
                continue
            end
            push!(pairs, (best_i, best_j))
            contrib[best_i] += 1
            contrib[best_j] += 1
        end

        # 2-opt pairwise swap refinement when algorithm == :optimal
        if algorithm === :optimal && length(pairs) >= 2
            np = length(pairs)
            improved = true
            iters = 0
            while improved && iters < 200
                improved = false
                iters += 1
                @inbounds for a in 1:(np - 1), b in (a + 1):np
                    i, j = pairs[a]
                    u, v = pairs[b]
                    # Skip swaps that would introduce selfing
                    cur_cost = Float64(K[i, j]) + Float64(K[u, v])
                    # Option 1: (i, u) + (j, v)
                    if i != u && j != v
                        k1, k2 = Float64(K[i, u]), Float64(K[j, v])
                        if k1 <= mk_lim && k2 <= mk_lim && (k1 + k2) < cur_cost - 1e-12
                            pairs[a] = (i, u)
                            pairs[b] = (j, v)
                            improved = true
                            continue
                        end
                    end
                    # Option 2: (i, v) + (j, u)
                    if i != v && j != u
                        k1, k2 = Float64(K[i, v]), Float64(K[j, u])
                        if k1 <= mk_lim && k2 <= mk_lim && (k1 + k2) < cur_cost - 1e-12
                            pairs[a] = (i, v)
                            pairs[b] = (j, u)
                            improved = true
                        end
                    end
                end
            end
        end
    end

    # Recompute exact contributions from final pairs (excluding retired placeholders)
    final_contrib = Dict{Int,Int}()
    for (i, j) in pairs
        final_contrib[i] = get(final_contrib, i, 0) + 1
        final_contrib[j] = get(final_contrib, j, 0) + 1
    end
    pk = Float64[Float64(K[i, j]) for (i, j) in pairs]
    mean_pk = isempty(pk) ? NaN : mean(pk)
    avoidance = (isfinite(rand_k) && isfinite(mean_pk)) ? (rand_k - mean_pk) : 0.0
    return MinimumKinshipPairing(pairs, pk, mean_pk, rand_k, avoidance, mk_all,
                                 final_contrib)
end

function minimum_kinship_pairing(w::World; method::Symbol=:auto, kwargs...)
    K = kinship_matrix(w; method)
    return minimum_kinship_pairing(K; kwargs...)
end

# ==============================================================================
# 4. Captive Minimum-Kinship Reproduction on World (+ optional DeleteriousLoadState)
# ==============================================================================

"""
    breed_minimum_kinship!(w::World, rng::AbstractRNG;
                           kinship=nothing, method::Symbol=:auto,
                           sexes=nothing, max_kinship=Inf, max_matings=1,
                           algorithm::Symbol=:optimal, n_offspring=nothing,
                           load::Union{Nothing,DeleteriousLoadState}=nothing,
                           mutate::Bool=false, swap::Bool=false) -> (; world, pairing, parents)

Populate the offspring buffer of diploid `w` using minimum-kinship captive pairing
([`minimum_kinship_pairing`](@ref)) among `w.survivors` (or all `1:w.N` if `w.survivors`
is empty), distributing `n_offspring` (default [`noffspring`](@ref)`(w, rng)`) evenly
across the selected pairs to balance founder contributions.

When `load::DeleteriousLoadState` is supplied, its deleterious haplotypes segregate
synchronously from the exact same parent pairs `(p1, p2)`. Set `mutate = true` and/or
`swap = true` to also mutate and swap buffers in one step.
"""
function breed_minimum_kinship!(w::World, rng::AbstractRNG;
                                kinship::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                                method::Symbol=:auto,
                                sexes::Union{Nothing,AbstractVector}=nothing,
                                max_kinship::Real=Inf, max_matings::Integer=1,
                                algorithm::Symbol=:optimal,
                                n_offspring::Union{Nothing,Integer}=nothing,
                                load::Union{Nothing,DeleteriousLoadState}=nothing,
                                mutate::Bool=false, swap::Bool=false)
    p = w.p
    p.Ploidy == 2 ||
        throw(ArgumentError("breed_minimum_kinship! requires diploid World (Ploidy == 2)"))
    cands = isempty(w.survivors) ? collect(1:w.N) : copy(w.survivors)
    length(cands) >= 2 || (w.extinct=true;
     return (; world=w,
             pairing=MinimumKinshipPairing(Tuple{Int,Int}[],
                                           Float64[], NaN, NaN, 0.0,
                                           Float64[],
                                           Dict{Int,Int}()),
             parents=Tuple{Int,Int}[]))

    K = kinship === nothing ? kinship_matrix(w; method) : kinship
    pairing = minimum_kinship_pairing(K; candidates=cands, sexes, max_kinship, max_matings,
                                      algorithm)
    if isempty(pairing.pairs)
        w.extinct = true
        return (; world=w, pairing, parents=Tuple{Int,Int}[])
    end

    n = if n_offspring !== nothing
        min(p.PopSize, Int(n_offspring))
    else
        isempty(w.survivors) ? w.N : noffspring(w, rng)
    end
    w.Noff = n
    if n == 0
        w.extinct = true
        return (; world=w, pairing, parents=Tuple{Int,Int}[])
    end

    esd = envsd(p)
    allpts = p.CrossoverModel === :all
    anc = w.anc
    np = length(pairing.pairs)
    # Shuffle pair order for remainder offspring so contribution balancing is unbiased
    order = randperm(rng, np)
    parents = Vector{Tuple{Int,Int}}(undef, n)
    @inbounds for j in 1:n
        p1, p2 = pairing.pairs[order[mod1(j, np)]]
        parents[j] = (p1, p2)
        anc === nothing || newborn!(anc, j, p1, p2)
        gamete_blocks!(w, 1, j, p1, rng, p.RecombPoissonMean, allpts)
        gamete_blocks!(w, 2, j, p2, rng, p.RecombPoissonMean, allpts)
        newenv!(w, j, esd, rng)
    end

    if load !== nothing
        reproduce_load!(load, parents, rng; mutate=mutate)
    end
    if mutate
        mutate!(w, rng)
    end
    if swap
        swapbuffers!(w)
    end
    return (; world=w, pairing, parents)
end
