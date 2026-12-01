# Pluggable `EcologicalInterfaces` effective population size (`effective_size`) and
# eco-evolutionary resilience (`evaluate_resilience`) methods for QTLSim types.
#
# `QTLSim.effective_size === EcologicalInterfaces.effective_size`, preserving 100%
# backwards compatibility with `effective_size(N, nsurv; scheme = :breeders)`.
# Every new method dispatches on at least one QTLSim-owned type (`World`, `Params`,
# `Pedigree`, `DeleteriousLoadState`) for strict zero-piracy hygiene.

# ==============================================================================
# 1. Effective Population Size Definitions
# ==============================================================================

function _allele_freqs(st::DeleteriousLoadState)
    L = size(st.hap, 1)
    N = st.N
    N == 0 && return zeros(Float64, L)
    inv_2N = 1.0 / (2.0 * N)
    p = Vector{Float64}(undef, L)
    @inbounds for l in 1:L
        c = 0
        for i in 1:N
            c += Int(st.hap[l, 1, i] != 0) + Int(st.hap[l, 2, i] != 0)
        end
        p[l] = c * inv_2N
    end
    return p
end

function _additive_genotype_vec(w::World)
    G = genomes(w)
    L, P, N = size(G)
    g = zeros(Float64, N)
    @inbounds for i in 1:N
        acc = 0.0
        for c in 1:P, l in 1:L
            acc += G[l, c, i]
        end
        g[i] = acc
    end
    return g
end

function _gmatrix_of_world(w::World)
    if w.traits !== nothing
        t = w.traits::TraitState
        w.N >= 2 || return zeros(Float64, t.n, t.n)
        G_raw = genomes(w)
        n, L, P, N = size(G_raw)
        G_ind = zeros(Float64, n, N)
        @inbounds for i in 1:N, c in 1:P, l in 1:L, r in 1:n
            G_ind[r, i] += G_raw[r, l, c, i]
        end
        return cov(G_ind; dims=2)
    else
        w.N >= 2 || return zeros(Float64, 1, 1)
        g = _additive_genotype_vec(w)
        return reshape(Float64[var(g)], 1, 1)
    end
end

function _retention_estimate(def::AbstractEffectiveSizeDefinition, v0::Float64,
                             v1::Float64, dt::Int, ploidy::Int; scope::Symbol=:local,
                             timescale::Symbol=:contemporary, source::Symbol=:estimated)
    if !(v0 > 0.0 && isfinite(v0)) || !isfinite(v1)
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale, source, ploidy,
                                     notes="initial variance is zero or non-finite; retention ratio undefined")
    end
    ratio = v1 / v0
    ret = ratio >= 0.0 ? ratio^(1.0 / dt) : NaN
    if v1 == v0
        return EffectiveSizeEstimate(Inf, 1.0, def; scope, timescale, source, ploidy,
                                     notes="zero drift loss; effective size is infinite")
    elseif v1 > v0
        return EffectiveSizeEstimate(NaN, ret, def; scope, timescale, source, ploidy,
                                     notes="expected variance increased (retention_rate > 1); positive drift effective size is undefined")
    end
    ne = (isfinite(ret) && ret < 1.0) ? (1.0 / (ploidy * (1.0 - ret))) : NaN
    return EffectiveSizeEstimate(ne, ret, def; scope, timescale, source, ploidy)
end

function _variance_ne_from_freqs(def::VarianceEffectiveSize, p0::AbstractVector{<:Real},
                                 p1::AbstractVector{<:Real}, dt::Int, ploidy::Int;
                                 scope::Symbol=:local, source::Symbol=:estimated)
    length(p0) == length(p1) ||
        throw(DimensionMismatch("p0 ($(length(p0))) and p1 ($(length(p1))) must have equal length"))
    dt >= 1 || throw(ArgumentError("dt must be >= 1, got $dt"))
    f_sum = 0.0
    n_poly = 0
    @inbounds for l in eachindex(p0)
        a = Float64(p0[l])
        b = Float64(p1[l])
        (0.0 <= a <= 1.0 && 0.0 <= b <= 1.0) ||
            throw(ArgumentError("allele frequencies must lie in [0, 1]"))
        het = a * (1.0 - a)
        if het > 0.0
            dp = b - a
            f_sum += (dp * dp) / het
            n_poly += 1
        end
    end
    ts = dt == 1 ? :contemporary : :multi_generation
    if n_poly == 0
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=ts, source, ploidy,
                                     notes="no polymorphic loci at initial time point")
    end
    f_std = f_sum / n_poly
    if f_std == 0.0
        return EffectiveSizeEstimate(Inf, 1.0, def; scope, timescale=ts, source, ploidy,
                                     notes="zero allele-frequency variance")
    end
    if dt == 1
        ne = 1.0 / (ploidy * f_std)
        ret = 1.0 - f_std
        return EffectiveSizeEstimate(ne, ret, def; scope, timescale=ts, source, ploidy)
    elseif f_std < 1.0
        ret = (1.0 - f_std)^(1.0 / dt)
        ne = 1.0 / (ploidy * (1.0 - ret))
        return EffectiveSizeEstimate(ne, ret, def; scope, timescale=ts, source, ploidy)
    else
        ne = dt / (ploidy * f_std)
        ret = max(0.0, 1.0 - 1.0 / (ploidy * ne))
        return EffectiveSizeEstimate(ne, ret, def; scope, timescale=ts, source, ploidy)
    end
end

# --- VarianceEffectiveSize ---

function EcologicalInterfaces.effective_size(def::VarianceEffectiveSize,
                                             s0::DeleteriousLoadState,
                                             s1::DeleteriousLoadState; dt::Integer=1,
                                             scope::Symbol=:local)
    return _variance_ne_from_freqs(def, _allele_freqs(s0), _allele_freqs(s1), Int(dt), 2;
                                   scope)
end

function EcologicalInterfaces.effective_size(def::VarianceEffectiveSize, w0::World,
                                             w1::World; dt::Integer=max(1, w1.gen - w0.gen),
                                             scope::Symbol=:local)
    w0.p.NoQTL == w1.p.NoQTL && w0.p.Ploidy == w1.p.Ploidy ||
        throw(ArgumentError("worlds must share NoQTL and Ploidy"))
    w0.p.NoTraits == 1 && w1.p.NoTraits == 1 ||
        throw(ArgumentError("VarianceEffectiveSize on World currently supports NoTraits == 1"))
    G0 = genomes(w0)
    G1 = genomes(w1)
    L, P, N0 = size(G0)
    N1 = size(G1, 3)
    inv_n0 = 1.0 / (P * N0)
    inv_n1 = 1.0 / (P * N1)
    p0 = Float64[]
    p1 = Float64[]
    c0 = Dict{Float64,Int}()
    c1 = Dict{Float64,Int}()
    for l in 1:L
        empty!(c0)
        empty!(c1)
        @inbounds for i in 1:N0, c in 1:P
            v = G0[l, c, i]
            c0[v] = get(c0, v, 0) + 1
        end
        @inbounds for i in 1:N1, c in 1:P
            v = G1[l, c, i]
            c1[v] = get(c1, v, 0) + 1
        end
        for (allele_val, cnt0) in c0
            f0 = cnt0 * inv_n0
            if 0.0 < f0 < 1.0
                push!(p0, f0)
                push!(p1, get(c1, allele_val, 0) * inv_n1)
            end
        end
    end
    return _variance_ne_from_freqs(def, p0, p1, Int(dt), P; scope)
end

# --- InbreedingEffectiveSize ---

function _inbreeding_ne_over_dt(def::InbreedingEffectiveSize, F0::Float64, F1::Float64,
                                dt::Int, ploidy::Int; scope::Symbol=:local,
                                source::Symbol=:estimated)
    ts = dt == 1 ? :contemporary : :multi_generation
    if dt == 1
        return effective_size(def, clamp(F0, 0.0, 1.0), clamp(F1, 0.0, 1.0); scope,
                              timescale=ts, source, ploidy)
    end
    f0 = clamp(F0, 0.0, 1.0)
    f1 = clamp(F1, 0.0, 1.0)
    if f0 >= 1.0
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=ts, source, ploidy,
                                     notes="population already completely inbred (F_0 == 1)")
    elseif f1 == f0
        return EffectiveSizeEstimate(Inf, 1.0, def; scope, timescale=ts, source, ploidy,
                                     notes="zero inbreeding increment")
    elseif f1 < f0
        ret = ((1.0 - f1) / (1.0 - f0))^(1.0 / dt)
        return EffectiveSizeEstimate(NaN, ret, def; scope, timescale=ts, source, ploidy,
                                     notes="inbreeding decreased (Delta F < 0); positive N_{e,I} undefined")
    end
    ret = ((1.0 - f1) / (1.0 - f0))^(1.0 / dt)
    ne = ret >= 1.0 ? Inf : 1.0 / (ploidy * (1.0 - ret))
    return EffectiveSizeEstimate(ne, ret, def; scope, timescale=ts, source, ploidy)
end

function EcologicalInterfaces.effective_size(def::InbreedingEffectiveSize, w0::World,
                                             w1::World; dt::Integer=max(1, w1.gen - w0.gen),
                                             method::Symbol=:auto, scope::Symbol=:local)
    dt_i = Int(dt)
    dt_i >= 1 || throw(ArgumentError("dt must be >= 1, got $dt"))
    F0 = Float64(inbreeding_coefficient(w0; method))
    F1 = Float64(inbreeding_coefficient(w1; method))
    return _inbreeding_ne_over_dt(def, F0, F1, dt_i, w0.p.Ploidy; scope)
end

function EcologicalInterfaces.effective_size(def::InbreedingEffectiveSize,
                                             s0::DeleteriousLoadState,
                                             s1::DeleteriousLoadState; dt::Integer=1,
                                             reference::Symbol=:founder,
                                             scope::Symbol=:local)
    dt_i = Int(dt)
    dt_i >= 1 || throw(ArgumentError("dt must be >= 1, got $dt"))
    F0 = Float64(inbreeding_coefficient(s0; reference))
    F1 = Float64(inbreeding_coefficient(s1; reference))
    return _inbreeding_ne_over_dt(def, F0, F1, dt_i, 2; scope)
end

function EcologicalInterfaces.effective_size(def::InbreedingEffectiveSize, ped::Pedigree;
                                             scope::Symbol=:local)
    isempty(ped.ind_time) &&
        return EffectiveSizeEstimate(NaN, NaN, def; scope, ploidy=ped.ploidy,
                                     notes="empty pedigree")
    t_min = Int(minimum(ped.ind_time))
    t_max = Int(maximum(ped.ind_time))
    t_max > t_min ||
        return EffectiveSizeEstimate(NaN, NaN, def; scope, ploidy=ped.ploidy,
                                     notes="pedigree spans fewer than two generations")
    Φ = _tabular_kinship(ped.ind_p1, ped.ind_p2)
    f0s = Float64[2.0 * Φ[i, i] - 1.0
                  for i in eachindex(ped.ind_time) if ped.ind_time[i] == t_min]
    f1s = Float64[2.0 * Φ[i, i] - 1.0
                  for i in eachindex(ped.ind_time) if ped.ind_time[i] == t_max]
    return _inbreeding_ne_over_dt(def, mean(f0s), mean(f1s), t_max - t_min, ped.ploidy;
                                  scope)
end

# --- AdditiveVarianceEffectiveSize ---

function EcologicalInterfaces.effective_size(def::AdditiveVarianceEffectiveSize, w0::World,
                                             w1::World; dt::Integer=max(1, w1.gen - w0.gen),
                                             scope::Symbol=:local)
    dt_i = Int(dt)
    dt_i >= 1 || throw(ArgumentError("dt must be >= 1, got $dt"))
    va0 = w0.N >= 2 ? var(_additive_genotype_vec(w0)) : 0.0
    va1 = w1.N >= 2 ? var(_additive_genotype_vec(w1)) : 0.0
    ts = dt_i == 1 ? :contemporary : :multi_generation
    return _retention_estimate(def, va0, va1, dt_i, w0.p.Ploidy; scope, timescale=ts)
end

function EcologicalInterfaces.effective_size(def::AdditiveVarianceEffectiveSize, p::Params,
                                             res::NamedTuple; scope::Symbol=:local)
    haskey(res, :geno_var) ||
        throw(ArgumentError("trajectory NamedTuple must contain :geno_var"))
    vg = res.geno_var
    gens = haskey(res, :gen) ? res.gen : collect(0:(length(vg) - 1))
    i0 = findfirst(v -> isfinite(v) && v > 0.0, vg)
    i1 = findlast(v -> isfinite(v) && v > 0.0, vg)
    if i0 === nothing || i1 === nothing || i1 <= i0
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:multi_generation,
                                     ploidy=p.Ploidy,
                                     notes="fewer than two positive geno_var observations")
    end
    dt = max(1, Int(gens[i1]) - Int(gens[i0]))
    return _retention_estimate(def, Float64(vg[i0]), Float64(vg[i1]), dt, p.Ploidy; scope,
                               timescale=:multi_generation)
end

# --- DirectionalAdaptiveEffectiveSize ---

function EcologicalInterfaces.effective_size(def::DirectionalAdaptiveEffectiveSize,
                                             w0::World, w1::World;
                                             dt::Integer=max(1, w1.gen - w0.gen),
                                             scope::Symbol=:local)
    dt_i = Int(dt)
    dt_i >= 1 || throw(ArgumentError("dt must be >= 1, got $dt"))
    G0 = _gmatrix_of_world(w0)
    G1 = _gmatrix_of_world(w1)
    a0 = adaptive_variance(G0, def.selection_gradient)
    a1 = adaptive_variance(G1, def.selection_gradient)
    ts = dt_i == 1 ? :contemporary : :multi_generation
    return _retention_estimate(def, a0, a1, dt_i, w0.p.Ploidy; scope, timescale=ts)
end

function EcologicalInterfaces.effective_size(def::DirectionalAdaptiveEffectiveSize,
                                             p::Params, res::NamedTuple;
                                             scope::Symbol=:local)
    haskey(res, :gmatrix) ||
        throw(ArgumentError("multi-trait trajectory NamedTuple must contain :gmatrix"))
    gm = res.gmatrix
    gens = haskey(res, :gen) ? res.gen : collect(0:(length(gm) - 1))
    length(gm) >= 2 ||
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:multi_generation,
                                     ploidy=p.Ploidy,
                                     notes="fewer than two gmatrix snapshots")
    a_vals = Float64[adaptive_variance(G, def.selection_gradient) for G in gm]
    i0 = findfirst(v -> isfinite(v) && v > 0.0, a_vals)
    i1 = length(a_vals)
    if i0 === nothing || i1 <= i0
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:multi_generation,
                                     ploidy=p.Ploidy,
                                     notes="zero initial directional adaptive variance A(E) == 0")
    end
    dt = max(1, Int(gens[i1]) - Int(gens[i0]))
    return _retention_estimate(def, a_vals[i0], a_vals[i1], dt, p.Ploidy; scope,
                               timescale=:multi_generation)
end

# --- CoalescentEffectiveSize ---

function _pairwise_diversity_load(st::DeleteriousLoadState)
    L = size(st.hap, 1)
    N = st.N
    n_hap = 2 * N
    n_hap <= 1 && return 0.0
    denom = Float64(n_hap * (n_hap - 1))
    pi_sum = 0.0
    @inbounds for l in 1:L
        c1 = 0
        for i in 1:N
            c1 += Int(st.hap[l, 1, i] != 0) + Int(st.hap[l, 2, i] != 0)
        end
        pi_sum += (2.0 * c1 * (n_hap - c1)) / denom
    end
    return pi_sum / L
end

function EcologicalInterfaces.effective_size(def::CoalescentEffectiveSize,
                                             st::DeleteriousLoadState;
                                             scope::Symbol=:global)
    mu = def.mutation_rate === nothing ? st.spec.mutation_rate : def.mutation_rate
    (mu > 0.0 && isfinite(mu)) ||
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:historical, ploidy=2,
                                     notes="positive mutation_rate required to convert pairwise diversity pi to N_{e,C}")
    pi_val = _pairwise_diversity_load(st)
    return effective_size(CoalescentEffectiveSize(; mutation_rate=mu), pi_val; scope,
                          timescale=:historical, ploidy=2)
end

function _mean_coalescence_stat(stat, scope::Symbol)
    vals = Float64[]
    S = stat.S
    if scope === :local
        for a in 1:min(size(S, 1), size(S, 2))
            v = S[a, a]
            isfinite(v) && push!(vals, Float64(v))
        end
    else
        for v in S
            isfinite(v) && push!(vals, Float64(v))
        end
    end
    if isempty(vals)
        for v in stat.W
            isfinite(v) && push!(vals, Float64(v))
        end
    end
    return isempty(vals) ? NaN : mean(vals)
end

function EcologicalInterfaces.effective_size(def::CoalescentEffectiveSize, ped::Pedigree;
                                             scope::Symbol=:global)
    pc = pair_coalescence(ped)
    t = pc.t
    t >= 1 ||
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:historical,
                                     ploidy=ped.ploidy,
                                     notes="pedigree has fewer than 1 recorded generation")
    F_t = _mean_coalescence_stat(coalescence_cdf(pc, t), scope)
    if !isfinite(F_t)
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:historical,
                                     ploidy=ped.ploidy,
                                     notes="no pairwise coalescence comparisons available")
    end
    c_rate = if F_t <= 0.0
        0.0
    elseif F_t < 1.0
        1.0 - (1.0 - F_t)^(1.0 / t)
    else
        t_bar = _mean_coalescence_stat(coalescence_mean(pc), scope)
        (isfinite(t_bar) && t_bar > 0.0) ? (1.0 / t_bar) : NaN
    end
    if !isfinite(c_rate)
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:historical,
                                     ploidy=ped.ploidy,
                                     notes="mean pairwise coalescence time undefined or zero")
    end
    return effective_size(CoalescentEffectiveSize(), c_rate; scope, timescale=:historical,
                          ploidy=ped.ploidy)
end

function EcologicalInterfaces.effective_size(def::CoalescentEffectiveSize, w::World;
                                             scope::Symbol=:global)
    if w.anc !== nothing
        return effective_size(def, w.anc.ped; scope)
    end
    G = genomes(w)
    P = w.p.Ploidy
    L = w.p.NoQTL
    N = w.N
    n_hap = P * N
    n_hap <= 1 &&
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:historical, ploidy=P,
                                     notes="insufficient gene copies to estimate pairwise diversity")
    mu = def.mutation_rate === nothing ? w.p.MutationRatePerGamete : def.mutation_rate
    (mu > 0.0 && isfinite(mu)) ||
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:historical, ploidy=P,
                                     notes="positive mutation_rate required")
    pi_sum = 0.0
    counts = Dict{Float64,Int}()
    denom = Float64(n_hap * (n_hap - 1))
    for l in 1:L
        empty!(counts)
        if w.p.NoTraits == 1
            @inbounds for i in 1:N, c in 1:P
                v = G[l, c, i]
                counts[v] = get(counts, v, 0) + 1
            end
        else
            @inbounds for i in 1:N, c in 1:P
                v = G[1, l, c, i]
                counts[v] = get(counts, v, 0) + 1
            end
        end
        same_pairs = 0.0
        for cnt in values(counts)
            same_pairs += Float64(cnt * (cnt - 1))
        end
        pi_sum += 1.0 - same_pairs / denom
    end
    pi_val = pi_sum / L
    return effective_size(CoalescentEffectiveSize(; mutation_rate=mu), pi_val; scope,
                          timescale=:historical, ploidy=P)
end

# --- ProportionalEffectiveSize ---

function EcologicalInterfaces.effective_size(def::ProportionalEffectiveSize, w::World;
                                             scope::Symbol=:local)
    return effective_size(def, w.N; scope, ploidy=w.p.Ploidy)
end

function EcologicalInterfaces.effective_size(def::ProportionalEffectiveSize, p::Params;
                                             scope::Symbol=:local)
    return effective_size(def, p.PopSize; scope, ploidy=p.Ploidy)
end

# --- TemporalHarmonicEffectiveSize ---

function EcologicalInterfaces.effective_size(def::TemporalHarmonicEffectiveSize, p::Params,
                                             res::NamedTuple; scope::Symbol=:local)
    series = if def.inner isa ProportionalEffectiveSize && haskey(res, :popsize)
        Float64[max(1.0, def.inner.rho * Float64(n)) for n in res.popsize if n > 0]
    elseif haskey(res, :nsurv)
        Float64[Float64(n) for n in res.nsurv if n > 0]
    elseif haskey(res, :popsize)
        Float64[Float64(n) for n in res.popsize if n > 0]
    else
        throw(ArgumentError("trajectory NamedTuple must contain :nsurv or :popsize"))
    end
    isempty(series) &&
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:multi_generation,
                                     ploidy=p.Ploidy,
                                     notes="no positive population-size steps")
    src = def.inner isa ProportionalEffectiveSize ? :imposed : :estimated
    return cumulative_effective_size(series; exact=def.exact, ploidy=p.Ploidy,
                                     definition=def, scope, source=src)
end

function EcologicalInterfaces.effective_size(def::TemporalHarmonicEffectiveSize,
                                             ws::AbstractVector{World};
                                             scope::Symbol=:local)
    isempty(ws) && throw(ArgumentError("world trajectory must be non-empty"))
    ploidy = first(ws).p.Ploidy
    series = Float64[]
    if def.inner isa ProportionalEffectiveSize
        for w in ws
            w.N > 0 && push!(series, max(1.0, def.inner.rho * w.N))
        end
        src = :imposed
    else
        for w in ws
            n = w.nsurv > 0 ? w.nsurv : w.N
            n > 0 && push!(series, Float64(n))
        end
        src = :estimated
    end
    isempty(series) &&
        return EffectiveSizeEstimate(NaN, NaN, def; scope, timescale=:multi_generation,
                                     ploidy, notes="no extant snapshots")
    return cumulative_effective_size(series; exact=def.exact, ploidy, definition=def, scope,
                                     source=src)
end

# ==============================================================================
# 2. Eco-Evolutionary Resilience Definitions
# ==============================================================================

function EcologicalInterfaces.evaluate_resilience(def::CriticalSpeedResilience, p::Params;
                                                  drift::Bool=true, ne::Symbol=:breeders)
    if drift
        dcr = drift_critical_rate(p; ne)
        return ResilienceEstimate(dcr.k, def, :critical_speed;
                                  metadata=(; VG=dcr.VG, lag=dcr.λ, breeders=dcr.n,
                                            popsize=dcr.N, Wbar=dcr.Wbar, drift=true,
                                            sustainable=abs(p.MoveFitnessSD) < dcr.k))
    else
        k = sustainable_rate(p; VG=geneticVar(p))
        return ResilienceEstimate(k, def, :critical_speed;
                                  metadata=(; drift=false,
                                            sustainable=abs(p.MoveFitnessSD) < k))
    end
end

function EcologicalInterfaces.evaluate_resilience(def::PersistenceResilience, p::Params;
                                                  n_reps::Integer=30,
                                                  rng::AbstractRNG=Xoshiro(1),
                                                  init::Symbol=:zero,
                                                  burnin::Union{Nothing,Integer}=nothing)
    R = Int(n_reps)
    R >= 1 || throw(ArgumentError("n_reps must be >= 1, got $n_reps"))
    H = max(1, round(Int, def.horizon))
    p_run = Params(p; NoGenerations=H, Sample=max(1, p.Sample))
    persisted = 0
    for _ in 1:R
        sd = Int(rand(rng, UInt32))
        out = simulate(p_run; seed=sd, init, burnin)
        final_n = out.extinct ? 0 :
                  (isempty(out.popsize) ? p_run.PopSize : out.popsize[end])
        if !out.extinct && final_n > def.threshold
            persisted += 1
        end
    end
    prob = persisted / R
    return ResilienceEstimate(prob, def, :persistence_probability; horizon=Float64(H),
                              metadata=(; n_reps=R, threshold=def.threshold,
                                        extinction_prob=1.0 - prob))
end

function EcologicalInterfaces.evaluate_resilience(def::EvolutionaryRescueResilience,
                                                  p::Params; n_reps::Integer=30,
                                                  rng::AbstractRNG=Xoshiro(1),
                                                  initial_vg::Union{Nothing,Real}=nothing)
    R = Int(n_reps)
    R >= 1 || throw(ArgumentError("n_reps must be >= 1, got $n_reps"))
    H = max(1, round(Int, def.horizon))
    p_evo = Params(p; NoGenerations=H, Sample=max(1, min(p.Sample, H)))
    vg0 = initial_vg === nothing ? geneticVar(p_evo) : Float64(initial_vg)
    allele_sd = vg0 > 0.0 ? sqrt(vg0 / (p_evo.Ploidy * p_evo.NoQTL)) : 0.0
    p_cf = Params(p_evo; MutationScalar=0.0, InitFitnessSD=initFitSD(p_evo))

    evo_persisted = 0
    cf_persisted = 0
    for _ in 1:R
        sd = Int(rand(rng, UInt32))
        w_evo = World(p_evo)
        rng_e = MersenneTwister(sd)
        if allele_sd > 0.0 && p_evo.NoTraits == 1
            setgenomes!(w_evo,
                        allele_sd .* randn(rng_e, p_evo.NoQTL, p_evo.Ploidy, p_evo.PopSize))
        end
        out_e = run!(w_evo, rng_e; record=true)
        end_ne = out_e.extinct ? 0 :
                 (isempty(out_e.popsize) ? p_evo.PopSize : out_e.popsize[end])
        if !out_e.extinct && end_ne > def.threshold
            evo_persisted += 1
        end

        w_cf = World(p_cf)
        rng_c = MersenneTwister(sd)
        out_c = run!(w_cf, rng_c; record=true)
        end_nc = out_c.extinct ? 0 :
                 (isempty(out_c.popsize) ? p_cf.PopSize : out_c.popsize[end])
        if !out_c.extinct && end_nc > def.threshold
            cf_persisted += 1
        end
    end
    p_e = evo_persisted / R
    p_c = cf_persisted / R
    return ResilienceEstimate(p_e, def, :evolutionary_rescue_probability;
                              horizon=Float64(H),
                              counterfactual=p_c,
                              metadata=(; rescue_benefit=p_e - p_c, n_reps=R,
                                        threshold=def.threshold, initial_vg=vg0))
end
