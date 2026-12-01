# Marker-based genomic selection: RR-BLUP / ridge regression marker effect estimation,
# Genomic Estimated Breeding Values (GEBV), prediction accuracy r(GEBV, TBV), and
# truncation / weighted selection on GEBV.

"""
    GenomicModel

Fitted RR-BLUP / ridge regression genomic prediction model from
[`fit_genomic_model`](@ref):

```math
\\hat{u} = (Z^\\top Z + \\lambda I)^{-1} Z^\\top (y - \\bar{y}),
\\qquad
\\widehat{\\text{GEBV}} = \\bar{y} + Z_c \\hat{u}.
```

# Fields
- `intercept::Float64`: training phenotype mean ``\\bar{y}``.
- `marker_effects::Vector{Float64}`: estimated marker effects ``\\hat{u}``.
- `marker_means::Vector{Float64}`: training column means used for centering when
  `centered == true`.
- `lambda::Float64`: ridge penalty parameter ``\\lambda = \\sigma_e^2 / \\sigma_u^2 > 0``.
- `loci::Vector{Int}`: locus indices corresponding to columns of ``Z``.
- `centered::Bool`: whether marker columns were centered before fitting.
- `n_train::Int`: number of training individuals.
"""
struct GenomicModel
    intercept::Float64
    marker_effects::Vector{Float64}
    marker_means::Vector{Float64}
    lambda::Float64
    loci::Vector{Int}
    centered::Bool
    n_train::Int
end

"""
    marker_matrix(w::World; loci=1:w.p.NoQTL) -> Matrix{Float64}
    marker_matrix(st::DeleteriousLoadState) -> Matrix{Float64}

Extract an `N × M` (individuals × markers) numerical genotype matrix `Z` from `w` (summing
allelic values across chromosomes at each locus in `loci`) or from a
[`DeleteriousLoadState`](@ref) (biallelic dosage `0/1/2`).
"""
function marker_matrix(w::World; loci::AbstractVector{<:Integer}=1:w.p.NoQTL)
    w.p.NoTraits == 1 ||
        throw(ArgumentError("marker_matrix on World currently supports NoTraits == 1"))
    G = genomes(w)
    L, P, N = size(G)
    ls = Int.(loci)
    all(l -> 1 <= l <= L, ls) ||
        throw(ArgumentError("loci must lie in 1:$L"))
    M = length(ls)
    Z = Matrix{Float64}(undef, N, M)
    @inbounds for j in 1:M
        l = ls[j]
        for i in 1:N
            Z[i, j] = P == 2 ? (G[l, 1, i] + G[l, 2, i]) : G[l, 1, i]
        end
    end
    return Z
end

function marker_matrix(st::DeleteriousLoadState)
    L = size(st.hap, 1)
    N = st.N
    Z = Matrix{Float64}(undef, N, L)
    @inbounds for l in 1:L, i in 1:N
        Z[i, l] = Float64(st.hap[l, 1, i] != 0) + Float64(st.hap[l, 2, i] != 0)
    end
    return Z
end

"""
    fit_genomic_model(Z::AbstractMatrix{<:Real}, y::AbstractVector{<:Real};
                      lambda=nothing, heritability=nothing, center::Bool=true,
                      loci=collect(1:size(Z, 2))) -> GenomicModel
    fit_genomic_model(w::World; loci=1:w.p.NoQTL, lambda=nothing,
                      heritability=w.p.Heritability, center::Bool=true) -> GenomicModel

Fit an RR-BLUP / ridge regression genomic prediction model
``\\hat{u} = (Z^\\top Z + \\lambda I)^{-1} Z^\\top (y - \\bar{y})``.

When `lambda === nothing`:
- If `heritability` ``h^2 \\in (0, 1)`` is supplied, uses the variance-component RR-BLUP
  scaling ``\\lambda = \\frac{1 - h^2}{h^2} \\cdot \\frac{1}{N} \\operatorname{tr}(Z_c^\\top Z_c)``.
- Otherwise defaults to `lambda = 1.0`.

Automatically uses the exact Woodbury dual identity
``Z^\\top (Z Z^\\top + \\lambda I_N)^{-1} (y - \\bar{y})`` when ``M > N`` for speed and
numerical stability.
"""
function fit_genomic_model(Z::AbstractMatrix{<:Real}, y::AbstractVector{<:Real};
                           lambda::Union{Nothing,Real}=nothing,
                           heritability::Union{Nothing,Real}=nothing, center::Bool=true,
                           loci::AbstractVector{<:Integer}=collect(1:size(Z, 2)))
    N, M = size(Z)
    N >= 2 ||
        throw(ArgumentError("fit_genomic_model requires at least 2 individuals, got $N"))
    M >= 1 || throw(ArgumentError("fit_genomic_model requires at least 1 marker, got $M"))
    length(y) == N ||
        throw(DimensionMismatch("length(y) ($(length(y))) must match rows of Z ($N)"))
    length(loci) == M ||
        throw(DimensionMismatch("length(loci) ($(length(loci))) must match columns of Z ($M)"))

    Zf = Matrix{Float64}(Z)
    yf = Float64.(collect(y))
    all(isfinite, Zf) || throw(ArgumentError("marker matrix Z must contain finite values"))
    all(isfinite, yf) ||
        throw(ArgumentError("phenotype vector y must contain finite values"))

    ybar = mean(yf)
    yc = yf .- ybar
    z_means = zeros(Float64, M)
    Zc = copy(Zf)
    if center
        @inbounds for j in 1:M
            mj = mean(@view Zf[:, j])
            z_means[j] = mj
            for i in 1:N
                Zc[i, j] -= mj
            end
        end
    end

    λ = if lambda !== nothing
        lv = Float64(lambda)
        (isfinite(lv) && lv > 0.0) ||
            throw(ArgumentError("lambda must be finite and positive, got $lambda"))
        lv
    elseif heritability !== nothing
        h2 = Float64(heritability)
        (isfinite(h2) && 0.0 < h2 < 1.0) ||
            throw(ArgumentError("heritability must lie strictly in (0, 1) when auto-selecting lambda, got $heritability"))
        tr_z = sum(abs2, Zc) / N
        tr_z > 0.0 ? ((1.0 - h2) / h2) * tr_z : 1.0
    else
        1.0
    end

    # Exact primal (M <= N) or Woodbury dual (M > N) ridge solution
    u_hat = if M <= N
        A = Zc' * Zc
        @inbounds for j in 1:M
            A[j, j] += λ
        end
        cholesky(Symmetric(A)) \ (Zc' * yc)
    else
        K = Zc * Zc'
        @inbounds for i in 1:N
            K[i, i] += λ
        end
        Zc' * (cholesky(Symmetric(K)) \ yc)
    end

    return GenomicModel(ybar, u_hat, z_means, λ, Int.(collect(loci)), center, N)
end

function fit_genomic_model(w::World; loci::AbstractVector{<:Integer}=1:w.p.NoQTL,
                           lambda::Union{Nothing,Real}=nothing,
                           heritability::Union{Nothing,Real}=w.p.Heritability,
                           center::Bool=true)
    Z = marker_matrix(w; loci)
    y = w.phenotype[1:w.N]
    eff_h2 = (lambda === nothing && heritability !== nothing && 0.0 < heritability < 1.0) ?
             heritability : nothing
    return fit_genomic_model(Z, y; lambda, heritability=eff_h2, center, loci)
end

"""
    predict_gebv(model::GenomicModel, Z::AbstractMatrix{<:Real};
                 include_intercept::Bool=true) -> Vector{Float64}
    predict_gebv(model::GenomicModel, w::World;
                 include_intercept::Bool=true) -> Vector{Float64}

Predict Genomic Estimated Breeding Values (GEBV) for individuals with marker matrix `Z`
(`N × M`) or living adults of [`World`](@ref) `w`.
"""
function predict_gebv(model::GenomicModel, Z::AbstractMatrix{<:Real};
                      include_intercept::Bool=true)
    N, M = size(Z)
    M == length(model.marker_effects) ||
        throw(DimensionMismatch("Z has $M markers, expected $(length(model.marker_effects))"))
    gebv = Vector{Float64}(undef, N)
    base = include_intercept ? model.intercept : 0.0
    u = model.marker_effects
    zm = model.marker_means
    centered = model.centered
    @inbounds for i in 1:N
        acc = base
        if centered
            for j in 1:M
                acc += (Float64(Z[i, j]) - zm[j]) * u[j]
            end
        else
            for j in 1:M
                acc += Float64(Z[i, j]) * u[j]
            end
        end
        gebv[i] = acc
    end
    return gebv
end

function predict_gebv(model::GenomicModel, w::World; include_intercept::Bool=true)
    Z = marker_matrix(w; loci=model.loci)
    return predict_gebv(model, Z; include_intercept)
end

"""
    prediction_accuracy(gebv::AbstractVector{<:Real}, tbv::AbstractVector{<:Real}) -> Float64

Genomic prediction accuracy ``r(\\text{GEBV}, \\text{TBV})`` (Pearson correlation between
predicted GEBV and true breeding values TBV). Returns `NaN` if either vector has zero
variance.
"""
function prediction_accuracy(gebv::AbstractVector{<:Real}, tbv::AbstractVector{<:Real})
    length(gebv) == length(tbv) ||
        throw(DimensionMismatch("gebv ($(length(gebv))) and tbv ($(length(tbv))) must have equal length"))
    length(gebv) < 2 && return NaN
    g = Float64.(collect(gebv))
    t = Float64.(collect(tbv))
    (std(g) > 0.0 && std(t) > 0.0) || return NaN
    return cor(g, t)
end

"""
    genomic_selection!(w::World, model::GenomicModel, rng::AbstractRNG=Xoshiro(1);
                       mode::Symbol=:truncation, proportion::Real=0.25,
                       n_selected::Union{Nothing,Integer}=nothing,
                       direction::Symbol=:high, target::Union{Nothing,Real}=nothing,
                       intensity::Real=1.0, width::Real=w.ω,
                       reproduce::Bool=false) -> NamedTuple
    genomic_selection!(w::World, rng::AbstractRNG=Xoshiro(1);
                       loci=1:w.p.NoQTL, lambda=nothing, kwargs...) -> NamedTuple

Select breeders in `w` based on Genomic Estimated Breeding Values (GEBV) from `model` (or
from an RR-BLUP model fitted directly to `w` when `model` is omitted):

- `mode = :truncation` (default): retains the top `n_selected` (or `round(Int, proportion *
  w.N)`, at least `w.p.Ploidy`) individuals ranked by GEBV (`direction = :high`, `:low`, or
  `:stabilizing` around `target`), updating `w.survivors`, `w.nsurv`, and `w.weighted = false`.
- `mode = :weighted`: sets positive mating weights in `w.fitness` proportional to
  `exp(intensity * z_score(score))` (or `exp(-(gebv - target)^2 / (2 * width^2))` when
  `direction = :stabilizing`), updating `w.survivors = 1:w.N`, `w.cumw`, `w.wsum`, and
  `w.weighted = true` for weighted reproduction.

Set `reproduce = true` to immediately run `reproduce!`, `mutate!`, `swapbuffers!`, and
`develop!`. Returns `(; gebv, selected, accuracy, selection_differential, model)`.
"""
function genomic_selection!(w::World, model::GenomicModel, rng::AbstractRNG=Xoshiro(1);
                            mode::Symbol=:truncation, proportion::Real=0.25,
                            n_selected::Union{Nothing,Integer}=nothing,
                            direction::Symbol=:high, target::Union{Nothing,Real}=nothing,
                            intensity::Real=1.0, width::Real=w.ω, reproduce::Bool=false)
    mode in (:truncation, :weighted) ||
        throw(ArgumentError("mode must be :truncation or :weighted, got :$mode"))
    direction in (:high, :low, :stabilizing) ||
        throw(ArgumentError("direction must be :high, :low, or :stabilizing; got :$direction"))
    N = w.N
    N >= w.p.Ploidy || (w.extinct=true;
     return (; gebv=Float64[], selected=Int[], accuracy=NaN,
             selection_differential=NaN, model))

    gebv = predict_gebv(model, w)
    tbv = w.genotype[1:N]
    acc = prediction_accuracy(gebv, tbv)

    scores = if direction === :high
        copy(gebv)
    elseif direction === :low
        .-gebv
    else
        tgt = target === nothing ? w.θ : Float64(target)
        .-abs.(gebv .- tgt)
    end

    if mode === :truncation
        nsel = if n_selected !== nothing
            clamp(Int(n_selected), w.p.Ploidy, N)
        else
            prop = Float64(proportion)
            (isfinite(prop) && 0.0 < prop <= 1.0) ||
                throw(ArgumentError("proportion must lie in (0, 1], got $proportion"))
            clamp(round(Int, prop * N), w.p.Ploidy, N)
        end
        ord = sortperm(scores; rev=true)
        sel = sort!(ord[1:nsel])
        empty!(w.survivors)
        append!(w.survivors, sel)
        w.nsurv = nsel
        w.weighted = false
        @inbounds for i in 1:N
            w.fitness[i] = 0.0
        end
        @inbounds for i in sel
            w.fitness[i] = 1.0
        end
        sel_diff = mean(tbv[sel]) - mean(tbv)
    else
        if direction === :stabilizing
            tgt = target === nothing ? w.θ : Float64(target)
            ω_f = Float64(width)
            (isfinite(ω_f) && ω_f > 0.0) ||
                throw(ArgumentError("width must be positive and finite, got $width"))
            @inbounds for i in 1:N
                d = gebv[i] - tgt
                w.fitness[i] = exp(-0.5 * (d * d) / (ω_f * ω_f))
            end
        else
            β = Float64(intensity)
            (isfinite(β) && β >= 0.0) ||
                throw(ArgumentError("intensity must be finite and non-negative, got $intensity"))
            sd_s = std(scores)
            mu_s = mean(scores)
            @inbounds for i in 1:N
                z = sd_s > 0.0 ? (scores[i] - mu_s) / sd_s : 0.0
                w.fitness[i] = exp(clamp(β * z, -50.0, 50.0))
            end
        end
        empty!(w.survivors)
        weigh!(w)
        sel = copy(w.survivors)
        sel_diff = w.wsum > 0.0 ?
                   (sum(w.fitness[i] * tbv[i] for i in 1:N) / w.wsum - mean(tbv)) : 0.0
    end

    if reproduce && !w.extinct
        reproduce!(w, rng)
        if !w.extinct
            mutate!(w, rng)
            swapbuffers!(w)
            w.gen += 1
            develop!(w)
        end
    end

    return (; gebv, selected=sel, accuracy=acc, selection_differential=sel_diff, model)
end

function genomic_selection!(w::World, rng::AbstractRNG=Xoshiro(1);
                            loci::AbstractVector{<:Integer}=1:w.p.NoQTL,
                            lambda::Union{Nothing,Real}=nothing,
                            heritability::Union{Nothing,Real}=w.p.Heritability,
                            center::Bool=true, kwargs...)
    model = fit_genomic_model(w; loci, lambda, heritability, center)
    return genomic_selection!(w, model, rng; kwargs...)
end
