# The lowering to Eidos for several traits: a second table of Eidos images for the same
# steps of the same life cycle. An individual carries its two chromosomes as `a0` and
# `a1`, L·NT values each, locus by locus with the NT effects of a locus together (the
# kernel's layout, blocks.jl); the optimum THETA is a vector of NT on the deme's
# subpopulation. `slim_script` uses this table when `NoTraits > 1`; the one-trait table
# (eidos.jl) and its output are untouched. The constants are NT, SINV (the inverse of the
# fitness function's shape S, Ω = OMEGA² S, row by row), MUTCOV (the covariance of one
# mutation's effects, M/(2·L·rate)) and UDIR (the unit direction the optimum moves in).
# The segments of `select` and `reproduce` that the fecundity splice replaces are the
# one-trait table's, verbatim, so `Selection = :fecundity` lowers here too.

"What Eidos code at each stage of the life cycle of several traits can rely on, for the deme `@POP@`."
const EIDOS_TRAIT_SCOPE = Dict(
    :Zygotes => "the individuals of @POP@ carry a0 and a1, L·NT values each; @POP@ holds THETA (NT values), OMEGA and extinct",
    :Adults => "adults_@POP@, a0_@POP@, a1_@POP@, na_@POP@, G_@POP@, env_@POP@ and pheno_@POP@ (NT × na matrices: trait by individual)",
    :Survivors => "W_@POP@, survived_@POP@, sidx_@POP@ and ns_@POP@ ≥ 2 (and, when a model or step has fecundity selection, weighted_@POP@, sw_@POP@ and nw_@POP@)",
    :Offspring => "c0_@POP@ and c1_@POP@, the offspring's chromosomes (L·NT values per offspring)"
)

const EIDOS_TRAIT_VIABILITY_REPRODUCE = """
    // reproduce: NOFF offspring of two distinct survivors; each gamete copies a parental
    // chromosome, switching strands at most once, as QTSim does; a locus carries its NT
    // effects together   [Survivors → Offspring]
    NOFF_@POP@ = N;
    if (demography == "beverton_holt")
        NOFF_@POP@ = min(N, rpois(1, growthRate * ns_@POP@ / (1 + (growthRate - 1) * ns_@POP@ / N)));
    if (NOFF_@POP@ == 0) { @POP@.setValue("extinct", T); adults_@POP@.fitnessScaling = 0.0; break; }
    i1_@POP@ = rdunif(NOFF_@POP@, 0, ns_@POP@ - 1);
    i2_@POP@ = rdunif(NOFF_@POP@, 0, ns_@POP@ - 1);
    dup_@POP@ = which(i1_@POP@ == i2_@POP@);
    while (size(dup_@POP@) > 0) { i2_@POP@[dup_@POP@] = rdunif(size(dup_@POP@), 0, ns_@POP@ - 1); dup_@POP@ = which(i1_@POP@ == i2_@POP@); }
    par_@POP@ = c(sidx_@POP@[i1_@POP@], sidx_@POP@[i2_@POP@]);                        // the parent of each of the 2N gametes
    npts_@POP@ = rpois(2 * NOFF_@POP@, RECOMB);                        // crossover points drawn for each gamete
    first_@POP@ = runif(2 * NOFF_@POP@) < 0.5;                         // T: the gamete starts on the parent's a0
    cut_@POP@ = rep(L - 1, 2 * NOFF_@POP@);                            // the last locus taken from the starting strand
    for (j_@POP@ in which(npts_@POP@ > 0 & npts_@POP@ < L)) cut_@POP@[j_@POP@] = min(sample(0:(L - 2), npts_@POP@[j_@POP@]));
    loc_@POP@ = rep(0:(L - 1), 2 * NOFF_@POP@);
    from0_@POP@ = (loc_@POP@ <= repEach(cut_@POP@, L)) == repEach(first_@POP@, L); // per gamete and locus: T takes a0
    at_@POP@ = repEach(repEach(par_@POP@ * L, L) + loc_@POP@, NT) * NT + rep(0:(NT - 1), 2 * NOFF_@POP@ * L);
    g_@POP@ = ifelse(repEach(from0_@POP@, NT), a0_@POP@[at_@POP@], a1_@POP@[at_@POP@]);
    c0_@POP@ = g_@POP@[0:(NOFF_@POP@ * L * NT - 1)];
    c1_@POP@ = g_@POP@[(NOFF_@POP@ * L * NT):(2 * NOFF_@POP@ * L * NT - 1)];
"""

eidos_viability_reproduce(::TraitModel) = EidosCode(:reproduce, EIDOS_TRAIT_VIABILITY_REPRODUCE)

"The Eidos image of each step of the life cycle of several traits, by name."
eidos_trait_images() = Dict{Symbol, Any}(
    :develop => EidosCode(
        :develop, """
            // develop: genotype the sum of the effect vectors, phenotype genotype + e with
            // e ~ N(0, V_E I); G, env and pheno are NT × na matrices   [Zygotes → Adults]
            adults_@POP@ = @POP@.individuals;
            na_@POP@ = size(adults_@POP@);
            a0_@POP@ = adults_@POP@.getValue("a0");
            a1_@POP@ = adults_@POP@.getValue("a1");
            gm_@POP@ = matrix(a0_@POP@ + a1_@POP@, nrow = NT * L);
            gsum_@POP@ = NULL;
            for (r_@POP@ in 0:(NT - 1)) gsum_@POP@ = c(gsum_@POP@, colSums(gm_@POP@[seq(r_@POP@, NT * L - 1, by = NT), ]));
            G_@POP@ = matrix(gsum_@POP@, nrow = NT, byrow = T);
            env_@POP@ = matrix(rnorm(NT * na_@POP@, 0.0, ESD), nrow = NT);
            pheno_@POP@ = G_@POP@ + env_@POP@;
            genotype_@POP@ = drop(G_@POP@[0, ]);
        """
    ),
    :select => EidosCode(
        :select, """
            // select: move the optimum along UDIR, multivariate Gaussian fitness with QTSim's 0.4,
            // W = exp(-(z - θ)' S⁻¹ (z - θ) / 2 OMEGA²) / (0.4 √(2π)), viability   [Adults → Survivors]
            THETA_@POP@ = @POP@.getValue("THETA");
            OMEGA_@POP@ = @POP@.getValue("OMEGA");
            zbar_@POP@ = rowSums(pheno_@POP@) / na_@POP@;
            if (moveGen >= 0 & gen >= moveGen) {
                if (moveType == "phenotype") THETA_@POP@ = zbar_@POP@ + sqrt(VP) * moveSD * UDIR;
                else if (moveType == "fitness") THETA_@POP@ = zbar_@POP@ + OMEGA_@POP@ * moveSD * UDIR;
                else THETA_@POP@ = THETA_@POP@ + moveSD * UDIR;
                @POP@.setValue("THETA", THETA_@POP@);
            }
            D_@POP@ = pheno_@POP@ - matrix(rep(THETA_@POP@, na_@POP@), nrow = NT);
            Q_@POP@ = colSums(D_@POP@ * matrixMult(matrix(SINV, nrow = NT, byrow = T), D_@POP@));
            W_@POP@ = drift ? rep(1.0, size(adults_@POP@)) else exp(-0.5 * Q_@POP@ / OMEGA_@POP@^2) / (0.4 * sqrt(2 * PI));
            survived_@POP@ = runif(size(adults_@POP@)) < W_@POP@;
            sidx_@POP@ = which(survived_@POP@);
            ns_@POP@ = size(sidx_@POP@);
            if (ns_@POP@ < 2) { @POP@.setValue("extinct", T); adults_@POP@.fitnessScaling = 0.0; break; }
        """
    ),
    :reproduce => eidos_fecundity_reproduce(EIDOS_TRAIT_VIABILITY_REPRODUCE),
    :record => EidosCode(
        :record, """
            // record: the parent generation's statistics, every `sampleEvery` generations: QTSim's
            // columns for trait 1, then the trait means, the G matrix (upper triangle, row by row)
            // and the optimum   [Offspring → Offspring]
            if (gen % sampleEvery == 0) {
                zb_@POP@ = rowSums(pheno_@POP@) / na_@POP@;
                gv_@POP@ = NULL;
                for (r_@POP@ in 0:(NT - 1)) for (s_@POP@ in r_@POP@:(NT - 1)) gv_@POP@ = c(gv_@POP@, cov(drop(G_@POP@[r_@POP@, ]), drop(G_@POP@[s_@POP@, ])));
                catn(gen + "\\t" + zb_@POP@[0] + "\\t" + gv_@POP@[0] + "\\t" + ns_@POP@ + "\\t" + @POP@.getValue("THETA")[0] + "\\t" + @POP@.getValue("OMEGA") + ((DEMES > 1) ? "\\t" + @POP@.id else "") + ((demography != "fixed") ? "\\t" + size(adults_@POP@) else "") + "\\t" + paste(zb_@POP@, sep = "\\t") + "\\t" + paste(gv_@POP@, sep = "\\t") + "\\t" + paste(@POP@.getValue("THETA"), sep = "\\t"));
            }
        """
    ),
    :rescale => EidosCode(
        :rescale, """
            // rescale: the scheduled change of the fitness width, from the next generation; Ω = OMEGA² S   [Offspring → Offspring]
            if (gen == changeGen) @POP@.setValue("OMEGA", changeSD);
        """
    ),
    :mutate => EidosCode(
        :mutate, """
            // mutate: Poisson(L·rate) mutations per offspring chromosome, each adding a draw from
            // N(0, MUTCOV) to the NT effects of a random locus   [Offspring → Offspring]
            k0_@POP@ = rpois(NOFF_@POP@, L * rate);
            k1_@POP@ = rpois(NOFF_@POP@, L * rate);
            if (sum(k0_@POP@) > 0) {
                at_@POP@ = repEach(0:(NOFF_@POP@ - 1), k0_@POP@) * L + rdunif(sum(k0_@POP@), 0, L - 1);
                eff_@POP@ = rmvnorm(sum(k0_@POP@), rep(0.0, NT), MUTCOV);
                for (j_@POP@ in seqAlong(at_@POP@)) { x_@POP@ = at_@POP@[j_@POP@] * NT + 0:(NT - 1); c0_@POP@[x_@POP@] = c0_@POP@[x_@POP@] + drop(eff_@POP@[j_@POP@, ]); }
            }
            if (sum(k1_@POP@) > 0) {
                at_@POP@ = repEach(0:(NOFF_@POP@ - 1), k1_@POP@) * L + rdunif(sum(k1_@POP@), 0, L - 1);
                eff_@POP@ = rmvnorm(sum(k1_@POP@), rep(0.0, NT), MUTCOV);
                for (j_@POP@ in seqAlong(at_@POP@)) { x_@POP@ = at_@POP@[j_@POP@] * NT + 0:(NT - 1); c1_@POP@[x_@POP@] = c1_@POP@[x_@POP@] + drop(eff_@POP@[j_@POP@, ]); }
            }
        """
    ),
    :swap => EidosCode(
        :swap, """
            // swap: the offspring replace their parents   [Offspring → Zygotes]
            kids_@POP@ = @POP@.addEmpty(count = NOFF_@POP@);
            for (k_@POP@ in seqLen(NOFF_@POP@)) {
                kids_@POP@[k_@POP@].setValue("a0", c0_@POP@[(k_@POP@ * L * NT):(k_@POP@ * L * NT + L * NT - 1)]);
                kids_@POP@[k_@POP@].setValue("a1", c1_@POP@[(k_@POP@ * L * NT):(k_@POP@ * L * NT + L * NT - 1)]);
            }
            adults_@POP@.fitnessScaling = 0.0;
        """
    )
)

"The fields of `Params` for several traits, which the demes of a SLiM model share."
const TRAIT_FIELDS = (:NoTraits, :MutCorr, :SelCorr, :MutCov, :SelCov, :MoveDirection, :FluctDirection, :MoveNoiseCov, :MoveNoiseSD)

"""
The constants a SLiM model of several traits adds, as `slim_script`'s `defaults` pairs:
NT, the fitness shape's inverse SINV and the move direction UDIR, and either the
mutational correlation MCORR (M = m·V_E·MCORR) or the mutational covariance MCOV, from
which `initialize()` derives MUTCOV = M/(2·L·rate).
"""
function eidos_trait_constants(p::Params)
    n = p.NoTraits
    Mshape = isempty(p.MutCov) ? ("MCORR" => rowwise(QTLSim.equicorrelation(n, p.MutCorr))) : ("MCOV" => rowwise(p.MutCov))
    return ("NT" => n, "SINV" => rowwise(inv(QTLSim.Symmetric(QTLSim.selection_shape(p)))), "UDIR" => QTLSim.move_direction(p), Mshape)
end

"The Eidos that derives MUTCOV in `initialize()`."
eidos_mutcov(p::Params) = isempty(p.MutCov) ?
    "    defineConstant(\"MUTCOV\", matrix(MCORR, nrow = NT) * ((m / (2 * L * rate)) * VE));   // M/(2·L·rate), M = m·V_E·MCORR\n" :
    "    defineConstant(\"MUTCOV\", matrix(MCOV, nrow = NT) / (2 * L * rate));               // M/(2·L·rate)\n"

"The columns a model of several traits adds to the SLiM output's header, as Eidos: trait means, G's upper triangle, the optimum."
trait_header(n) = " + \"" * join(
    vcat(
        ["\\tz$r" for r in 1:n], ["\\tG$r$s" for r in 1:n for s in r:n],
        ["\\ttheta$r" for r in 1:n]
    )
) * "\""

"The constants of `slim_script` whose values are vectors in every deme, not one value per deme."
const VECTOR_CONSTANTS = ("MIG", "SINV", "UDIR", "MCORR", "MCOV", "FDIR", "NOISEL")

eidos_images(::TraitModel) = eidos_trait_images()

rowwise(A) = vec(permutedims(Matrix{Float64}(A)))
eidos_matrix(A) = "matrix(" * eidos_literal(rowwise(A)) * ", nrow = $(size(A, 1)), byrow = T)"

function eidos_with_params(m::TraitModel, s, c::EidosCode)
    pr = s.params
    get(pr, :CrossoverModel, :qtsim) === :qtsim ||
        throw(ArgumentError("the lowering to Eidos recombines as QTSim does (CrossoverModel = :qtsim); the step $s does not"))
    code = c.code
    n = m.n
    s.name === :select && get(pr, :MoveType, :none) in (:red_noise, :periodic) &&
        (code = eidos_fluctuating_select(m, code).code)
    s.name === :select && haskey(pr, :Selection) &&
        (code = eidos_fecundity_select(code).code)
    # the noise's square root, from the step's covariance, or from its σ and direction
    if haskey(pr, :MoveNoiseCov)
        code = substitute_identifiers(code, ["NOISEROOT" => eidos_matrix(QTLSim.psd_sqrt(pr.MoveNoiseCov))])
    elseif haskey(pr, :MoveNoiseSD) || haskey(pr, :FluctDirection)
        code = substitute_identifiers(code, ["NOISEROOT" => EIDOS_NOISEROOT_DEFAULT])
    end
    θ, Ω = get(pr, :θ, nothing), get(pr, :Ω, nothing)
    ω = Ω === nothing ? get(pr, :ω, nothing) : 1.0
    ω === nothing || (code = replace(code, "@POP@.getValue(\"OMEGA\")" => eidos_literal(ω)))
    θ === nothing || (code = replace(code, "@POP@.getValue(\"THETA\")" => eidos_literal(θ)))
    # the derived constants, from the step's parameters: the inverse fitness shape, the
    # move's direction, and one mutation's covariance (before the constants m and rate are
    # replaced, so that a step's m and rate enter it)
    subs1 = Dict{String, String}()
    Ω === nothing || (subs1["SINV"] = eidos_literal(rowwise(inv(QTLSim.Symmetric(Ω)))))
    haskey(pr, :SelCorr) && (subs1["SINV"] = eidos_literal(rowwise(inv(QTLSim.Symmetric(QTLSim.equicorrelation(n, pr.SelCorr))))))
    haskey(pr, :MoveDirection) && (subs1["UDIR"] = eidos_literal(pr.MoveDirection ./ sqrt(sum(abs2, pr.MoveDirection))))
    haskey(pr, :FluctDirection) && (subs1["FDIR"] = eidos_literal(pr.FluctDirection ./ sqrt(sum(abs2, pr.FluctDirection))))
    if haskey(pr, :MutCov)
        subs1["MUTCOV"] = "(" * eidos_matrix(pr.MutCov) * " / (2 * L * rate))"
    elseif haskey(pr, :MutCorr)
        subs1["MUTCOV"] = "(" * eidos_matrix(QTLSim.equicorrelation(n, pr.MutCorr)) * " * ((m / (2 * L * rate)) * VE))"
    end
    code = substitute_identifiers(code, subs1)
    subs = Dict{String, String}(EIDOS_CONSTANT[k] => eidos_literal(v) for (k, v) in pairs(pr) if haskey(EIDOS_CONSTANT, k))
    θ === nothing || (subs["moveGen"] = "-1")
    code = substitute_identifiers(code, subs)
    # a step's m or rate alone rescales the deme's MUTCOV = M/(2·L·rate): M ∝ m unless the
    # deme gives M itself (MCOV); the deme's own m and rate are the constants left in place
    if !haskey(pr, :MutCov) && !haskey(pr, :MutCorr) && (haskey(pr, :MutationScalar) || haskey(pr, :MutationRatePerGamete))
        f = "1.0"
        haskey(pr, :MutationRatePerGamete) && (f *= " * (rate / " * eidos_literal(pr.MutationRatePerGamete) * ")")
        haskey(pr, :MutationScalar) &&
            (f *= " * (exists(\"MCOV\") ? 1.0 else " * eidos_literal(pr.MutationScalar) * " / m)")
        code = substitute_identifiers(code, ["MUTCOV" => "(MUTCOV * ($f))"])
    end
    return EidosCode(Symbol(string(s)), code)
end

# The fluctuating moves with several traits (QTLSim `moveoptimum_fluct!`): the trend moveSD
# per generation along UDIR from THETA0, the optimum at the move's start, and AR(1) noise
# EPS (a vector, deme state) with stationary covariance NOISEROOT·NOISEROOTᵀ, or a cycle of
# amplitude moveAmplitude along FDIR. Spliced into the trait table's select only when a
# deme or a step uses one, so that models without them are unchanged.
const EIDOS_TRAIT_CONTINUOUS_MOVE = "        else THETA_@POP@ = THETA_@POP@ + moveSD * UDIR;\n"
const EIDOS_TRAIT_FLUCTUATING_MOVE = """
        else if (moveType == "red_noise" | moveType == "periodic") {
            // θ = θ0 + d t UDIR + ε, ε a vector AR(1) with stationary covariance NOISEROOT NOISEROOTᵀ; or + A sin(2π t/P) FDIR
            t_@POP@ = gen - moveGen;
            if (t_@POP@ == 0) @POP@.setValue("THETA0", THETA_@POP@);
            THETA_@POP@ = @POP@.getValue("THETA0") + moveSD * t_@POP@ * UDIR;
            if (moveType == "red_noise") {
                xi_@POP@ = drop(matrixMult(NOISEROOT, matrix(rnorm(NT), ncol = 1)));
                EPS_@POP@ = (t_@POP@ == 0) ? xi_@POP@ else moveAutocorr * @POP@.getValue("EPS") + sqrt(1 - moveAutocorr^2) * xi_@POP@;
                @POP@.setValue("EPS", EPS_@POP@);
                THETA_@POP@ = THETA_@POP@ + EPS_@POP@;
            } else THETA_@POP@ = THETA_@POP@ + moveAmplitude * sin(2 * PI * t_@POP@ / movePeriod) * FDIR;
        }
"""

eidos_fluctuating_select(::OneTraitModel, code::AbstractString) = eidos_fluctuating_select(code)
function eidos_fluctuating_select(::TraitModel, code::AbstractString)
    occursin(EIDOS_TRAIT_FLUCTUATING_MOVE, code) && return EidosCode(:select, code)
    occursin(EIDOS_TRAIT_CONTINUOUS_MOVE, code) ||
        error("the Eidos image of select for several traits has changed; update EIDOS_TRAIT_CONTINUOUS_MOVE")
    return EidosCode(:select, replace(code, EIDOS_TRAIT_CONTINUOUS_MOVE => EIDOS_TRAIT_FLUCTUATING_MOVE * EIDOS_TRAIT_CONTINUOUS_MOVE))
end

"The constants of a fluctuating optimum of several traits: the cycle's direction FDIR, and NOISEL, a square root of MoveNoiseCov (row by row), when it is given."
eidos_trait_fluct_constants(p::Params) =
    isempty(p.MoveNoiseCov) ? ("FDIR" => QTLSim.fluct_direction(p),) :
    ("FDIR" => QTLSim.fluct_direction(p), "NOISEL" => rowwise(QTLSim.psd_sqrt(p.MoveNoiseCov)))

# NOISEROOT, a square root of the noise's covariance: moveNoiseSD·FDIR FDIRᵀ by default
const EIDOS_NOISEROOT_DEFAULT = "(moveNoiseSD * matrixMult(matrix(FDIR, ncol = 1), matrix(FDIR, nrow = 1)))"
eidos_noiseroot(p::Params) = isempty(p.MoveNoiseCov) ?
    "    defineConstant(\"NOISEROOT\", $EIDOS_NOISEROOT_DEFAULT);   // Σ^½ = σ f fᵀ\n" :
    "    defineConstant(\"NOISEROOT\", matrix(NOISEL, nrow = NT, byrow = T));   // Σ^½, MoveNoiseCov\n"
