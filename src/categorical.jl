# The categorical layer: declared here, implemented by the package extension
# QTLSimCatlabExt (ext/), which Julia loads when Catlab is loaded (`import Catlab`).

"""
    lifecycle()

The life cycle as syntax: a named tuple of the Catlab presentation (`presentation`) of
the free symmetric monoidal category whose objects are the stages of a generation
(`Zygotes`, `Adults`, `Survivors`, `Offspring`), its generating steps (`develop`,
`select`, `reproduce`, `record`, `rescale`, `mutate`, `swap`), QTSim's generation
(`generation`), their composite `develop ⋅ select ⋅ reproduce ⋅ record ⋅ rescale ⋅
mutate ⋅ swap`, a morphism `Zygotes → Zygotes`, and `migrate`, where `migrate(k)` is the
step that exchanges offspring among `k` demes, `Zygotes^⊗k → Zygotes^⊗k`, and
`migrate(k; rate)` the same step at its own rate, a number or a migration matrix.
Composites type-check: a step can follow another only where the stages match. Catlab's
`⊗` places life cycles side by side, one per deme: `generation ⊗ generation ⋅ migrate(2)`
is a generation of two demes coupled by migration. [`withparams`](@ref) gives steps
parameters of their own, and [`lower`](@ref) gives a life cycle its meaning in a backend.
Requires Catlab.
"""
function lifecycle end

"""
    lower(f, target; images = Dict(), record = nothing, migration_rate = 0.0, model = OneTraitModel(), typed = false)

The image of the life-cycle morphism `f` under the lowering functor to `target`:
`:kernel` gives an operator on a [`World`](@ref), `:eidos` a fragment of Eidos code for
SLiM, in which `@POP@` stands for the deme's subpopulation, and `:moments` an update of
the moments of a Gaussian population, the predictions of theory (see
[`run_moments`](@ref)). A morphism between products of stages, one per deme, has an
image on several demes: an operator on demes of a metapopulation (`DemeOp`, in the kernel
and the moments lowering), or Eidos for several subpopulations (`EidosMeta`). A functor
out of a free category is fixed by the images of the generators, so the image of a
composite or a product is the composite or product of the images. `record` steps in the
kernel append the parent generation's statistics to `record`, a named tuple of vectors
like the one [`run!`](@ref) returns, or discard them when it is `nothing`; `migrate` steps
exchange individuals among demes at `migration_rate` (in Eidos, the constant `migRate`), or
along a migration graph when it is a matrix ([`island_migration`](@ref),
[`stepping_stone`](@ref); in Eidos, the constant `MIG`), unless the step has a rate of its
own (`lifecycle().migrate(k; rate)`).

`model` ([`QTLSim.Model`](@ref)) chooses the functor: each model has its own table of images
of the steps in each target, so the same `f` lowers to QTSim's one-trait operators or, with
`model = TraitModel(n)`, to those of `n` traits; an image refuses a population of the other
model. [`run_composed`](@ref), [`run_moments`](@ref) and [`slim_script`](@ref) pass the model
of their `Params`.

A step with parameters ([`withparams`](@ref)) is a generator of its own. Its image is the
plain step's, with the step's parameters in place of the deme's `Params`; in Eidos they
are literals in the step's code. Steps that are not in [`lifecycle`](@ref), made with
Catlab's `Hom(name, dom, codom)`, need an image in `images`, keyed by name: an operator or
a function `(state, rng) -> state` for `:kernel` and `:moments`, a string of Eidos for
`:eidos`. A key that is the name of a step with parameters, `first(Catlab.args(s))` for
the generator `s`, gives that step its own image. Eidos steps keep a deme's state on its
subpopulation: `@POP@.getValue("THETA")` and `@POP@.getValue("OMEGA")` are its optimum
and fitness width, set with `setValue`, and per-deme stage variables are suffixed with
`_@POP@` so concurrent demes do not collide (the steps before `select` leave
`adults_@POP@`, `genotype_@POP@` and `pheno_@POP@` defined).

The targets are categories (roadmap C1): each image is checked when `f` is lowered — it
must be a morphism of the target (an `Operator` or `DemeOp` for `:kernel` and `:moments`,
an `EidosCode` or `EidosMeta` for `:eidos`), act on as many demes as its step has stages,
and be callable as the backend calls it — so a wrong image is an `ArgumentError` here, not
when a run reaches it. With `typed = true` the result is a `Morph{target}`, the image with
its domain and codomain stages; `LoweringCategory{target}()` declares the target as a model
of Catlab's `ThSymmetricMonoidalCategory` (test/laws.jl checks the laws on random
composites). Requires Catlab.
"""
function lower end

"""
    slim_script(f, p::Params; images = Dict(), migration_rate = 0.0)
    slim_script(f, ps::Vector{Params}; images = Dict(), migration_rate = 0.0)

A complete SLiM model, as Eidos source, that iterates the life cycle `f`, a morphism
`Zygotes → Zygotes`, or `Zygotes^⊗k → Zygotes^⊗k` for `k` demes, each a subpopulation
of `p.PopSize` individuals: the image of `f` under [`lower`](@ref) to Eidos runs once per
tick in a `reproduction()` callback, so `f` is one generation of each deme. The
parameters of `p` and `migration_rate` are the defaults, which `slim -d "NAME=value"`
overrides (`N`, `VP`, `h2`, `m`, `rate`, `L`, `RECOMB`, `NGEN`, `sampleEvery`, `moveGen`,
`moveSD`, `moveType`, `changeGen`, `changeSD`, `initOmega`, `drift`, `standardise`,
`demography`, `growthRate`, `migRate` or `MIG`, and with a fluctuating move
`moveNoiseSD`, `moveAutocorr`, `moveAmplitude` and `movePeriod`, and with phenotypic
plasticity (`Plasticity`, in a deme or a step) `plasticity`, `optSlope`, `cueLag` and
`plastCostSD`). The Eidos images of
the steps cover diploids (`Ploidy = 2`) with any number of loci, recombining as QTSim
does (`CrossoverModel = :qtsim`); with several demes, each row of output ends with the
deme. The life cycle must return each deme to its place: braidings must cancel.

With `ps`, one `Params` per deme, the demes have parameters of their own, as
`ps ⊗ demes(k)` gives them in the kernel. A constant whose value differs between demes
is a vector, one value per deme, which each deme keeps on its subpopulation, and the
deme's code reads `@POP@.getValue("NAME")`; so do the derived constants (`VE`, `ESD`,
`MUTVAR`). Every field of the list above can differ, except `NoQTL`, `NoGenerations`,
`Ploidy`, `CrossoverModel` and `Demography`, which must be the same in every deme. With
equal `ps` the model is the one of a single `Params`. Steps with parameters
([`withparams`](@ref)) override the deme's values in their own code. Requires Catlab.
"""
function slim_script end

"""
    withparams(f; kw...)
    withparams(f, model; kw...)
    withparams(f, p::Params; kw...)

The life-cycle morphism `f` with parameters given to its steps. Each generator of `f`
that takes one of the parameters in `kw` becomes a new generator of the same type, named
by the step and its parameters. Its image in each lowering (`:kernel`, `:eidos`,
`:moments`) is the image of the plain step with those parameters in place of the deme's
`Params`, for that step only. The parameters belong to a model ([`QTLSim.Model`](@ref)):
they are checked against the schema of `model` ([`step_schema`](@ref)), of `model_of(p)`
with a `Params`, or of QTSim's [`OneTraitModel`](@ref) without either, and again against the
model a lowering targets, so a step written for one model is rejected by another whose
schema it does not fit. The parameters each step takes in the one-trait model:

- `select`: `ω`, a fixed width; `θ`, a fixed optimum, in place of the move; the move,
  `MoveType`, `MoveFitnessSD`, `MoveFitnessSDGen`, `MoveNoiseSD`, `MoveAutocorr`,
  `MoveAmplitude` and `MovePeriod`; `StandardisePhenotype` and `Drift`; `Selection`
  (under `:fecundity` the survivors, all of them, carry their fitness as a mating weight,
  which the plain `reproduce` samples by);
- `reproduce`: `RecombPoissonMean`, `CrossoverModel` (`:qtsim` only in Eidos),
  `Demography` and `GrowthRate`;
- `record`: `Sample`;
- `rescale`: `ChangeFitnessGen` and `ChangeFitnessSD`;
- `mutate`: `MutationScalar` and `MutationRatePerGamete`;
- `migrate`: `rate`, a number or a migration matrix, in place of the lowering's
  `migration_rate`. `lifecycle().migrate(k; rate)` is the same.

In the model of `n` traits ([`TraitModel`](@ref)`(n)`), `select`'s `θ` is a vector of `n`, and
`select` also takes `Ω`, a fitness covariance matrix in place of `ω² S` (so not with `ω` or
`SelCorr`), `SelCorr`, `MoveDirection`, `MoveNoiseCov` and `FluctDirection`, but not
`StandardisePhenotype`; `mutate` also takes `MutCorr` and `MutCov`. `withparams(g, p; θ = [0.1, 0.0]) ⊗ withparams(g, p; θ = [0.0,
0.1])` is two demes with optima along different traits.

So `withparams(L.select; ω = 0.3)` is a selection step of width 0.3, and
`withparams(g; θ = 0.1) ⊗ g` a generation of two demes whose first selects toward 0.1.
`L.develop ⋅ withparams(L.select; ω = 0.3) ⋅ withparams(L.select; ω = 1.0) ⋅ …` is a life
cycle with two selection steps of different widths. A parameter that no step of `f`
takes is an `ArgumentError`, as is a value that `Params` would reject. Giving parameters
to a step that already has some merges them, the new ones winning. Two generators are
equal when their steps and parameters are.

A step's parameters leave the deme's state alone. Its optimum `θ` and width `ω` are
restored after a step with its own, so the `theta` and `omega` columns of the records
are the deme's; but a move made with a step's own move parameters moves the deme's
optimum, as a move does. In Eidos the overridden constants become literals in that
step's code. Steps without parameters lower exactly as before. Requires Catlab.
"""
function withparams end

"""
    operators(model = OneTraitModel())

The kernel images of the steps of the life cycle ([`lifecycle`](@ref)) in `model` (a
[`QTLSim.Model`](@ref) or a `Params`, whose model is `model_of(p)`), as the named
tuple `(; develop, select, reproduce, record, rescale, mutate, swap, generation)`. An
operator is called as `op(world, rng)`, composes left to right with Catlab's `⋅`
(`(f ⋅ g)(w, rng)` applies `f` then `g`), and acts deme by deme on a metapopulation
built with `⊗`. `generation` is the image of QTSim's generation,
`develop ⋅ select ⋅ reproduce ⋅ record ⋅ rescale ⋅ mutate ⋅ swap`, in the order of its
generation loop; here `record` discards what it observes (see [`run_composed`](@ref)).
Requires Catlab.
"""
function operators end

"""
    operator(name::Symbol, act; scope = :deme)

A new operator that applies `act(state, rng)` and returns the state. With
`scope = :deme` it acts on one population (a [`World`](@ref)) and is applied to each
deme of a metapopulation; with `scope = :meta` it acts on the whole metapopulation, as
[`migration`](@ref) does. Requires Catlab.
"""
function operator end

"""
    demes(k)

Stratification into `k` demes: `p ⊗ demes(k)` with `p::Params` gives `k` independent
populations, `[p1, …, pk] ⊗ demes(k)` gives demes with their own parameters (for example
the width of selection, or the size; the same `NoGenerations`), and `w ⊗ demes(k)` with
`w::World` gives `k` copies of `w`. Requires Catlab.
"""
function demes end

"""
    run_composed(w::World, rng; record = true, cycle = lifecycle().generation, images = Dict())
    run_composed(s, rng; cycle, record = true, images = Dict(), migration_rate = 0.0)

Run a simulation by applying the kernel image of the life cycle `cycle`, a morphism
`Zygotes → Zygotes`, once per generation ([`lower`](@ref); `images` gives the kernel
images of steps that are not in [`lifecycle`](@ref)). Returns the statistics its
`record` steps collect, as [`run!`](@ref) does; with the default life cycle, for the same
seed, it is the same run as `run!`, bit for bit. For a metapopulation `s = p ⊗ demes(k)`,
`cycle` is a life cycle on `k` demes, such as `g ⊗ g ⊗ g ⋅ lifecycle().migrate(3)` for
`k = 3`, and the statistics have a row per deme and sampled generation (`deme`), with
`extinct_gen` per deme. A life cycle of several generations, such as
`withparams(g; ω = 0.2) ⋅ withparams(g; ω = 1.0)` (seasons of different selection), runs
whole cycles until `NoGenerations` generations are done; each `swap` advances the
generation. Requires Catlab.
"""
function run_composed end

"""
    run_moments(p::Params; cycle = lifecycle().generation, images = Dict(), zbar = 0.0, VG = 0.0,
                optimum = nothing, erosion = false, migration_rate = 0.0, between = false, origins = :exchange,
                loci = :auto, spectrum = (;))
    run_moments(ps::Vector{Params}; cycle, images = Dict(), zbar = 0.0, VG = 0.0, erosion = false,
                migration_rate = 0.0, between = false, origins = :exchange, loci = :auto)

The life cycle `cycle` lowered to the moments of a Gaussian population (`lower(cycle, :moments)`)
and iterated for `NoGenerations`: the predictions of quantitative-genetic theory for the
same morphism the kernel and SLiM simulate. Each step's image updates the means and
variances:
- `develop`: `V_P = V_G + V_E`;
- `select`: moves the optimum as `MoveType` says, then applies Gaussian selection of
  width ω to `z ~ N(z̄, V_P)`. This gives the mean fitness, the expected survivors
  `N·W̄`, the selection differential, and the survivors' genotypic mean and variance
  `z̄ + V_G λ/s` and `V_G − V_G²/s`, with `λ = θ − z̄` and `s = ω² + V_P`;
- `reproduce`: the offspring inherit the survivors' mean; their variance is what
  recombination makes of the survivors' (below);
- `mutate`: adds `V_m = m·V_E`.

**Which model (`loci`).** The default, `loci = :auto`, is the rare-alleles closure
(`:rare_alleles`, below) for one trait in one population (diploid, or haploid clones), the closure with
locally favoured alleles (`:rare_local`, below; `:rare_alleles` for one deme) for several
traits and for one trait in several demes (compared with the kernel in `validate/rare_alleles_traits.jl` and
`validate/local_adaptation.jl`), and the multilocus Gaussian model (`:multilocus`) when the `mutate` steps of `cycle` carry different
`MutationScalar` or `MutationRatePerGamete` (no one mutation effect variance);
[`QTLSim.moments_loci`](@ref) gives the resolution for a `Params`. Ask for
`loci = :multilocus`, `:rare_alleles`, `:rare_local` or `:aggregate` to use those models anywhere (the
closure for several traits and for haploid clones is in src/rare_alleles_traits.jl). The rare-alleles closure is within 15% of the kernel in 46 of
47 weak-selection cells of `validate/moments_regimes.jl`, never farther from it than the
multilocus Gaussian, and up to 10× closer in the house-of-cards and drift regimes; when
mutations are many and small the two agree.

**The multilocus model (`loci = :multilocus`).** The population is
`NoQTL` additive loci whose allelic values are jointly Gaussian (Lande 1975; Bulmer
1980; Turelli and Barton 1990). The lowering carries the expected second moments of the
haplotypes (one gamete's alleles summed over the loci): the variance `T` of one
haplotype, the covariance `R` of an adult's two and the covariance `Q` of haplotypes of
two distinct adults, each in full and restricted to alleles at one locus (the genic
parts; the difference is linkage disequilibrium, LD). Selection lowers a haplotype's
variance, and the covariance of an adult's two, by `D = (V_G/2)²/s`. Each locus carries
`1/NoQTL` of the variance, so the genic parts fall by `D/NoQTL`, and the rest is
negative LD. At reproduction an offspring's two haplotypes come from distinct parents
(`R ← Q`). Recombination turns LD back into variance, the LD of each class of pairs of
loci at its own rate (`QTLSim.pair_classes`, from the kernel's crossover; their mean is
[`pair_recombination`](@ref)). Mutation adds `V_m/2` to each haplotype. A haploid's
offspring is a clone of one parent. The equations are in src/multilocus.jl
(`QTLSim.hap_select`, `hap_reproduce`, `hap_mutate`). Without drift (the default) the
population is infinite, and one deme converges to [`gaussian_vg_loci`](@ref),
`V²/(V_s + V) = 2L·V_m` for a diploid of `L` loci that recombine. With `erosion = true`
the deme has its expected `N` adults and `n` parents (the expected survivors, or under
fecundity selection `N W̄²/E[W²]`), and drift enters through `Q`: two offspring share a
parent with probability `1/n`. Then `geno_var` is the expected within-population sample
variance (divisor `N − 1`, as the kernel records it), converging to
`gaussian_vg_loci(p; drift = true)`. Under a continuous move the lag `θ − z̄` converges
to [`steady_lag`](@ref) with that variance. The model is good when many small mutations
hold each locus's variance; when few large ones do (the house-of-cards regime,
[`house_of_cards_vg`](@ref)) the kernel holds less (`validate/moments_loci.jl`).

**The rare-alleles closure (`loci = :rare_alleles`; the default for one
trait).** The multilocus model
with the fourth cumulant of a locus's alleles set to `α²` times their variance (`α²` =
`QTLSim.mutation_effect_variance(p)`, the variance of one mutation's effect): selection
also removes `β²α²/(2s)` of the genic variance, each rare mutant at its own rate, with
`β = H/H_genic` the regression of the genotype on a locus's alleles (`β = 1` without
LD). It equals the multilocus Gaussian when mutations are many and small, and reduces to
the (stochastic) house of cards when they are rare and large and to `2N V_m` when
selection is weak against drift; its equilibrium is [`rare_alleles_vg`](@ref), and for
loci in linkage equilibrium [`house_of_gauss_vg`](@ref). Equations in
src/rare_alleles.jl; the kernel comparison across regimes, including the paper's
populations, is `validate/moments_regimes.jl`. With drift (`erosion = true`) one deme
converges to `rare_alleles_vg(p; drift = true)`, and under a continuous move the lag to
[`steady_lag`](@ref) with that variance. Each deme of a metapopulation has its own `α²`;
when the `mutate` steps of `cycle` carry `MutationScalar` or `MutationRatePerGamete`
(all the same), `α²` is computed with them.

With several traits (`loci = :rare_alleles`) a locus's genic covariance `c` also loses
`½(𝓡 c + c 𝓡ᵀ)`, with `𝓡 = ½ C X⁻¹`, `C` the covariance of one mutation's effect vector and
`X = E[a aᵀ/(aᵀ s̃⁻¹ a)]` (`s̃⁻¹ = βᵀ s⁻¹ β`): exact at the multivariate house-of-cards
balance, `α²/(2s)` for one trait ([`QTLSim.rare_alleles_rate`](@ref)). Its equilibrium is
[`rare_alleles_G`](@ref), and for loci in linkage equilibrium [`house_of_gauss_G`](@ref), the
stabilising solution of an algebraic Riccati equation. Haploid offspring are clones, so a
haploid genome is one unit of inheritance: the closure then acts on a haplotype's whole
variance (`β = 1`, [`QTLSim.hap_clonal`](@ref)), with `L μ` mutations per genome.

**Locally favoured alleles (`loci = :rare_local`).** The rare-alleles closure for
metapopulations whose demes lag behind different optima (src/local_alleles.jl). A rare
mutant of effect `a` has selection coefficient `aᵀℓ_d − ½aᵀs_d⁻¹a` in deme `d`, `ℓ_d =
s_d⁻¹(θ_d − z̄_d)`; under migration (backward matrix `P`) its lineage grows at
`π·σ + σᵀWσ` to second order, `W = Π(I − P)^#P`, so the variation of the lags among
the demes weakens selection against it by `2Λ`, `Λ = Σ W_dc (ℓ_d − ℓ̄)(ℓ_c − ℓ̄)ᵀ`
([`QTLSim.local_gain`](@ref)), the island model's `(1 − m′)/m′·Var(ℓ)`. The closure's rare loss uses
`[s⁻¹ − 2Λ]₊` ([`QTLSim.local_sinv`](@ref)) in place of `s⁻¹`; nothing else changes. It is exactly
`:rare_alleles` for one deme, for demes that lag alike (a common optimum) and without
migration. `validate/local_adaptation.jl` compares it with the kernel.

**The allele-frequency spectrum (`loci = :spectrum`, one diploid trait, one deme).** A
model of how the variance changes under a moving optimum (src/spectrum.jl): instead of
haplotype moments, the expected numbers of segregating mutations by effect and frequency
(Sawyer and Hartl's Poisson random field, infinite sites), each moved by
`E[Δp] = pq[aλ/S − (1 − λ²/S)(a² + 2c)(1 − 2p)/(2S)]` (Hayward and Sella 2022, eq. 7,
with the rare-alleles closure's Gaussian term `2c`, `c = V_G/(2L)`) and drift among the
parents, which linked selection under directional selection lowers by
`N/N_e = 1 + b²V_G Σ_c ω_c/(2(ρ_c + δ)²)` (Barton 1995; `b = λ/S`, the crossover's pair
classes, `δ = 1/(2n) + V_G/S`); `2NLμ` mutations of effect `N(0, α²)` enter at frequency
`1/(2N)` each generation. `V_G = Σ 2a²pq`, and selection moves the mean by `Σ 2a E[Δp]`,
which includes the alleles' skew. Drift is always on (`erosion` does not matter); a
population started with `VG > 0` takes the stationary spectrum's shape. At a fixed optimum
it converges to [`spectrum_vg`](@ref), close to [`house_of_gauss_vg`](@ref) for rare mutations;
it is meant for 4Nμ ≲ 1 per locus (in the Gaussian regime, many mutations per locus, its
V_G is too high). Under a move it captures both the rise of V_G when rare alleles of large
effect sweep (house of cards; Barton and Turelli 1987) and its collapse at slow rates in
small or declining populations (fast turnover by sweeps, falling N_e, linked selection);
`validate/vg_move.jl`. `spectrum` passes options to `QTLSim.AlleleSpectrum`: `grid`
(frequencies, 240), `classes` (effects, 20), `linkage` (`:barton`, or `:none` for
linkage equilibrium), `ld = :dynamic` and `solver = :beta` (off by default: a beta closure
of the spectrum's moments per effect class, 50–300× faster, for weak sweeps; it falls back
to the grid when a class's scaled directional selection `4n|aλ|/S` exceeds 100 or its law
leaves the closure's domain, and the result then carries `spectrum_fallback`, the generation
of the switch, −1 if none; see [`QTLSim.AlleleSpectrum`](@ref), validate/spectrum_beta_criteria.md).

**The aggregate recursion (`loci = :aggregate`).** QTLSim's moments lowering before the
multilocus model: the offspring inherit the survivors' variance, `V ← V − V²/(V_s + V) +
V_m`, converging to [`gaussian_vg_exact`](@ref). It treats all of selection's reduction
as inherited, which is exact for one haploid locus (and for haploid clones), but not for
diploids: for one diploid locus half of it (between the haplotypes) is lost at the next
reproduction, and for many loci most of it is LD that recombination breaks up. With
`erosion = true` drift multiplies the offspring's variance by `1 − 1/(2n)`.

The expected population size is `PopSize`, or under `Demography = :beverton_holt` the
mean of [`noffspring`](@ref) for the expected survivors, `R n/(1 + (R − 1) n/K)`.

Returns the columns of [`run!`](@ref), predicted (`nsurv` rounded). The population is
extinct when fewer than two individuals (one, if haploid) are expected to survive;
[`extinction_distribution`](@ref) adds the demographic stochasticity along the
trajectory. Requires Catlab.

The fluctuating moves lower to their expected optimum ([`fluctuating_optimum`](@ref)
without noise): `MoveType = :periodic` exactly, since it is deterministic, and
`:red_noise` as its linear trend. To follow one realisation of the noise, pass the
optimum of every generation as `optimum` (`optimum[t + 1]` for generation `t`, at least
`NoGenerations` values; for example `theta` from a kernel run with `Sample = 1`). It
replaces the move whatever `MoveType` is, and the prediction is then the Gaussian
population's response to that environment ([`expected_lag2`](@ref) gives its average).
One deme only.

**Several demes.** For a life cycle on `k` demes, such as `g ⊗ g ⋅ lifecycle().migrate(2)`,
`p` is every deme's `Params`; `ps`, a vector, gives each deme its own (with one ploidy),
and `zbar` and `VG` may be vectors, one value per deme. The statistics have a row per
deme and generation (`deme`), and `extinct_gen` is per deme, as from
[`run_composed`](@ref). The image of `migrate` is the kernel's migration
([`migrate!`](@ref)) at the level of first and second moments. With `M[a, b]` the
probability that a visit to an individual of deme `a` starts an exchange with deme `b`
(`rate/(k − 1)` for a number) and `N` the deme sizes, the expected fraction `P[a, c]` of
deme `a` that comes from deme `c` follows from visiting the demes in order: while deme
`a` is visited, deme `b` moves toward `a`'s composition by a factor
`f = (1 − M[a, b]/N_b)^{N_a}`, and `a` receives `N_b (1 − f)` times the difference on top
of what it sends. A deme then has mean `Σ_c P[a, c] z̄_c` and genetic variance
`Σ_c P[a, c] V_c + Σ_c P[a, c] (z̄_c − z̄_a)²`, within-deme plus between-deme variance, and
migrants keep their environmental variance. The means are exact in expectation, and so
are the variances right after migration, up to the sampling of the numbers of migrants.
In the multilocus model the difference of the deme means enters the haplotype moments as
LD, spread over the loci, which segregation and recombination then break up (with
`loci = :aggregate` it stays as inherited variance, above the kernel's).

**Drift among demes (`between = true`).** Without drift, deme means that start equal stay
equal. With `between = true` drift is on (`erosion` is ignored) and the lowering also
carries the covariances `Q[a, b]` of haplotypes of different demes, about the demes'
deterministic means. It so predicts the within-deme genetic variance, the variance among
deme means and Q_ST for any life cycle on diploid demes, with drift, mutation, migration
and selection. Selection shrinks a deme's mean deviation by `1 − β`, `β = V_G/s`, as well
as acting within the deme as above. Migration, with backward matrix `P`
([`backward_migration`](@ref)) and the law `J` of the origins of two distinct adults,
gives `T′_a = Σ_c P_ac (T_c + Δ_ac²)`, likewise `R`, and
`Q′_ab = Σ_cd J[ab, cd] (Q_cd + Δ_ac Δ_bd)`, with `Δ_ac` half the difference between
deme `c`'s mean and deme `a`'s new mean (weighted by `1/NoQTL` in the genic parts).
`origins` is `:exchange` (the default; [`exchange_origins`](@ref), the kernel's
`migrate!`, which exchanges individuals), `:pool` (independent origins, `kron(P, P)`,
the textbook island model) or a `k² × k²` matrix, as for [`deme_coalescence`](@ref).
For a neutral trait (`Drift = true`) the composite is [`deme_coalescence`](@ref)'s
recursion read forward, so the predictions are [`neutral_deme_variances`](@ref) at every
generation, exactly: in the island model the within-deme variance settles at the
metapopulation's 2NV_m(kN − 1)/(N − 1), not at an isolated deme's 2NV_m. With selection
they are the Gaussian approximation; `validate/moments_demes.jl` compares them with the
kernel (k = 5 and 10, a common optimum and an optimum per deme), with `loci = :multilocus`;
in those scenarios (many small mutations) the rare-alleles default differs from it by less
than 1%. For one deme,
`between = true` is `erosion = true` with the extra column. The result has one more
column, `metapop`, a named tuple with one entry per census generation (every `Sample`th,
at the start of a generation, before any step): `gen`; `within`, the mean over demes of
the within-deme sample variance V_W; `var_among`, the expected sample variance (k − 1) of
the deme mean genotypes; `between`, `var_among` less the sampling variance of a deme
mean (σ²_B); `qst`, `σ²/(σ² + 2V_W)` with `σ² = (k − 1)/k·between` (Wright's convention);
`qst_demes`, the same with `σ² = between`; and `pairs`, the k × k matrices of half the
expected squared differences of deme means (the deterministic differences included).
These are the statistics of [`neutral_deme_variances`](@ref), with the same names. One
deme: `var_among`, `between` and the Q_STs are 0. Generation 0's Q_ST is 0/0, NaN.

**Several traits** (`NoTraits > 1`): the multilocus (the default) and aggregate models with matrices,
`run_trait_moments` (ext/QTLSimCatlabExt/trait_moments.jl); the fixed point is
[`gaussian_G_loci`](@ref) (with `loci = :aggregate`, [`gaussian_G`](@ref)). On a life cycle of
`k` demes too, with `migration_rate`, `between` and `origins` as above: `metapop` then holds
matrices (`within`, `var_among`, `between`), `qst` a vector per trait, and `pairs` a matrix of
matrices. `optimum` (one deme) is a vector of optimum vectors. A fluctuating move lowers to
its expected optimum, as for one trait.

**Phenotypic plasticity**: with a reaction norm of fixed slope (`Plasticity`) the mean
phenotype is the mean genotype plus the plastic part `(b/B)·θ_{t−τ}`, the lag is taken from
it, and the cost multiplies the mean fitness; the steady state under a moving optimum is
[`steady_lag`](@ref)'s. A heritable reaction norm (`ReactionNorm`, `NoTraits = 2`) lowers
with the table of `ReactionNormModel()`: the moments of elevation and slope under
[`reaction_norm_response`](@ref), with the multilocus Gaussian model (`loci = :multilocus`,
which `:auto` is there, or `:aggregate`); `trait_mean` is then the mean phenotype and the
mean slope, and `optimum` a vector of numbers.
"""
function run_moments end
@noinline function run_moments(args...; kwargs...)
    error("`run_moments` requires `import Catlab` to load the QTLSimCatlabExt extension.")
end

"""
    QTLSim.moments_replicates(p; replicates, rng, from, VG = 0, zbar = 0, loci = :auto, scale = 1,
                              spectrum = (;)) -> (; det, from, replicates)

Replicate trajectories of the moments lowering with drift (`erosion = true`, one deme, one
trait, QTSim's generation), each with its own realised mean genotype: the between-run
variance of [`emulate`](@ref)`(p; replicates)`. Generations `0:from-1` are run once,
deterministically, exactly as [`run_moments`](@ref)`(p; VG, zbar, erosion = true, loci)`
(records in `det`); each of the `replicates` then continues from that state to
`NoGenerations - 1` (records in `replicates[r]`, with `extinct` and `extinct_gen`, from
generation `from`).

**Noise included.** The drift-mode lowering carries `C`, the expected square of the
deviation of the realised mean haplotype from the deterministic mean, so that
`Ploidy²·C` is the variance among runs of the mean genotype. A replicate starts generation
`from` with its mean drawn from `N(z̄, Ploidy²·C)` and, every generation, its offspring's
mean receives a Gaussian innovation of variance `Ploidy²·(C_new − C_sel)`, the lowering's
own increase of `C` over reproduction and mutation (to leading order `V_G/n + V_m/N`, `n =
N·W̄` the parents). Selection acts on each replicate's own lag, shrinking a deviation by
`1 − V_G/s` as the lowering shrinks `C`, so in the linear Gaussian recursion the
replicates' variance about the deterministic mean is `Ploidy²·C` at every generation; a
replicate's `W̄`, parents and hence `V_G` follow its own lag. For closures without
haplotype moments (`:spectrum`, `:aggregate`) the innovation is `V_Gs/n + V_m/N` and the
starting spread the stationary variance `σ²/(β(2 − β))`, `β = V_G/s`, of that AR(1)
recursion. `scale` multiplies every standard deviation (`scale = 0` reproduces the
deterministic trajectory exactly).

**Not included.** Random fluctuation of `V_G` itself (a fourth-moment quantity: each
replicate's `V_G` is the lowering's expected within-population variance given its history
of parents), non-Gaussian phenotype distributions, and the realised (rather than expected)
number of survivors in the drift. Requires Catlab.
"""
function moments_replicates end
@noinline function moments_replicates(args...; kwargs...)
    error("`moments_replicates` requires `import Catlab` to load the QTLSimCatlabExt extension.")
end

"""
    migrate!(s, rng; rate = 0.01)

Move individuals between the demes of a metapopulation `s`: each individual starts a
swap with probability `rate`, exchanging places with a random individual of a random
other deme, so the deme sizes are unchanged. Returns `(; count)`, the number of
exchanges. Requires Catlab.

`rate` is not the island model's migration rate m: an individual also moves when another
deme's swap picks it, so with equal deme sizes about `2·rate` of each deme is replaced
per generation (each exchange moves two individuals). Use `m/2` for an island-model
rate m. The SLiM lowering (`migRate`) does the same.

When `rate` is a matrix `M` ([`island_migration`](@ref), [`stepping_stone`](@ref)), an
individual of the deme in position `a` starts an exchange with probability `M[a, b]` with
a random individual of the deme in position `b`: migration along a graph. One uniform
draw decides whether and where, so a matrix draws differently from a number, even
`island_migration(k, r)`, which is the same model as `rate = r`. Demes must have the same
loci and ploidy, and may differ in size.

The swaps are made one after the other, so an individual that has just arrived in a deme
can move again when that deme takes its turn. The order of the turns therefore matters:
with the demes always visited in the order 1, …, k, migration would not commute with
relabelling the demes, not even for the island model (k = 2 demes of 2 individuals are a
counterexample). Each call therefore visits the demes in a uniformly random order (a
`randperm(rng, k)`), and the individuals of each deme in order. Then migration commutes
with every relabelling that preserves the matrix, in distribution: every relabelling for
the island model (`island_migrate_after_generation_equivariant` in the external Lean 4
library `lean/CategoricalQuantGen/Migration.lean`, not bundled in this repository), the
rotations and reflections of the ring for
[`stepping_stone`](@ref). Extinct demes are skipped. The SLiM lowering draws its order
the same way.
"""
function migrate! end

"""
    migration(rate)

[`migrate!`](@ref) as an operator on the whole metapopulation, for composing into a
generation: `generation ⋅ migration(0.01)`. Requires Catlab.
"""
function migration end

"""
    totalpop(s)

The total number of individuals across the demes of a metapopulation. Requires Catlab.
"""
function totalpop end

"""
    ndemes(s)

The number of demes of a metapopulation. Requires Catlab.
"""
function ndemes end

"""
    population_schema()
    population_schema(kind::Symbol)

The schema of the population ACSet. With no arguments (or `kind = :flat`), returns the
legacy flat schema `SchPopulation` (individuals, alleles, `owner`, `effect`, `env`,
`genotype`, `phenotype`, `fitness`) used by [`lift`](@ref) and [`lower!`](@ref). With
`kind = :structured`, returns [`structured_population_schema`](@ref)
(`SchStructuredPopulation`), the isomorphism-invariant multi-sort schema with `Deme`,
`Individual`, `Haplotype`, `Locus`, `Allele`, and `Trait`. Requires Catlab.
"""
function population_schema end

"""
    structured_population_schema()

The isomorphism-invariant multi-sort ACSet schema `SchStructuredPopulation` with six
biological sorts:
- `Deme` (`deme_name`, `deme_size`)
- `Individual` (`ind_deme : Individual → Deme`, `ind_sex`, `ind_id`)
- `Haplotype` (`hap_ind : Haplotype → Individual`, `hap_ploidy_slot`)
- `Locus` (`locus_name`, `locus_position`, `locus_effect`)
- `Allele` (`allele_hap : Allele → Haplotype`, `allele_locus : Allele → Locus`, `allele_state`)
- `Trait` (`trait_name`, `trait_ind : Trait → Individual`, `trait_value`)

Two populations differing only by permuting demes, individuals, haplotypes, or loci are
canonically ACSet-isomorphic (`Catlab.is_isomorphic(pop1, pop2) == true`). Use
[`to_population_acset`](@ref) and [`from_population_acset`](@ref) for round-trip conversion
and [`deme_inclusion`](@ref), [`locus_projection`](@ref), [`individual_inclusion`](@ref),
and [`population_isomorphism`](@ref) for `ACSetTransformation` population morphisms.
Requires Catlab.
"""
function structured_population_schema end

"""
    to_population_acset(w::World; deme_name = "", ind_sex = "hermaphrodite", ind_ids = nothing,
                        phased = false, locus_names = nothing, locus_positions = nothing,
                        locus_effects = nothing)
    to_population_acset(s; deme_names = nothing, ind_sex = "hermaphrodite", ind_ids = nothing,
                        phased = false, locus_names = nothing, locus_positions = nothing,
                        locus_effects = nothing)

Convert a `World` or stratified metapopulation `s` into an isomorphism-invariant multi-sort
ACSet on [`structured_population_schema`](@ref) (`SchStructuredPopulation`).

By default, positional labels (`deme_name`, `ind_id`, `locus_name`) are empty strings,
`locus_position = 0.0`, `locus_effect = 1.0`, and `hap_ploidy_slot = 0` (`phased = false`),
so permuting demes, individuals, homologous haplotypes, or loci yields canonically
ACSet-isomorphic populations (`Catlab.is_isomorphic(pop1, pop2) == true`). Pass explicit
`deme_names`, `ind_ids`, `phased = true`, `locus_names`, `locus_positions`, or
`locus_effects` to attach semantic labels/phasing/map coordinates. Requires Catlab.
"""
function to_population_acset end

"""
    from_population_acset(pop, p::Params) -> World or Stratified
    from_population_acset(pop, ps::AbstractVector{Params}) -> Stratified

Reconstruct a [`World`](@ref) (when `pop` has 1 deme) or a stratified metapopulation (when
`pop` has multiple demes) from a `SchStructuredPopulation` ACSet, inverting
[`to_population_acset`](@ref) independently of part insertion order. When loci carry
distinct `locus_position` values, loci are ordered canonically by ascending position.
Requires Catlab.
"""
function from_population_acset end

"""
    from_population_acset!(pop, w::World; deme = 1) -> World

Write the genomes, environmental deviations, and size of deme `deme` of a
`SchStructuredPopulation` ACSet `pop` into `w`, and run [`develop!`](@ref). Requires Catlab.
"""
function from_population_acset! end

"""
    permute_population(pop; deme_perm = nothing, ind_perm = nothing, hap_perm = nothing,
                       locus_perm = nothing, allele_perm = nothing, trait_perm = nothing)

Return a copy of a `SchStructuredPopulation` ACSet `pop` whose part indices for any subset
of the six sorts (`Deme`, `Individual`, `Haplotype`, `Locus`, `Allele`, `Trait`) have been
re-indexed by the given permutations. The returned ACSet is always canonically isomorphic
to `pop` (`Catlab.is_isomorphic(pop, permute_population(pop; ...)) == true`). Requires Catlab.
"""
function permute_population end

"""
    deme_inclusion(pop, deme_ids) -> ACSetTransformation

Restrict a `SchStructuredPopulation` ACSet `pop` to the demes `deme_ids` (a collection of
deme part indices or deme names) and return the monic `ACSetTransformation`
`ι : subpop ↪ pop` (`Catlab.is_natural(ι) && Catlab.is_monic(ι)`). The restricted
subpopulation is `Catlab.dom(ι)`. Requires Catlab.
"""
function deme_inclusion end

"""
    locus_projection(pop, locus_ids) -> ACSetTransformation

Project a `SchStructuredPopulation` ACSet `pop` onto the subset of loci `locus_ids` (part
indices or locus names), keeping all demes, individuals, haplotypes, and traits while
retaining only the selected loci and their alleles, and return the monic
`ACSetTransformation` `ι : subpop ↪ pop`. `genotypes(Catlab.dom(ι))` gives the additive
breeding values contributed by `locus_ids` alone. Requires Catlab.
"""
function locus_projection end

"""
    individual_inclusion(pop, ind_ids) -> ACSetTransformation

Restrict a `SchStructuredPopulation` ACSet `pop` to the individuals `ind_ids` (part indices)
together with their demes, haplotypes, alleles, traits, and loci, returning the monic
`ACSetTransformation` `ι : subpop ↪ pop`. Requires Catlab.
"""
function individual_inclusion end

"""
    population_isomorphism(pop1, pop2) -> Union{Nothing, ACSetTransformation}

Return a canonical isomorphism `φ : pop1 ≅ pop2` as a Catlab `ACSetTransformation`
(`Catlab.is_natural(φ) && Catlab.is_iso(φ)`), or `nothing` if `pop1` and `pop2` are not
ACSet-isomorphic. Requires Catlab.
"""
function population_isomorphism end

"""
    kernel_to_moments_morphism(; loci = :multilocus, erosion = false, model = OneTraitModel(),
                               between = false) -> ModelMorphism

Construct the canonical natural transformation ``\\alpha : K \\Rightarrow M`` from `:kernel`
semantics to `:moments` semantics (under closure `loci`), with explicit stage component
maps ``\\alpha_{\\mathrm{Zygotes}}, \\alpha_{\\mathrm{Adults}}, \\alpha_{\\mathrm{Survivors}},
\\alpha_{\\mathrm{Offspring}}`` extracting empirical means, variances, and haplotype
second moments (genic and LD components) from a `World` or metapopulation at each stage.
Requires Catlab.
"""
function kernel_to_moments_morphism end

"""
    moments_closure_morphism(from_loci::Symbol, to_loci::Symbol; model = OneTraitModel()) -> ModelMorphism

Construct the natural transformation ``\\alpha : M_{\\mathrm{from}} \\Rightarrow M_{\\mathrm{to}}``
between two closures of the `:moments` lowering (`:rare_local`, `:rare_alleles`,
`:multilocus`, `:aggregate`), with stage components projecting finer moment states (local
gains, rare-allele fourth cumulant `α²`, haplotype LD `DemeCov`) to coarser moment states.
Requires Catlab.
"""
function moments_closure_morphism end

"""
    moments_conjugacy_morphism(p_plastic::Params, p_plain::Params) -> ModelMorphism

Construct the exact `:moments ⇒ :moments` natural transformation realising the phenotypic
plasticity conjugacy from a plastic population (`Plasticity = b`, `OptimumSlope = B`,
rate `k`) to a plain population at rate `(1 - b/B) k` (exact 0 naturality defect on every
step of the life cycle when `CueLag = 0` and `PlasticityCostSD = Inf`). Requires Catlab.
"""
function moments_conjugacy_morphism end

"""
    deme_permutation_morphism(perm::AbstractVector{<:Integer}; functor = :moments) -> ModelMorphism

Construct a natural transformation permuting demes by `perm` on multi-deme states of
`functor` (`:moments`, `:kernel`, or `:eidos`). On symmetric migration graphs (e.g.
[`island_migration`](@ref), or rotations/reflections of circular [`stepping_stone`](@ref))
this is an exact natural transformation with `0.0` defect on both selection and migration.
Requires Catlab.
"""
function deme_permutation_morphism end

"""
    eidos_rename_morphism(pop_map::AbstractDict{<:AbstractString,<:AbstractString}) -> ModelMorphism

Construct an exact `:eidos ⇒ :eidos` natural transformation renaming SLiM subpopulation
identifiers (e.g. `Dict("p1" => "d1", "p2" => "d2")`) across every life-cycle stage.
Requires Catlab.
"""
function eidos_rename_morphism end

"""
    kernel_to_eidos_morphism(; pops = nothing) -> ModelMorphism

Construct a `:kernel ⇒ :eidos` natural transformation mapping kernel states at each stage
to their stage-typed [`EidosState`](@ref) descriptor, enabling naturality verification and
vertical composition with `:eidos ⇒ :eidos` morphisms. Requires Catlab.
"""
function kernel_to_eidos_morphism end

"""
    lift(w::World)

The parents of `w` as an ACSet on [`population_schema`](@ref). Run
[`develop!`](@ref) first for the genotype and phenotype attributes to be current.
Requires Catlab.
"""
function lift end

"""
    lower!(pop, w::World)

Write the genomes and environmental deviations of the ACSet `pop` into `w`, inverting
[`lift`](@ref), and recompute genotypes and phenotypes. `pop` must have `PopSize`
individuals (at most `PopSize`, which becomes the population size `N`, when the population
is density-regulated) with `NoQTL × Ploidy` alleles each, taken in the order of their parts (locus
fastest, then chromosome), as `lift` adds them; otherwise an `ArgumentError`. Returns
`w`. Requires Catlab.
"""
function lower! end

"""
    genotypes(pop)

Each individual's genotype, computed on the ACSet by summing the effects of the alleles
in the preimage of `owner` (for `SchPopulation`) or `locus_effect * allele_state` over
`hap_ind` and `allele_hap` (for `SchStructuredPopulation`). Requires Catlab.
"""
function genotypes end

"""
    phenotypes(pop)

Each individual's phenotype on the ACSet, genotype plus environmental deviation.
Requires Catlab.
"""
function phenotypes end

"""
    genome_from_acset(pop, L, P)

The `(L, P, N)` genome array of a population ACSet, inverting [`lift`](@ref). Requires
Catlab.
"""
function genome_from_acset end

const CATEGORICAL = (
    lifecycle, withparams, lower, slim_script, operators, operator, demes,
    run_composed, migrate!, migration, totalpop, ndemes, population_schema,
    structured_population_schema, to_population_acset, from_population_acset,
    from_population_acset!, permute_population, deme_inclusion, locus_projection,
    individual_inclusion, population_isomorphism,
    lift, lower!, genotypes, phenotypes, genome_from_acset, run_moments,
    moments_replicates, check_naturality, naturality_steps, model_morphisms,
    closure_order, kernel_to_moments_morphism, moments_closure_morphism,
    moments_conjugacy_morphism, deme_permutation_morphism, eidos_rename_morphism,
    kernel_to_eidos_morphism, explain, support_matrix, support_markdown,
)

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
        if any(f -> exc.f === f, CATEGORICAL) &&
                Base.get_extension(@__MODULE__, :QTLSimCatlabExt) === nothing
            print(
                io, "\n`", nameof(exc.f), "` is part of QTLSim's categorical layer, ",
                "which is loaded with Catlab: run `import Catlab` first."
            )
        end
    end
end
