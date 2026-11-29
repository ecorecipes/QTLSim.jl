"""
    QTLSimCatlabExt

The categorical layer of QTLSim, loaded with Catlab. The life cycle is a morphism of a
free category whose objects are the stages of a generation (`lifecycle.jl`), lowered by
functors to the simulation kernel, where each step is an `Operator` composed with
Catlab's `⋅` and stratified into demes with its monoidal product `⊗` (`compose.jl`), and
to a SLiM model in Eidos (`eidos.jl`), and to the deterministic recursions of
quantitative-genetic theory on a Gaussian population's moments (`moments.jl`). The population is an attributed C-set (ACSet) on
the schema of `schema.jl`. The facts that justify the decomposition, that composition is
associative, that a run is the iterate of one composed generation and that a lowering is
fixed by its action on the steps, are proved in lean/CategoricalQuantGen/Composition.lean
and Lowering.lean.
"""
module QTLSimCatlabExt

using QTLSim
using QTLSim: World, Params, ReactionNormModel, envsd, records, record!, rescale!, init_env!,
              migration_mixing, NaturalityStepReport, NaturalityReport, EidosState, LIFECYCLE_STAGES
import QTLSim: operators, operator, demes, run_composed, migrate!, migration, totalpop,
               ndemes, population_schema, structured_population_schema,
               to_population_acset, from_population_acset, from_population_acset!,
               permute_population, deme_inclusion, locus_projection, individual_inclusion,
               population_isomorphism, lift, lower!, genotypes, phenotypes,
               genome_from_acset, lifecycle, withparams, lower, slim_script, run_moments,
               moments_replicates, kernel_to_moments_morphism, moments_closure_morphism,
               moments_conjugacy_morphism, deme_permutation_morphism, eidos_rename_morphism,
               kernel_to_eidos_morphism
using Catlab: @present, @acset_type, FreeSchema, FreeSymmetricMonoidalCategory, add_parts!,
              add_part!, set_subpart!, nparts, parts, subpart, incident, functor, head, args,
              dom, codom, Hom, GATExpr, ObExpr, @instance, ThSymmetricMonoidalCategory,
              ACSetTransformation, is_isomorphic, isomorphism, is_natural, is_monic, is_iso
import Catlab: ⋅, ⊗, compose, id, otimes, braid, munit
using Statistics: mean, var, std
using LinearAlgebra: I, det, dot, norm
using Random: randperm, Xoshiro, AbstractRNG

include("compose.jl")
include("schema.jl")
include("eidos.jl")
include("eidos_traits.jl")
include("lifecycle.jl")
include("moments.jl")
include("typed.jl")
include("trait_moments.jl")
include("spectrum.jl")
include("moments_noise.jl")
include("plasticity.jl")
include("naturality.jl")
include("morphisms.jl")
include("support.jl")

end # module
