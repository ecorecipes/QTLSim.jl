# EcologicalInterfaces adapter verbs for QTLSim.Params and QTLSim.World.

const _PARAMS_FIELDS = fieldnames(Params)

function _normalize_params_updates(p::Params, θ::NamedTuple)
    kw = Dict{Symbol,Any}()
    vs_val = nothing
    for (k, v) in pairs(θ)
        if k === :p
            if v isa NamedTuple
                for (pk, pv) in pairs(_normalize_params_updates(p, v))
                    kw[pk] = pv
                end
            else
                throw(ArgumentError("nested :p override must be a NamedTuple, got $(typeof(v))"))
            end
        elseif k in _PARAMS_FIELDS
            kw[k] = v
        elseif k === :K || k === :Ne
            kw[:PopSize] = round(Int, v)
        elseif k === :u
            kw[:MutationRatePerGamete] = Float64(v)
        elseif k === :m
            kw[:MutationScalar] = Float64(v)
        elseif k === :h2
            kw[:Heritability] = Float64(v)
        elseif k === :Vp
            kw[:PhenotypeVar] = Float64(v)
        elseif k === :L
            kw[:NoQTL] = round(Int, v)
        elseif k === :R
            kw[:GrowthRate] = Float64(v)
        elseif k === :ω || k === :omega
            kw[:InitFitnessSD] = Float64(v)
        elseif k === :generations
            kw[:NoGenerations] = round(Int, v)
        elseif k === :seed
            kw[:Seed] = v === nothing ? nothing : Int(v)
        elseif k === :shift
            kw[:MoveFitnessSD] = Float64(v)
            if p.MoveFitnessSDGen == -1 && !haskey(θ, :MoveFitnessSDGen) && v != 0
                kw[:MoveFitnessSDGen] = 0
            end
        elseif k === :Vs
            vs_val = Float64(v)
        else
            throw(ArgumentError("unknown parameter :$k for QTLSim.Params"))
        end
    end
    if vs_val !== nothing
        vp = Float64(get(kw, :PhenotypeVar, p.PhenotypeVar))
        h2 = Float64(get(kw, :Heritability, p.Heritability))
        ve = vp * (1.0 - h2)
        vs_val > ve ||
            throw(ArgumentError("Vs ($vs_val) must exceed environmental variance V_E ($ve)"))
        kw[:InitFitnessSD] = sqrt(vs_val - ve)
    end
    return NamedTuple{Tuple(keys(kw))}(Tuple(values(kw)))
end

EcologicalInterfaces.with_parameters(p::Params, ::Nothing) = p
function EcologicalInterfaces.with_parameters(p::Params, θ::NamedTuple)
    isempty(θ) && return p
    updates = _normalize_params_updates(p, θ)
    return Params(p; updates...)
end
function EcologicalInterfaces.with_parameters(p::Params, θ::AbstractDict)
    isempty(θ) && return p
    nt = NamedTuple{Tuple(Symbol(k) for k in keys(θ))}(Tuple(values(θ)))
    return EcologicalInterfaces.with_parameters(p, nt)
end
EcologicalInterfaces.with_parameters(::Params, θ::Params) = θ

EcologicalInterfaces.with_parameters(w::World, ::Nothing) = w
function EcologicalInterfaces.with_parameters(w::World, θ)
    return World(EcologicalInterfaces.with_parameters(w.p, θ))
end

EcologicalInterfaces.apply_action(p::Params, ::Nothing) = p
EcologicalInterfaces.apply_action(p::Params, ::NoIntervention) = p
function EcologicalInterfaces.apply_action(p::Params, action::NamedTuple)
    return EcologicalInterfaces.with_parameters(p, action)
end
EcologicalInterfaces.apply_action(p::Params, action) = action(p)

EcologicalInterfaces.apply_action(w::World, ::Nothing) = w
EcologicalInterfaces.apply_action(w::World, ::NoIntervention) = w
function EcologicalInterfaces.apply_action(w::World, action::NamedTuple)
    return World(EcologicalInterfaces.apply_action(w.p, action))
end
EcologicalInterfaces.apply_action(w::World, action) = action(w)

function EcologicalInterfaces.simulate(w::World; rng::Union{Nothing,AbstractRNG}=nothing,
                                       seed=nothing, kwargs...)
    sim_rng = if seed !== nothing
        MersenneTwister(seed)
    elseif rng !== nothing
        MersenneTwister(Int(rand(rng, UInt32)))
    else
        MersenneTwister(Int(rand(RandomDevice(), UInt32)))
    end
    return run!(shared_copy(w), sim_rng; kwargs...)
end

function _finite_or_zero(x::Real)
    v = Float64(x)
    return isfinite(v) ? v : 0.0
end

function EcologicalInterfaces.outcome(w::World)
    if w.extinct || w.N <= 0
        return (final_N = 0.0,
                mean_trait = 0.0,
                Vg = 0.0,
                extinct = 1.0,
                survival_generations = Float64(w.gen))
    end
    z = view(w.phenotype, 1:w.N)
    g = view(w.genotype, 1:w.N)
    return (final_N = Float64(w.N),
            mean_trait = _finite_or_zero(mean(z)),
            Vg = w.N >= 2 ? _finite_or_zero(var(g)) : 0.0,
            extinct = 0.0,
            survival_generations = Float64(w.gen))
end

EcologicalInterfaces.outcome(::Params, w::World) = EcologicalInterfaces.outcome(w)

function EcologicalInterfaces.outcome(p::Params, res::NamedTuple)
    ext = Bool(res.extinct)
    final_N = ext ? 0.0 :
              (isempty(res.popsize) ? Float64(p.PopSize) : Float64(res.popsize[end]))
    mean_trait = isempty(res.pheno_mean) ? 0.0 : _finite_or_zero(res.pheno_mean[end])
    vg = isempty(res.geno_var) ? 0.0 : _finite_or_zero(res.geno_var[end])
    surv_gen = ext ? Float64(res.extinct_gen) : Float64(p.NoGenerations)
    return (final_N = final_N,
            mean_trait = mean_trait,
            Vg = vg,
            extinct = ext ? 1.0 : 0.0,
            survival_generations = surv_gen)
end

function EcologicalInterfaces.outcome(w::World, res::NamedTuple)
    return EcologicalInterfaces.outcome(w.p, res)
end
