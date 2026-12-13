# Demography and evolutionary rescue
Simon Frost

- [Overview](#overview)
- [Setup](#setup)
- [A density-regulated population](#a-density-regulated-population)
- [How fast can the environment
  change?](#how-fast-can-the-environment-change)
- [A population in decline](#a-population-in-decline)
- [Demographic noise and drift in the
  theory](#demographic-noise-and-drift-in-the-theory)
- [The genetic variance under the move: an allele-frequency
  spectrum](#the-genetic-variance-under-the-move-an-allele-frequency-spectrum)
- [Summary](#summary)

## Overview

QTSim, and with it the paper ([Pagel et al. 2025](#ref-Pagel2025)),
keeps the population at a fixed size: however few individuals survive
selection, they produce `PopSize` offspring. A population that falls
behind a moving optimum loses nothing until fewer than two survive a
single generation, and then it is gone. Real populations shrink when
their mean fitness falls, smaller populations have less genetic variance
to adapt with, and a population that adapts fast enough can recover.
Whether evolution prevents extinction then depends on a race between
adaptation and decline: evolutionary rescue ([Gomulkiewicz and Holt
1995](#ref-GomulkiewiczHolt1995)).

QTLSim has a density-regulated alternative,
`Demography = :beverton_holt`. This vignette asks how much the fixed
size matters for the paper’s question: how fast can the environment
change before a population that adapts to it goes extinct? It compares
the simulations with the moments lowering of the life cycle, the
deterministic predictions of quantitative-genetic theory for the same
model ([Lande 1976](#ref-Lande1976); [Bürger and Lynch
1995](#ref-BurgerLynch1995)).

## Setup

``` julia
using QTLSim
import Catlab                       # loads the categorical layer, for run_moments
using CairoMakie, DelimitedFiles, Printf, Random, Statistics
CairoMakie.activate!(type = "png")
```

## A density-regulated population

With `n` survivors, carrying capacity `K = PopSize` and `R = GrowthRate`
offspring per survivor at low density, the next generation has
$\mathrm{Poisson}\big(Rn/(1 + (R-1)n/K)\big)$ individuals, at most $K$
(`noffspring`). When a fraction $\bar W$ survives, the population
settles near $K (R\bar W - 1)/((R-1)\bar W)$, and it shrinks when
$R\bar W < 1$. Under stabilising selection $\bar W$ is close to one, so
the population stays close to $K$.

The parameters are those of [Adaptation to a moving
optimum](03_moving_optimum.md), with 5000
generations of stabilising selection before the optimum starts to move.
The growth rates compared are $R = 5$, $2$ and $1.5$, against QTSim’s
fixed size.

``` julia
base = Params(PopSize = 1000, Ploidy = 2, NoQTL = 100, NoGenerations = 7000,
              PhenotypeVar = 0.022, Heritability = 0.32, MutationScalar = 0.004,
              MutationRatePerGamete = 1e-4, RecombPoissonMean = 3.0, InitFitnessSD = 5.0,
              MoveFitnessSDGen = 5000, MoveType = :continuous)
demog = [("fixed (QTSim)", (Demography = :fixed,)),
         ("R = 5", (Demography = :beverton_holt, GrowthRate = 5.0)),
         ("R = 2", (Demography = :beverton_holt, GrowthRate = 2.0)),
         ("R = 1.5", (Demography = :beverton_holt, GrowthRate = 1.5))]

eq = Vector{Any}(undef, length(demog))
Threads.@threads :greedy for k in eachindex(demog)
    q = Params(base; demog[k][2]..., MoveFitnessSDGen = -1, NoGenerations = 5000)
    o = simulate(q; seed = k)
    eq[k] = (; N = mean(o.popsize[4001:end]), W = mean(o.mean_fitness[4001:end]),
             VG = mean(o.geno_var[4001:end]), sd = mean(sqrt.(o.pheno_var[4001:end])),
             m = run_moments(q))
end
println("| demography | population size | predicted from W̄ | moments lowering | mean fitness | V_G | phenotypic SD |")
println("|:--|--:|--:|--:|--:|--:|--:|")
for (k, (name, kw)) in enumerate(demog)
    e = eq[k]; R = get(kw, :GrowthRate, Inf)
    pred = isinf(R) ? 1000.0 : 1000 * (R * e.W - 1) / ((R - 1) * e.W)
    @printf("| %s | %.0f | %.0f | %d | %.4f | %.4f | %.3f |\n", name, e.N, pred, e.m.popsize[end], e.W, e.VG, e.sd)
end
```

| demography | population size | predicted from W̄ | moments lowering | mean fitness | V_G | phenotypic SD |
|:---|---:|---:|---:|---:|---:|---:|
| fixed (QTSim) | 1000 | 1000 | 1000 | 0.9949 | 0.0935 | 0.329 |
| R = 5 | 986 | 999 | 998 | 0.9951 | 0.0841 | 0.314 |
| R = 2 | 979 | 994 | 993 | 0.9940 | 0.1204 | 0.367 |
| R = 1.5 | 972 | 990 | 985 | 0.9952 | 0.0820 | 0.311 |

At equilibrium every population is within 3% of its carrying capacity, a
little below the value predicted from its mean fitness: random
fluctuations in size, which the prediction ignores, pull the average
down. The phenotypic standard deviation, which sets the scale of the
rates below, is about a third.

## How fast can the environment change?

Each demography faces seven rates of change, from 0.005 to 0.2 per
generation (about 1.5% to 60% of a phenotypic standard deviation), six
populations each, for up to 2000 generations after the move. The moments
lowering gives each rate a prediction: the generation in which fewer
than two individuals are expected to survive, or, under density
regulation, the population is expected to fall below one. Its default
population is infinite, and these are not: with 100 loci and rare
mutations an infinite population would hold several times their genetic
variance (the section on drift below), so the prediction here is the
moments lowering with drift, `erosion = true`. For one diploid trait the
lowering is by default the rare-alleles closure of the multilocus
Gaussian model (`loci = :rare_alleles`), which allows for loci that
carry a few rare mutants rather than many small ones.

``` julia
rates = [0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2]
jobs = [(i, d, rep) for i in eachindex(demog) for d in rates for rep in 1:6]
res = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for k in eachindex(jobs)
    i, d, rep = jobs[k]
    o = simulate(Params(base; demog[i][2]..., MoveFitnessSD = d); seed = 1000k + rep)
    res[k] = (; i, d, extinct = o.extinct, T = o.extinct ? o.extinct_gen - 5000 : missing)
end
predicted = Dict((i, d) => run_moments(Params(base; demog[i][2]..., MoveFitnessSD = d); erosion = true)
                 for i in eachindex(demog) for d in rates)
spectrum = Dict((i, d) => run_moments(Params(base; demog[i][2]..., MoveFitnessSD = d); loci = :spectrum)
                for i in eachindex(demog) for d in rates)
Tpred(i, d) = (m = predicted[(i, d)]; m.extinct ? m.extinct_gen - 5000 : missing)
Tspec(i, d) = (m = spectrum[(i, d)]; m.extinct ? m.extinct_gen - 5000 : missing)

println("| rate | ", join(first.(demog), " | "), " |")
println("|:--|", repeat("--:|", length(demog)))
for d in rates
    cells = map(eachindex(demog)) do i
        rs = filter(r -> r.i == i && r.d == d, res)
        died = filter(r -> r.extinct, rs)
        tp, ts = Tpred(i, d), Tspec(i, d)
        s = length(died) >= 3 ? @sprintf("%d", round(Int, median(r.T for r in died))) : "survive"
        @sprintf("%s (%d/6) [%s; %s]", s, length(rs) - length(died), ismissing(tp) ? "survives" : string(tp),
                 ismissing(ts) ? "survives" : string(ts))
    end
    @printf("| %.3f | %s |\n", d, join(cells, " | "))
end
```

| rate | fixed (QTSim) | R = 5 | R = 2 | R = 1.5 |
|:---|---:|---:|---:|---:|
| 0.005 | survive (6/6) \[survives; survives\] | survive (6/6) \[survives; survives\] | survive (6/6) \[survives; survives\] | survive (6/6) \[survives; survives\] |
| 0.010 | survive (6/6) \[survives; survives\] | survive (6/6) \[survives; survives\] | survive (4/6) \[survives; survives\] | 1266 (0/6) \[survives; 1532\] |
| 0.020 | 1519 (0/6) \[survives; 1492\] | 867 (0/6) \[1576; 929\] | 548 (0/6) \[727; 618\] | 427 (0/6) \[465; 453\] |
| 0.030 | 846 (0/6) \[1267; 861\] | 522 (0/6) \[663; 521\] | 326 (0/6) \[357; 345\] | 224 (0/6) \[256; 257\] |
| 0.050 | 450 (0/6) \[563; 464\] | 250 (0/6) \[289; 270\] | 171 (0/6) \[179; 179\] | 138 (0/6) \[140; 141\] |
| 0.100 | 203 (0/6) \[227; 211\] | 116 (0/6) \[120; 119\] | 84 (0/6) \[83; 84\] | 68 (0/6) \[70; 70\] |
| 0.200 | 96 (0/6) \[101; 98\] | 57 (0/6) \[57; 57\] | 43 (0/6) \[43; 43\] | 37 (0/6) \[37; 37\] |

Each cell is the median time to extinction after the move, the number of
the six populations alive 2000 generations after it (in parentheses),
and two predictions of the moments lowering \[in brackets\]: the
rare-alleles closure with drift (the default model, `erosion = true`),
then the allele-frequency spectrum (`loci = :spectrum`, below).

``` julia
fig = Figure(size = (720, 430))
ax = Axis(fig[1, 1], xscale = log10, yscale = log10, xlabel = "rate of change per generation",
          ylabel = "generations to extinction")
colors = [:black, :teal, :darkorange, :crimson]
for (i, (name, _)) in enumerate(demog)
    ds = Float64[]; Ts = Float64[]
    for d in rates
        died = filter(r -> r.i == i && r.d == d && r.extinct, res)
        length(died) >= 3 && (push!(ds, d); push!(Ts, median(r.T for r in died)))
    end
    scatter!(ax, ds, Ts, color = colors[i], label = name)
    pd = [d for d in rates if !ismissing(Tpred(i, d))]
    lines!(ax, pd, [Tpred(i, d) for d in pd], color = colors[i], linestyle = :dash)
    ps = [d for d in rates if !ismissing(Tspec(i, d))]
    lines!(ax, ps, [Tspec(i, d) for d in ps], color = colors[i])
end
axislegend(ax, position = :rt)
fig
```

```@raw html
<div id="fig-extinction">
```

![](10_demography_and_rescue_files/figure-commonmark/fig-extinction-output-1.png)

Figure 1: Time to extinction after the optimum starts moving, against
the rate of change (medians of six populations; populations alive after
2000 generations are not shown). Dashed lines: the prediction of the
rare-alleles closure with drift; solid lines: the allele-frequency
spectrum.

```@raw html
</div>
```

Density regulation shortens every population’s life, and the lower the
growth rate, the shorter. At the fast rates the population is far behind
the optimum within a few generations: under QTSim’s fixed size it dies
when survival collapses, while a density-regulated population is already
shrinking, by a factor $R\bar W$ each generation, as soon as its mean
fitness falls below $1/R$. With $R = 1.5$ populations die in about a
third of the time they last at a fixed size.

The sustainable rate moves too. At a fixed size every population
survived 0.01 per generation, about 3% of a standard deviation, the
paper’s estimate of the maximum sustainable rate. With $R = 2$ two of
six died at that rate, and with $R = 1.5$ all six did; only 0.005, about
1.5% of a standard deviation, was sustained by every demography. A
population that cannot grow fast enough to make good its losses cannot
sustain the rates a population of fixed size can.

The moments lowering with drift predicts the time to extinction closely
at fast rates, where the outcome is decided by the lag: within 5% at 0.2
per generation for every demography, and at 0.1 within 4% under density
regulation and 12% at a fixed size. At slow rates its populations live
too long: at a fixed size it predicts 1267 generations at 0.03, against
846 simulated, and survival at 0.02, which none of the six managed; with
$R = 1.5$ it predicts survival at 0.01, where all six died. The section
on demographic noise and drift below shows that the error lies in the
genetic variance, not in the population size, and introduces the second
prediction, the allele-frequency spectrum, which follows how the
variance changes under the move: it predicts 861 generations at 0.03 at
a fixed size, death at 0.02 (1492 against 1519 simulated), and with
$R = 1.5$ death at 0.01 (1532 against 1266).

## A population in decline

The trajectories of one population of each demography at 0.02 per
generation show the difference: the fixed-size population stays at 1000
until it dies, while the density-regulated populations shrink, faster
the lower their growth rate, and die small.

``` julia
fig = Figure(size = (720, 330))
ax = Axis(fig[1, 1], xlabel = "generations after the move", ylabel = "population size")
for (i, (name, kw)) in enumerate(demog)
    o = simulate(Params(base; kw..., MoveFitnessSD = 0.02); seed = 7)
    k = findall(>=(4900), o.gen)
    lines!(ax, o.gen[k] .- 5000, o.popsize[k], color = colors[i], label = name)
end
axislegend(ax, position = :lb)
fig
```

```@raw html
<div id="fig-decline">
```

![](10_demography_and_rescue_files/figure-commonmark/fig-decline-output-1.png)

Figure 2: Population size after the optimum starts moving at 0.02 per
generation, one population of each demography.

```@raw html
</div>
```

## Demographic noise and drift in the theory

The moments lowering follows one deterministic trajectory. Two kinds of
chance are left out of it. The first is demographic: given the mean
fitness $\bar W_t$ of generation $t$, the number of survivors is
binomial, and under density regulation the number of offspring is
Poisson. `extinction_distribution` follows the size of the population
along the trajectory of $\bar W_t$ as a Markov chain on $0, \dots, K$,
exactly as the kernel draws it (binomial survival, at least two
survivors, $\min(K, \mathrm{Poisson})$ offspring), and gives the
probability of extinction by each generation. At a fixed size each
generation is an independent trial, lost with probability
$P(\mathrm{Binomial}(N, \bar W_t) < 2)$. (Its `method = :branching`
linearises the density dependence instead: each survivor has Poisson
offspring at the per-capita rate of the trajectory, a Galton–Watson
process whose extinction probability comes from iterating generating
functions. Near $K$ that process lacks the regulation that holds the
size to the trajectory, so it spreads the sizes too widely and brings
extinction forward; the chain does not.)

The second is genetic drift. With `erosion = true`, `run_moments`
follows the expected haplotype moments of a population of its expected
size whose parents are the expected survivors, so that the genic
variance loses about $1/(2N_e)$ of itself each generation, with $N_e$
the expected number of survivors. Drift then matters most when few
survive, which is when the population is far behind the optimum.

The simulations are 100 populations of each demography at five slow
rates, the rates at which the deterministic prediction failed. Each run
is `simulate` with its own seed; the 5000 generations before the move do
not depend on the rate, so each population’s first 5000 generations are
run once and copied, with the random number generator, for each rate,
which gives the same runs. The runs are stored in `rescue_runs.csv`
(delete it to rerun them, about 15 minutes on three threads).

``` julia
const CACHE = joinpath(@__DIR__, "rescue_runs.csv")
slow = [0.005, 0.01, 0.015, 0.02, 0.03]
function run_rescue_row(i, rep)
    p = Params(base; demog[i][2]...)
    w, rng = World(p), MersenneTwister(100_000i + rep)
    init_env!(w, rng)
    rec = QTLSim.records()
    for it in 0:4999
        w.gen = it
        generation!(w, rng; rec)
    end
    Ts = map(slow) do d                  # the same as simulate(Params(p; MoveFitnessSD = d); seed)
        w2, rng2 = deepcopy(w), deepcopy(rng)
        w2.p = Params(p; MoveFitnessSD = d)
        for it in 5000:6999
            w2.gen = it
            generation!(w2, rng2)
            w2.extinct && return it - 5000
        end
        -1
    end
    return Any[i, rep, mean(rec.geno_var[4001:5000]), Ts...]
end

if !isfile(CACHE)
    jobs = [(i, rep) for i in eachindex(demog) for rep in 1:100]
    rows = Vector{Vector{Any}}(undef, length(jobs))
    Threads.@threads :greedy for k in eachindex(jobs)
        i, rep = jobs[k]
        rows[k] = run_rescue_row(i, rep)
    end
    open(CACHE, "w") do io
        println(io, join(["demography", "rep", "vg_premove", ("T_" .* string.(slow))...], ','))
        writedlm(io, rows, ',')
    end
end
runs = readdlm(CACHE, ',', header = true)[1]
# Verify that the cached CSV comes from this kernel by rerunning one fixed-size and one
# density-regulated population (i = 1 and i = 3, replicate 1).
check_rows = [(1, 1), (3, 1)]
stored_runs_reproduce = all(check_rows) do (i, rep)
    c = run_rescue_row(i, rep)
    j = findfirst(r -> runs[r, 1] == i && runs[r, 2] == rep, axes(runs, 1))
    isapprox(c[3], runs[j, 3]; rtol = 1e-12) && Int.(c[4:end]) == Int.(runs[j, 4:end])
end
(; stored_runs_reproduce, n_rows = size(runs, 1))
```

    (stored_runs_reproduce = true, n_rows = 400)

Rerunning two stored populations (`fixed` and `R = 2`, replicate 1)
reproduces their cached pre-move genetic variance and all five
extinction times (`stored_runs_reproduce = true`).

For each demography and rate the table gives the simulated outcome and
six predictions: the deterministic one of the moments lowering, the same
trajectory with demographic noise, the trajectory with drift (and
demographic noise), the same started at the move from the genetic
variance the simulated populations had then, rather than the theory’s
own, and the last two the same for the allele-frequency spectrum
(`loci = :spectrum`, with demographic noise; introduced below).

``` julia
gT(m) = m.extinct ? m.extinct_gen - 5000 : missing
cell(T) = ismissing(T) ? "survives" : string(T)
dcell(e, off) = ismissing(e.median) ? (e.psurvive >= 0.995 ? "survives" : @sprintf("%.0f%% survive", 100e.psurvive)) :
                string(e.median - off)
cells = [(i, d) for i in eachindex(demog) for d in slow]
preds = Vector{Any}(undef, length(cells))
Threads.@threads :greedy for k in eachindex(cells)
    i, d = cells[k]
    p = Params(base; demog[i][2]..., MoveFitnessSD = d)
    m, me, ms = run_moments(p), run_moments(p; erosion = true), run_moments(p; loci = :spectrum)
    q = Params(p; MoveFitnessSDGen = 0, NoGenerations = 2000)       # from the move on
    vg = mean(runs[runs[:, 1] .== i, 3])
    mc = run_moments(q; VG = vg, erosion = true)
    msc = run_moments(q; VG = vg, loci = :spectrum)
    preds[k] = (; det = gT(m), noise = extinction_distribution(p, m; from = 5000),
                drift = extinction_distribution(p, me; from = 5000),
                calib = extinction_distribution(q, mc), spec = extinction_distribution(p, ms; from = 5000),
                speccalib = extinction_distribution(q, msc), vg)
end
theory = Dict(zip(cells, preds))
simT(i, j) = [t < 0 ? missing : t for t in runs[runs[:, 1] .== i, 3+j]]
fmtT(x) = isinf(x) ? ">2000" : string(round(Int, x))
println("| demography | rate | alive (of 100) | simulated median (IQR) | deterministic | + demographic noise | + drift | + drift, simulated V_G | allele spectrum | spectrum, simulated V_G |")
println("|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
for (i, (name, _)) in enumerate(demog), (j, d) in enumerate(slow)
    T = simT(i, j); th = theory[(i, d)]
    srt = sort([ismissing(t) ? Inf : float(t) for t in T])     # survivors outlive everything
    q = [srt[ceil(Int, f * length(srt))] for f in (0.25, 0.5, 0.75)]
    s = isinf(q[2]) ? "survive" : @sprintf("%s (%s–%s)", fmtT(q[2]), fmtT(q[1]), fmtT(q[3]))
    @printf("| %s | %.3f | %d | %s | %s | %s | %s | %s | %s | %s |\n", name, d, count(ismissing, T), s,
            cell(th.det), dcell(th.noise, 5000), dcell(th.drift, 5000), dcell(th.calib, 0), dcell(th.spec, 5000), dcell(th.speccalib, 0))
end
```

| demography | rate | alive (of 100) | simulated median (IQR) | deterministic | \+ demographic noise | \+ drift | \+ drift, simulated V_G | allele spectrum | spectrum, simulated V_G |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| fixed (QTSim) | 0.005 | 100 | survive | survives | survives | survives | survives | survives | survives |
| fixed (QTSim) | 0.010 | 100 | survive | survives | survives | survives | survives | survives | survives |
| fixed (QTSim) | 0.015 | 100 | survive | survives | survives | survives | survives | survives | survives |
| fixed (QTSim) | 0.020 | 0 | 1492 (1425–1568) | survives | survives | survives | survives | 1424 | 1396 |
| fixed (QTSim) | 0.030 | 0 | 830 (806–863) | survives | survives | 1226 | 1171 | 820 | 805 |
| R = 5 | 0.005 | 100 | survive | survives | survives | survives | survives | survives | survives |
| R = 5 | 0.010 | 100 | survive | survives | survives | survives | survives | survives | survives |
| R = 5 | 0.015 | 2 | 1498 (1370–1636) | survives | survives | survives | survives | 1501 | 1462 |
| R = 5 | 0.020 | 0 | 913 (850–983) | survives | survives | 1565 | 1473 | 919 | 896 |
| R = 5 | 0.030 | 0 | 500 (478–525) | survives | survives | 655 | 627 | 515 | 503 |
| R = 2 | 0.005 | 100 | survive | survives | survives | survives | survives | survives | survives |
| R = 2 | 0.010 | 56 | survive | survives | survives | survives | survives | survives | survives |
| R = 2 | 0.015 | 0 | 876 (806–931) | survives | survives | 1389 | 1265 | 971 | 927 |
| R = 2 | 0.020 | 0 | 549 (521–593) | survives | survives | 715 | 665 | 608 | 582 |
| R = 2 | 0.030 | 0 | 323 (308–337) | survives | survives | 349 | 335 | 338 | 326 |
| R = 1.5 | 0.005 | 100 | survive | survives | survives | survives | survives | survives | survives |
| R = 1.5 | 0.010 | 0 | 1264 (1148–1423) | survives | survives | survives | 91% survive | 1508 | 1436 |
| R = 1.5 | 0.015 | 0 | 633 (585–709) | survives | survives | 777 | 726 | 697 | 665 |
| R = 1.5 | 0.020 | 0 | 399 (368–434) | survives | survives | 452 | 432 | 441 | 423 |
| R = 1.5 | 0.030 | 0 | 240 (229–254) | survives | survives | 249 | 243 | 250 | 243 |

Times are generations after the move: the simulated median and
interquartile range (when at least half the populations died within 2000
generations; the survivors count as the longest-lived), and the
predicted median time to extinction.

``` julia
println("| demography | V_G before the move, simulated | rare alleles (moments lowering) | with drift | multilocus Gaussian | with drift | allele spectrum |")
println("|:--|--:|--:|--:|--:|--:|--:|")
for (i, (name, kw)) in enumerate(demog)
    p = Params(base; kw..., MoveFitnessSD = 0.01)
    @printf("| %s | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f |\n", name, theory[(i, 0.01)].vg,
            run_moments(p).geno_var[5000], run_moments(p; erosion = true).geno_var[5000],
            run_moments(p; loci = :multilocus).geno_var[5000], run_moments(p; erosion = true, loci = :multilocus).geno_var[5000],
            run_moments(p; loci = :spectrum).geno_var[5000])
end
```

| demography | V_G before the move, simulated | rare alleles (moments lowering) | with drift | multilocus Gaussian | with drift | allele spectrum |
|:---|---:|---:|---:|---:|---:|---:|
| fixed (QTSim) | 0.0917 | 0.2274 | 0.0953 | 0.2550 | 0.1032 | 0.0983 |
| R = 5 | 0.0924 | 0.2274 | 0.0952 | 0.2550 | 0.1031 | 0.0983 |
| R = 2 | 0.0900 | 0.2274 | 0.0950 | 0.2550 | 0.1028 | 0.0980 |
| R = 1.5 | 0.0905 | 0.2274 | 0.0947 | 0.2550 | 0.1025 | 0.0977 |

``` julia
fig = Figure(size = (760, 560))
cases = [(1, 0.02), (2, 0.02), (3, 0.015), (4, 0.01)]
for (k, (i, d)) in enumerate(cases)
    ax = Axis(fig[(k - 1) ÷ 2 + 1, (k - 1) % 2 + 1], title = @sprintf("%s, rate %.3f", demog[i][1], d),
              xlabel = "generations after the move", ylabel = "P(extinct)", limits = (0, 2000, 0, 1))
    T = sort(collect(skipmissing(simT(i, findfirst(==(d), slow)))))
    stairs!(ax, [0; T; 2000], [0; (1:length(T)) ./ 100; length(T) / 100], color = :black, step = :post,
            label = "simulated")
    th = theory[(i, d)]
    lines!(ax, th.noise.gen .- 5000, th.noise.pext, color = :steelblue, label = "demographic noise")
    lines!(ax, th.drift.gen .- 5000, th.drift.pext, color = :darkorange, label = "+ drift")
    lines!(ax, th.calib.gen, th.calib.pext, color = :crimson, label = "+ drift, simulated V_G")
    lines!(ax, th.spec.gen .- 5000, th.spec.pext, color = :seagreen, linewidth = 2.5, label = "allele spectrum")
    k == 2 && axislegend(ax, position = :rb, labelsize = 11)
    ismissing(th.det) || vlines!(ax, th.det, color = :steelblue, linestyle = :dash)
end
fig
```

```@raw html
<div id="fig-extinction-distribution">
```

![](10_demography_and_rescue_files/figure-commonmark/fig-extinction-distribution-output-1.png)

Figure 3: The distribution of the time to extinction at one slow rate
for each demography: the fraction of the 100 simulated populations
extinct by each generation after the move (black), and the predicted
probability of extinction with demographic noise along the deterministic
trajectory (blue), with drift (orange), with drift from the simulated
genetic variance at the move (red), and along the trajectory of the
allele-frequency spectrum (green). Dashed: the deterministic prediction.

```@raw html
</div>
```

Demographic noise alone changes nothing here: along the deterministic
trajectory no population is ever close to extinction at these rates. The
deterministic moments lowering predicts that every population survives
every slow rate, while all 100 died at 0.02 and 0.03 with every
demography, and all or nearly all (98 with $R = 5$) at 0.015 under
density regulation. Nor can the noise explain the spread: the predicted
distributions of the time to extinction are much narrower than the
simulated ones, and only one prediction gives a probability of survival
between 0 and 1 (91% with $R = 1.5$ at 0.01, from the simulated
variance, where none of the 100 survived), while with $R = 2$ at 0.01,
56 of 100 populations survived. The variation among populations is
genetic.

The genetic variance is where the theory fails. With weak stabilising
selection ($V_s = \omega^2 + V_E \approx 25$) and rare mutations (0.01
per gamete), the variance is held by a few alleles at a time, closer to
the house-of-cards balance than to an infinite Gaussian population
(vignette 02). Without drift the rare-alleles closure holds 2.5 times
the simulated variance at the move (0.227 against about 0.092, and still
rising toward its equilibrium, 0.44; the multilocus Gaussian model,
0.255 and 0.55), so its populations keep up with rates that kill the
simulated ones. With drift it holds 4% more than the simulations (0.095;
the Gaussian model 12%, 0.103), close before the move. After the move
the simulated variance falls, as directional selection fixes the alleles
that carried it and drift erodes it among the few survivors, while the
moments lowering, in which selection moves the mean without using up
much variance, keeps most of it (the deterministic model’s variance even
grows, still converging):

``` julia
vgcases = [(1, 0.02), (4, 0.01)]
vgsim = Matrix{Vector{Float64}}(undef, 2, 12)
Threads.@threads :greedy for k in 1:24
    ci, r = (k - 1) ÷ 12 + 1, (k - 1) % 12 + 1
    c = vgcases[ci]
    o = simulate(Params(base; demog[c[1]][2]..., MoveFitnessSD = c[2]); seed = 77r)
    g(t) = (j = findfirst(==(t), o.gen); j === nothing ? NaN : mean(o.geno_var[j-20:j]))
    vgsim[ci, r] = g.([4999, 5500, 6000])
end
println("| demography, rate | | at the move | 500 generations after | 1000 after |")
println("|:--|:--|--:|--:|--:|")
for (ci, c) in enumerate(vgcases)
    v = [filter(!isnan, [vgsim[ci, r][t] for r in 1:12]) for t in 1:3]
    @printf("| %s, %.3f | simulated | %s |\n", demog[c[1]][1], c[2],
            join((@sprintf("%.4f (%d)", mean(x), length(x)) for x in v), " | "))
    p = Params(base; demog[c[1]][2]..., MoveFitnessSD = c[2])
    for (label, m) in (("moments", run_moments(p)), ("with drift", run_moments(p; erosion = true)),
                       ("allele spectrum", run_moments(p; loci = :spectrum)))
        vals = [(j = findfirst(==(t), m.gen); j === nothing ? "extinct" : @sprintf("%.4f", m.geno_var[j]))
                for t in (4999, 5500, 6000)]
        @printf("| | %s | %s |\n", label, join(vals, " | "))
    end
end
```

| demography, rate |  | at the move | 500 generations after | 1000 after |
|:---|:---|---:|---:|---:|
| fixed (QTSim), 0.020 | simulated | 0.0916 (12) | 0.0713 (12) | 0.0299 (12) |
|  | moments | 0.2274 | 0.2430 | 0.2575 |
|  | with drift | 0.0953 | 0.0916 | 0.0808 |
|  | allele spectrum | 0.0983 | 0.0756 | 0.0185 |
| R = 1.5, 0.010 | simulated | 0.0924 (12) | 0.0779 (12) | 0.0508 (11) |
|  | moments | 0.2274 | 0.2430 | 0.2575 |
|  | with drift | 0.0947 | 0.0920 | 0.0826 |
|  | allele spectrum | 0.0977 | 0.0961 | 0.0670 |

The simulated values are means over 12 populations, of the genetic
variance averaged over the preceding 20 generations; in parentheses, the
number still alive. The simulated variance falls by a half to two thirds
within 1000 generations of the move; the moments with drift lose about
15%, and the allele-frequency spectrum (below) about a third at
$R = 1.5$ and four fifths at a fixed size.

With drift the haplotype moments predict deaths at 0.03 with every
demography, at 0.02 under density regulation and at 0.015 with $R = 2$
and 1.5, but late, more so the slower the rate and the higher the growth
rate: at a fixed size 1226 generations at 0.03 against 830 simulated,
with $R = 5$ 1565 at 0.02 against 913, with $R = 1.5$ 249 at 0.03
against 240 (the multilocus Gaussian model, 1348, 1840 and 258).
Starting the recursion with drift from the simulated variance at the
move is a little better (1171, 1473 and 243 generations), since that
variance is a little lower than the theory’s, but it is still late, and
it too predicts survival at 0.02 at a fixed size and at 0.015 with
$R = 5$, and 91% survival at 0.01 with $R = 1.5$, where the simulated
populations died. At the fast rates, where the outcome is decided within
a few hundred generations by the lag, the variance has little time to
change and the prediction with drift holds.

## The genetic variance under the move: an allele-frequency spectrum

What the haplotype moments miss is how the variance itself changes once
the optimum moves. Here a mutation’s effect is small against the width
of selection ($a^2/2V_s \approx 10^{-4}$), so before the move the
variance is nearly neutral, about $2N_eV_m$, held by alleles drifting at
every frequency. Behind a moving optimum each allele of effect $a$ is
under directional selection of coefficient $a\lambda/S$ (Kopp and
Hermisson 2009), and with $4N_e a\lambda/S$ of 20 or more the alleles
that carry the variance are swept to fixation or purged in a few hundred
generations, not lost by drift over $2N_e$. The variance that sweeps
keep up is again about $2N_eV_m$ (Hill 1982), but $N_e$ is now the
number of survivors, which falls as the lag grows; and with QTSim’s
single crossover per gamete the selected loci are linked, which lowers
$N_e$ further (Robertson 1961; Barton 1995). A falling variance raises
the lag, which lowers $N_e$, which lowers the variance: the collapse in
the table above.

`run_moments(p; loci = :spectrum)` follows the expected spectrum of
segregating mutations by effect and frequency (Sawyer and Hartl’s
Poisson random field) through the same life cycle: each allele’s
frequency moves by
$E[\Delta p] = pq\,[a\lambda/S - (1-\lambda^2/S)(a^2+2c)(1-2p)/2S]$
(Hayward and Sella 2022, with the rare-alleles closure’s Gaussian term
$2c$), drifts among the expected parents with
$N/N_e = 1 + b^2V_G\sum_c \omega_c/2(\rho_c+\delta)^2$ for linked
selection of gradient $b = \lambda/S$ over the crossover’s pairs of
loci, and new mutations enter at frequency $1/2N$; nothing is fitted to
the simulations (src/spectrum.jl). Before the move it holds 0.098, 6–9%
more than the simulations; after it, its variance falls with the
simulated one (at a fixed size and 0.02, 0.076 and 0.019 at 500 and 1000
generations, against 0.071 and 0.030), and its times to extinction, with
demographic noise, follow the simulations at every slow rate: at a fixed
size 1424 at 0.02 (simulated 1492) and 820 at 0.03 (830), with $R = 5$
1501 at 0.015 (1498) and 919 at 0.02 (913), with $R = 2$ 971 at 0.015
(876), and with $R = 1.5$ 1508 at 0.01 (1264) and 697 at 0.015 (633). It
classifies survival right in every cell where nearly all or nearly none
of the 100 populations survived, and it is late by at most a fifth, at
the lowest growth rates. As a deterministic trajectory it cannot give
the 56 of 100 survivors with $R = 2$ at 0.01 (it predicts survival).
`validate/vg_move.jl` compares it with the kernel over these and other
regimes and rates: it also predicts the rise of the variance under a
slow move when rare alleles of large effect sweep (the house of cards),
but over-predicts that rise at intermediate rates, and it misses a
collapse of the variance in the Gaussian regime (many mutations per
locus), which neither model captures.

## Summary

QTSim’s fixed population size is not neutral for the paper’s question. A
population that is refilled every generation pays nothing for being
maladapted until it dies, so it sustains faster change, and lasts longer
once it cannot, than a population whose size follows its fitness. How
much faster depends on how fast the population could regrow: with a few
offspring per survivor the maximum sustainable rate is about half the
rate at a fixed size. The paper’s estimate of about 3% of a phenotypic
standard deviation per generation is therefore an upper bound that holds
for populations able to make good their losses.

The moments lowering with drift (`run_moments(p; erosion = true)`, by
default the rare-alleles closure of the multilocus Gaussian model in a
population of the expected size) predicts the time to extinction at fast
rates, and the genetic variance before the move to within about 4% (the
multilocus Gaussian model, 12%); without drift an infinite population
would hold several times that variance. At slow rates its error is
genetic, not demographic: adding the chance in survival and reproduction
along its trajectory (`extinction_distribution`) leaves the spread among
populations unexplained, and its variance does not collapse after the
move as the simulated variance does, so its populations live too long.
The allele-frequency spectrum (`loci = :spectrum`), in which sweeps turn
the variance over in a few hundred generations while the survivors, and
with them $N_e$, fall and linked selection lowers $N_e$ further,
reproduces that collapse and predicts the time to extinction at slow
rates too, within a fifth of the simulations and mostly much closer, for
every demography.

The density-regulated model is QTLSim’s, not QTSim’s, so QTSim cannot
check it, but SLiM can: the model `slim_script` generates from the same
life cycle agrees with the kernel
(`validate/slim/compare_demography.jl`). At 0.01 per generation with
$R = 1.5$, all of 40 populations died in each backend, on average 1341
and 1326 generations after the move, and at 0.02 with $R = 2$, after 583
and 562.

```@raw html
<div id="refs" class="references csl-bib-body hanging-indent">
```

```@raw html
<div id="ref-BurgerLynch1995" class="csl-entry">
```

Bürger, Reinhard, and Michael Lynch. 1995. “Evolution and Extinction in
a Changing Environment: A Quantitative-Genetic Analysis.” *Evolution* 49
(1): 151–63. <https://doi.org/10.1111/j.1558-5646.1995.tb05967.x>.

```@raw html
</div>
```

```@raw html
<div id="ref-GomulkiewiczHolt1995" class="csl-entry">
```

Gomulkiewicz, Richard, and Robert D. Holt. 1995. “When Does Evolution by
Natural Selection Prevent Extinction?” *Evolution* 49 (1): 201–7.
<https://doi.org/10.1111/j.1558-5646.1995.tb05971.x>.

```@raw html
</div>
```

```@raw html
<div id="ref-Lande1976" class="csl-entry">
```

Lande, Russell. 1976. “Natural Selection and Random Genetic Drift in
Phenotypic Evolution.” *Evolution* 30 (2): 314–34.
<https://doi.org/10.1111/j.1558-5646.1976.tb00911.x>.

```@raw html
</div>
```

```@raw html
<div id="ref-Pagel2025" class="csl-entry">
```

Pagel, Mark, Jacob D. Gardner, and Andrew Meade. 2025.
“Quantitative-Genetic Analysis of Directional Adaptation Suggests Low
Maximum Sustainable Rates of Change in Agreement with Data from Field
Populations.” *Scientific Reports* 15.
<https://doi.org/10.1038/s41598-025-24445-2>.

```@raw html
</div>
```

```@raw html
</div>
```
