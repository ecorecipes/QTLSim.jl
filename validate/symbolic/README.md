# Symbolic checks of the theory

The scripts here check with [Symbolics.jl](https://github.com/JuliaSymbolics/Symbolics.jl)
the algebra behind the package's theory and the closures of the moments lowering, and
evaluate each identity at random parameter values against the package's own functions,
so that the code and the maths stay in step. Lean (`../../../lean/CategoricalQuantGen/`)
proves the theorems; these scripts check the algebra the code uses. Where a documented
identity holds only to some order, the check says so and checks it to that order.

```sh
julia --project=validate/symbolic -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=validate/symbolic validate/symbolic/check_all.jl      # all of them, about 1 min
julia --project=validate/symbolic validate/symbolic/check_spectrum.jl # or one topic
```

Each script writes its `.log` and exits 1 if any check fails; `check_all.jl` runs them in
one process (Symbolics loads once) and exits 1 if any fails. CI runs it in the `symbolic`
job. `common.jl` holds the shared helpers.

- `check_closures.jl` (73 checks) — the closure with locally favoured alleles
  (`loci = :rare_local`, src/local_alleles.jl): a mutant's marginal fitness in a lagging
  deme, the second-order growth rate of a rare lineage under selection and migration, the
  closed form of `W = Π(I − P)^#P` for two demes, the gain's invariance under a common
  shift of the lags, the island form, and the reductions to the current closure; the
  rare-alleles per-gene fixed point and Hermisson and Wagner's equation A4, the
  multivariate closure's exactness at the house of cards, the two-trait house-of-cards
  weights and the multilocus Gaussian fixed point; spot checks of `house_of_gauss_vg`,
  `gaussian_vg_loci`, `rare_alleles_rate`, `rare_hc_matrix`, `rare_hc_rates`,
  `local_weights`, `local_gain`, `local_sinv`, `hap_select`.
- `check_spectrum.jl` (79 checks) — the spectrum model (`loci = :spectrum`, src/spectrum.jl):
  `E[Δp]` is Wright's formula on `ln W̄ = −λ²/(2S) − ln S/2` exactly, and the exact change
  under viability selection on a diploid locus in a Gaussian background to second order in
  the effect, at any lag (Hayward and Sella eq. 7); Kopp and Hermisson's `s(α)` up to
  `a²λ²/(2S²)`; the `2c` term gives the rare-alleles closure's `c²/S` (and the `a²` term
  `α²c/(2S)` at the house of cards); the neutral random field gives `(2N − 1)V_m ≈ 2NV_m`
  (Wright–Fisher and diffusion), `(2N − 1/(2N))V_m` with the implicit Euler step; the
  symmetric-spectrum identity `Σ2aE[Δp] = V_Gλ/S`; the sweep identity
  (`2aλ/S · 2aS/λ = 4a²`, so `2N_eV_m`); Barton's linked-selection factor; spot checks of
  `spectrum_seff`, `spectrum_select`, `spectrum_vg`, `spectrum_linked` (also against the sum
  over the pairs themselves), `spectrum_mutate!`, the Gauss–Hermite effects and
  `spectrum_equilibrium` (neutral: to 2e-5; selected: close to `house_of_gauss_vg`, an
  approximation).
- `check_traits.jl` (52) — several traits (src/traits_theory.jl,
  src/rare_alleles_traits.jl): `gaussian_G` (the substitution `G = A^½XA^½`, the root on
  each eigenvalue and on shared axes; numerically for general `M`, `A`, against
  `gaussian_G_iterate`, and `gaussian_G_loci = gaussian_G(2L·M, A)`); `steady_lag_vector`;
  `red_noise_lag_cov` (the lag–optimum recursion, the one-trait Lyapunov solution, which is
  `red_noise_lag_var`, and `X = FXFᵀ + Q` for two traits); `periodic_response` and
  `periodic_lag_cov` (the transfer function, the lag amplitude, simulations of the
  recursion); the deflection inequality (symbolic 2 × 2, 300 random examples); the
  rare-alleles Riccati equation at `house_of_gauss_G`, its stabilising root, its one-trait
  reduction to `house_of_gauss_vg`, and its limits (`house_of_cards_G` for rare mutations
  when `α² ≪ A`; the weak-mutation Gaussian `G A⁻¹ G = 2L·M` for many small ones).
- `check_fst.jl` (49) — neutral differentiation (src/theory.jl, src/migration.jl): the
  fixed point of the island model's three-variable coalescence recursion, `V_W = 2NkV_m`,
  `σ²_B = 2kV_mλ/(1 − λ)`, `Q_ST = λ/(λ + 2N(1 − λ))` (both conventions), Wright's and
  Takahata's forms; under the kernel's exchanges `V_W = 2NV_m(kN − 1)/(N − 1)` to leading
  order in `m` (relative error `O(m/N)`); Slatkin's stepping stone; spot checks of
  `qst_island`, `island_variances`, `deme_coalescence`, `neutral_deme_variances`,
  `exchange_origins` and `backward_migration`.
- `check_demography.jl` (14 checks) — the Beverton–Holt fixed points `K(RW̄ − 1)/((R − 1)W̄)`
  (adults) and `K(RW̄ − 1)/(R − 1)` (survivors) and their stability, against
  `expected_offspring`; the thinned Poisson pgf of the Galton–Watson process, against
  `rescue_probability` and `extinction_distribution(:branching)`.
- `check_init.jl` (40) — the initialisation from theory (src/init.jl): the density sampled,
  `e^{−γx(1−x)}∫ₓ¹e^{γy(1−y)}dy/(x(1−x))`, is stationary for the code's selection and drift
  (constant flux `1/(4n)`, equal to the mutations' input times their fixation probability
  to first order in `1/(2N)`); its variance `4nLμE[a²J(γ)]` with `J = ∫₀¹e^{−γx(1−x)}dx`,
  the series of `J`, the neutral limit exactly and the house-of-cards and Gaussian limits
  to leading order in `1/γ`, Hermisson and Wagner's A4 as the same equation with
  `J → 1/(1 + γ/2)`; the sampler's counts (`θ/k`, `Beta(k, m − k + 1)`) and the exact
  expected sample variance `2a²x(1−x)`; the stationary variance of the mean genotype;
  `sojourn_mass`, `sojourn_ratio` (at most 1) and `stationary_spectrum` against brute-force
  quadrature and `spectrum_vg`, and the sampler's Monte Carlo means. It found that
  `spectrum_equilibrium`'s default 20 effect classes put its `V_G` 16% above the diffusion's
  in a house-of-cards cell (1.2% with 80 classes).
- `check_plasticity.jl` (58) — phenotypic plasticity (src/plasticity.jl and the plasticity
  keywords of src/theory.jl): the steady lag `(1 − b/B) k/β` for every delay of the cue and
  the exact reductions at `b = 0`; the sustainable and critical rates (`W̄ = W_min` at the
  steady lag, the factor `1/|1 − b/B|`, the cost in `ln B₀`); the lag behind red noise as
  `L′ = aL + θ′ − θ`, its autocovariance and the variance of `L_t − φL_{t−τ}`, and the cycle's
  factor `1 + φ² − 2φ cos ντ`; a heritable reaction norm: `G_s = (I + GQ)⁻¹G = G − GKG`
  (exactly, in rational arithmetic, with a cost), the Sherman–Morrison form without one, the
  equilibria in a constant environment, the quasi-steady lag and `ε·Δb̄ → (1 − b̄/B)k`, the
  mean fitness with the cost by quadrature; spot checks of `steady_lag`, `critical_rate`,
  `sustainable_rate`, `red_noise_lag_var`, `red_noise_lag_autocov`, `expected_lag2`,
  `lag_load`, `reaction_norm_response` and `reaction_norm_lag`.
- `check_xu_shen.jl` (77 checks) — the algebra of Xu and Shen (2026, bioRxiv preprint,
  doi:10.64898/2026.08.05.743160), Supplement S1–S2, as used by src/xu_shen.jl: the
  equilibrium (S2, S4; eqs. 7, 8), S5–S6, the Jacobian S8, the determinant S10–S15, the
  third Routh–Hurwitz condition S16–S21 and a decomposition of `a₁a₂ − a₃` into positive
  terms, the two scaling invariances; spot checks of `xu_shen_critical_rate`,
  `xu_shen_equilibria`, `xu_shen_jacobian`, `xu_shen_stability`. Where a printed equation
  differs from the derivation the log records a note, with whether a result is affected.
- `check_effective_size.jl` (29 checks) — the effective size of QTSim's life cycle (N adults, n breeders, N
  offspring with two distinct parents; validate/effective_size.md): the two-moment recursion of
  gene copies in different adults and in one adult, its mutation–drift balance E[V_G] = 2nV_m,
  coalescence times 2n + 1 and 2n + 2, the decay rate 1/(2n + 1), the variance size, the
  offspring-number formulas over all adults and over the breeders (both n), and what
  `effective_size(…; scheme = :falconer)` computes instead, 2Nn²/(N(n − 1) + n²) (the default
  scheme returns n); haploid clones and fecundity selection;
  spot checks of `effective_size` (both schemes) and of the moments lowering's own drift
  (`hap_reproduce`, whose neutral fixed point is 2nV_m).
- `check_blocks.jl` (79 checks) — linkage-block recombination and multi-locus variance identities.
- `check_critical.jl` (62 checks) — critical environmental rate and extinction-threshold identities.
- `check_linked_decay.jl` (76 checks) — linked-selection variance decay recursions.
- `check_linked_dir.jl` (50 checks) — directional selection under physical linkage.
- `check_linked_ld.jl` (39 checks) — linkage disequilibrium covariance identities.
- `check_linked_source.jl` (51 checks) — linked-selection source-term identities.

Square roots are handled by reducing a polynomial in `r = √D` modulo `r² = D`. Large
rational identities are checked by substituting a closed form into the equations it
solves, not by solving them symbolically (Symbolics' simplifier is slow on those).
Symbolics is a dependency of this environment only, not of QTLSim.
