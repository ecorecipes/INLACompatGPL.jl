# ExactNumerics without GPL-derived code: the MIT replacements and what they change

ExactNumerics, the default numerics, uses some GPL-derived and Numerical
Recipes code today (INVENTORY.md, "The conflict with ExactNumerics stays
identical"). The lead's decisions (PLAN.md, decisions 1 and 5)
replace it with MIT implementations written from the primary sources, a
one-time change documented here with a before/after snapshot. The
replacements are written and tested; phase 1a switched ExactNumerics to most
of them ("Phase 1a: the switch", below), the rest follow with their files'
owners.

| replacement (new file) | replaces (ExactNumerics' uses) | written from |
|---|---|---|
| `lapack_symmetric_eigen` (`numerics/lapack_eigen.jl`) | `symmetric_eigen`, the port of GSL's `gsl_eigen_symmv` (`ThetaMode`'s θ design and Σ, `spd_matrix`) | LAPACK through `LinearAlgebra.eigen(Symmetric(A))`; eigenvalues ascending, each eigenvector's largest entry positive |
| `NaturalInterpolant`, `SteffenInterpolant` (`marginals/interpolants.jl`) | the ports of GSL's `cspline` and `steffen` behind `GMRFLibSpline` (θ marginals, density corrections, prior and link tables, `scopy`) | Burden & Faires §3.5 (natural spline); Steffen (1990), eqs. 2–6 and 11, end slopes of §2.2 |
| `gauss_hermite_rule`, `golub_welsch_hermite` (`numerics/gauss_hermite.jl`, `gauss_hermite_tables.jl`) | `gmrflib_ghq`, the port of R-INLA's `ghq.c` (Numerical Recipes' `gauher`) | INLACompat: R-INLA's nodes and weights for 15, 19, 31, 51 and 101 points, stored as numbers; otherwise, and for ExactNumerics, Golub & Welsch (1969) nodes with two Newton steps and Christoffel weights (Gautschi 2004) |
| `brent_fmin` (`numerics/brent.jl`) | `brent_minimize`, the port of R's `Brent_fmin` (bru's line search; `hpd_interval`; tabulated modes) | netlib's `fmin.f` (Brent 1973; public domain) |
| `incomplete_beta_fraction` (`numerics/incomplete_beta_fraction.jl`) | `beta_continued_fraction`, Numerical Recipes' `betacf` (`log_incomplete_beta`: censored beta, censored counts, beta quantiles) | Abramowitz & Stegun 26.5.8 with the modified Lentz algorithm (Lentz 1976; Thompson & Barnett 1986) |
| `bru_exact_line_search` (`bru/exact_line_search.jl`) | the generic `bru_line_search`, a translation of inlabru's R code (every non-linear `bru` fit) | inlabru's method as its vignette describes it: minimise ‖η̃(u₀ + α(u₁ − u₀)) − η̄(u₁)‖²_V over α by Brent, after expanding or contracting from α = 1 |

`test/numerics/test_mit_replacements.jl` (177 tests) checks each against its
definition and against the code it replaces. A seventh, `pacf_to_ar`
(`latent/durbin_levinson.jl`, the Durbin–Levinson recursion from Barndorff-Nielsen
& Schou 1973 and Monahan 1984), replaces `ar_coefficients` and
`inla_pacf2phi`, whose code follows R's `arima.c` through R-INLA's `ar.c`; it
agrees with both bit for bit (with fused updates for INLACompat), so it
changes nothing.

## The functions

`measure/exact_numerics_change.jl functions`:

| comparison | largest difference |
|---|---|
| eigenvalues, LAPACK vs the GSL port (800 random SPD matrices, n ≤ 8) | 4.0e-13 relative |
| natural cubic spline vs GSL's (200 random data sets, 97 points each) | 1.2e-14 of max \|y\| |
| Steffen interpolant vs GSL's (the same, monotone data) | 2.4e-16 of max \|y\| |
| Gauss–Hermite, Golub–Welsch vs `gmrflib_ghq` as ExactNumerics computes it, n = 15, 19, 51, 64 | nodes 1.8e-15, weights 2.4e-13 relative |
| Gauss–Hermite tables vs `gmrflib_ghq(n; compiled = true)` (INLACompat), all five sizes | identical |
| Brent, `fmin.f` vs R's `Brent_fmin`, 500 random functions, tol ε^¼ | 1.3e-8 in x |
| incomplete beta's continued fraction vs `betacf`, 20,000 random (a, b, x) | 4.3e-14 relative |

Two details matter. The eigenvectors' signs and order are LAPACK's
convention, not GSL's (which has none: they come out of its QR sweeps). And
Golub and Welsch's own weights, the squared first components of the
eigenvectors, lose their relative accuracy where they are tiny: LAPACK's
MRRR solver sets negligible components to zero, so two of the 64-point
weights came out as 0 instead of 1e-43. The Christoffel weights
`1/Σₖ pₖ(xᵢ)²` keep it (2.4e-13 relative for n = 64, 7e-13 for n = 150).
The fix of R-INLA bug 081 ([`fix/081-ghq-numerical-recipes`](https://github.com/ecorecipes/r-inla/tree/fix/081-ghq-numerical-recipes))
proposes the same routine to R-INLA.

## The fits

`measure/exact_numerics_change.jl run` fits 28 models under
ExactNumerics, once as they are (`before`), once with each replacement
patched in alone and once with all six (`all`), each run in a fresh
process; `compare` reports the largest changes. The models: the six
end-to-end goldens of `test/frontend/test_inla.jl` (`poisson_iid_rw1` with
DIC, WAIC and CPO), seven family goldens (`t`, `beta`, `nbinomial`,
`weibullsurv`, `beta_censor`, `sn`, `cenpoisson`), the vignettes' models
(01 seeds with both priors, 02 Tokyo RW2/RW1 and drivers RW2/AR1, 04 kidney
Weibull and Cox, 08 epil with CPO), five inlabru models (`bru_nonlinear`,
`bru_nonlinear_m3`, `bru_marginal`, `bru_logsumexp`, `examples/nonlinear_bru.jl`)
and one with six hyperparameters and the CCD design
(`simulated_six_theta`). Changes of the mean, quantiles and modes are in
posterior sds, of the sd relative; θ̂ in posterior sds of θ; mlik, DIC and
WAIC absolute; CPO relative.

**Each replacement alone** (largest change over the models; the model in
parentheses):

| replacement | exercised by | latent mean, quantiles | latent sd | θ summaries | mlik | DIC, WAIC, CPO |
|---|---|---|---|---|---|---|
| eigen, ≤ 4 hyperparameters | 26 of 27 | 3.0e-9 (latent_rw_scaled) | 1.6e-9 | 1.4e-11 | 3.7e-9 | 8.3e-9 |
| eigen, 6 hyperparameters, CCD | simulated_six_theta | **8.5e-4** | **2.7e-4** | 1.4e-13 | **9.3e-6** | — |
| splines | 27 of 28 | 0 | 0 | 2.4e-13 (vignette_seeds_pc) | 0 | CPO 2.9e-13 |
| Gauss–Hermite | 28 of 28 | 3.7e-11 (vignette_tokyo_rw2) | 7.5e-12 | 1.4e-13 | 0 | 1.5e-11 |
| Brent | 5 (bru) | 5.5e-10 (bru_marginal) | 1.7e-10 | 6.0e-12 | 5.3e-10 | — |
| incomplete beta | 1 (family_beta_censor) | 8.8e-14 | 6.4e-16 | 9.7e-14 | 1.1e-14 | — |
| bru line search | 5 (bru) | **1.9e-3** (bru_marginal); 7.6e-8 elsewhere | 6.2e-4 | 2.1e-5 | 1.9e-3 | — |

Modes (latent and θ) move by up to 6e-8 sds with any replacement: they are
found by a numerical optimiser, which locates them only to about √ε of
their scale, so any change in the last bits of a density moves them by that
much. They are left out of the columns above.

**All six together:**

| model | calls | latent mean, quantiles | latent mode | latent sd | θ mean, quantiles | θ mode | θ sd | θ̂ | mlik | DIC, WAIC | CPO | bru runs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| frontend | eigen, ghq, splines | 7.2e-14 | 3.0e-08 | 1.8e-14 | 9.2e-14 | 6.4e-09 | 8.5e-16 | 1.4e-15 | 0 | 0 |  |  |
| poisson_iid_rw1 | eigen, ghq, splines | 1.1e-09 | 2.5e-08 | 2.9e-10 | 8.5e-14 | 3.4e-15 | 4.3e-16 | 0 | 8.8e-10 | 3.4e-09 | 2.8e-09 |  |
| gaussian_regression | eigen, ghq, splines | 1.3e-14 | 0 | 2.3e-16 | 9.6e-15 | 0 | 1.4e-16 | 0 | 0 | 0 |  |  |
| latent_rw2_irregular | eigen, ghq, splines | 5.6e-11 | 1.2e-08 | 1.3e-10 | 8.8e-14 | 9.4e-09 | 1.5e-16 | 0 | 0 | 0 |  |  |
| latent_rw_scaled | eigen, ghq, splines | 3.0e-09 | 3.7e-08 | 1.6e-09 | 1.4e-11 | 4.4e-09 | 1.6e-12 | 0 | 1.5e-12 | 0 |  |  |
| latent_ar1 | eigen, ghq, splines | 3.8e-12 | 2.1e-08 | 1.1e-14 | 1.5e-13 | 4.9e-09 | 2.6e-16 | 0 | 0 | 0 |  |  |
| family_t | eigen, ghq, splines | 6.8e-11 | 2.7e-08 | 3.7e-11 | 6.6e-14 | 6.3e-09 | 6.7e-16 | 0 | 5.5e-11 | 0 |  |  |
| family_beta | eigen, ghq, splines | 8.5e-12 | 3.8e-08 | 2.1e-12 | 6.4e-15 | 3.7e-09 | 2.3e-16 | 0 | 5.0e-12 | 0 |  |  |
| family_nbinomial | eigen, ghq, splines | 2.3e-10 | 3.0e-08 | 7.1e-11 | 7.0e-14 | 8.6e-10 | 3.7e-16 | 0 | 2.6e-11 | 0 |  |  |
| family_weibullsurv | eigen, ghq, splines | 6.1e-14 | 2.6e-08 | 3.1e-16 | 8.2e-15 | 6.0e-11 | 1.4e-16 | 0 | 0 | 0 |  |  |
| family_beta_censor | betacf, eigen, ghq, splines | 8.8e-14 | 5.3e-08 | 8.5e-16 | 6.3e-14 | 6.3e-09 | 2.7e-15 | 1.2e-15 | 1.1e-14 | 0 |  |  |
| family_sn | eigen, ghq, splines | 1.1e-11 | 3.1e-08 | 3.6e-12 | 2.9e-12 | 7.8e-09 | 6.5e-14 | 0 | 9.3e-12 | 0 |  |  |
| family_cenpoisson | eigen, ghq, splines | 2.1e-13 | 2.6e-08 | 4.4e-16 | 0 | 2.0e-09 | 1.8e-16 | 0 | 0 | 0 |  |  |
| vignette_seeds | eigen, ghq, splines | 1.0e-13 | 3.3e-08 | 3.9e-16 | 0 | 0 | 0 | 0 | 0 | 5.7e-14 |  |  |
| vignette_seeds_pc | eigen, ghq, splines | 3.8e-14 | 3.4e-08 | 2.5e-16 | 2.4e-13 | 2.1e-09 | 5.8e-14 | 0 | 0 | 4.3e-14 |  |  |
| vignette_tokyo_rw2 | eigen, ghq, splines | 3.7e-11 | 5.8e-08 | 7.5e-12 | 2.2e-14 | 0 | 1.0e-15 | 0 | 0 | 0 |  |  |
| vignette_tokyo_rw1 | eigen, ghq, splines | 6.0e-14 | 4.4e-08 | 1.0e-15 | 1.8e-15 | 0 | 2.9e-16 | 0 | 0 | 0 |  |  |
| vignette_drivers_rw2 | eigen, ghq, splines | 7.3e-12 | 5.5e-08 | 1.1e-13 | 3.6e-14 | 8.9e-09 | 1.6e-16 | 0 | 0 | 1.2e-11 |  |  |
| vignette_drivers_ar1 | eigen, ghq, splines | 6.7e-10 | 4.8e-08 | 1.9e-10 | 3.1e-13 | 8.2e-09 | 1.3e-14 | 0 | 2.5e-12 | 8.3e-09 |  |  |
| vignette_kidney_weibull | eigen, ghq, splines | 3.4e-10 | 3.7e-08 | 1.0e-10 | 9.4e-15 | 4.0e-17 | 1.6e-16 | 0 | 3.7e-09 | 9.4e-10 |  |  |
| vignette_kidney_coxph | eigen, ghq, splines | 2.7e-13 | 4.2e-08 | 2.3e-15 | 7.0e-15 | 1.2e-08 | 4.4e-16 | 0 | 0 | 1.1e-13 |  |  |
| vignette_epil | eigen, ghq, splines | 6.4e-13 | 5.6e-08 | 1.1e-14 | 3.7e-15 | 8.7e-09 | 2.3e-16 | 0 | 0 | 6.8e-13 | 6.3e-13 |  |
| bru_nonlinear | eigen, ghq, linesearch, splines | 5.9e-09 | 3.0e-08 | 3.0e-09 | 9.4e-11 | 3.3e-09 | 2.4e-11 | 0 | 3.4e-09 | 0 |  | 4 → 4 |
| bru_nonlinear_m3 | eigen, ghq, linesearch, splines | 7.2e-09 | 3.5e-08 | 3.6e-09 | 3.6e-12 | 4.9e-09 | 1.4e-12 | 0 | 3.6e-09 | 0 |  | 4 → 4 |
| bru_marginal | eigen, ghq, linesearch, splines | 1.9e-03 | 7.5e-04 | 6.2e-04 | 2.1e-05 | 1.3e-05 | 2.9e-06 | 2.6e-05 | 1.9e-03 | 0 |  | 7 → 7 |
| bru_logsumexp | ghq, linesearch | 7.6e-08 | 1.3e-08 | 3.0e-08 | 0 | 0 | 0 | 0 | 6.4e-09 | 0 |  | 4 → 4 |
| example_nonlinear_bru | eigen, ghq, linesearch, splines | 5.8e-09 | 3.1e-08 | 2.9e-09 | 1.6e-11 | 6.3e-09 | 4.3e-12 | 0 | 2.9e-09 | 0 |  | 4 → 4 |
| simulated_six_theta | eigen, ghq, splines | 8.5e-04 | 2.9e-04 | 2.7e-04 | 1.4e-13 | 2.0e-08 | 8.9e-15 | 0 | 9.3e-06 | 0 |  |  |

(`calls`: the replacements the fit called; with all six, bru's line search
calls `brent_fmin` directly, so `brent_minimize` is no longer called. No
fit changed its number of INLA runs.)

## Reading the results

* **Last bits, for nearly everything.** With up to four hyperparameters,
  outside inlabru, every summary moves by less than 3e-9 posterior sds,
  marginal likelihoods by less than 4e-9 and the criteria by less than
  1e-8.
* **The θ design with five or more hyperparameters.** R-INLA's CCD design
  uses a resolution-V half (or smaller) fraction of the factorial for
  m ≥ 5. Flipping or reordering eigenvectors maps it onto another fraction,
  so the integration points change, and with them the results, at the
  level of the integration error: 8.5e-4 sds and 9.3e-6 in the log marginal
  likelihood for `simulated_six_theta`. The full factorials (m ≤ 4) and the
  grid design are symmetric, so their changes stay in the last bits. Only
  GSL's own QR sweeps would reproduce its orientation; the replacement's
  convention (ascending eigenvalues, largest entry positive) is
  deterministic.
* **inlabru's line search.** The new search takes other steps towards the
  same fixed point (e.g. 0.97075 instead of 0.97059 in `bru_nonlinear`'s
  first iteration), and the iteration stops at a different point within
  its tolerance (0.1 posterior sds by default): up to 1.9e-3 sds in
  `bru_marginal`, 1e-7 in the other four.
* **Rarely or not exercised.** Brent (`brent_minimize`) is called under
  ExactNumerics only by bru's line search and by `hpd_interval`/tabulated modes,
  which these fits' summaries do not use; the incomplete beta's fraction
  only by the censored beta here (the family goldens with censored counts
  take other paths). Splines change only θ summaries, in the last bits:
  most evaluations are at the knots, where both splines return the data.
* **Platform dependence.** The GSL port of the eigensolver gave the same
  bits everywhere; LAPACK's results depend on the BLAS/LAPACK build (as
  ExactNumerics' sparse Cholesky and dense algebra already do).

Not covered by the lead's list, and still needed for an MIT-only
ExactNumerics (PLAN.md, phase 1e): `gsl_normal_quantile` (AS 241 in GSL's
arrangement; only `std_quantile` of a Gaussian density) and
`largest_indices` (GSL's `gsl_sort_largest_index`; GCPO; same
specification, identical results).

## Decisions on these results (2026-11-29)

* **The θ design with five or more hyperparameters: accepted, made
  deterministic.** ExactNumerics takes LAPACK's eigendecomposition with a
  fixed convention: eigenvalues in increasing order, and each eigenvector's
  largest-magnitude component positive, the first such component on ties
  (`lapack_symmetric_eigen`). The design then no longer depends on which
  LAPACK or eigensolver computes it, but for eigenvectors of (nearly)
  repeated eigenvalues, which no convention can fix, and components whose
  magnitudes tie to the last bit.
* **The bru line search: the result no longer depends on the path.** Under
  ExactNumerics the iteration goes on to its fixed point: until the INLA
  modes and the linearisation point move by less than `fixed_point_tol`
  posterior sds (default 1e-8; `bru(...; fixed_point_tol)`, `nothing` for
  inlabru's criterion), with `max_iter` 100. inlabru's criterion (modes
  within `rel_tol` = 0.1 sds and an inactive line search) stays
  INLACompat's. The old line search (the translation of inlabru's) and the
  new one now reach the same fixed point:

  | model | runs, old → new search | latent mean, quantiles | latent sd | θ summaries | θ̂ | mlik |
  |---|---|---|---|---|---|---|
  | bru_nonlinear | 6 → 6 | 1.7e-10 | 1.1e-10 | 3.1e-11 | 0 | 3.0e-11 |
  | bru_nonlinear_m3 | 6 → 6 | 3.7e-12 | 8.7e-13 | 2.2e-12 | 0 | 9.1e-13 |
  | bru_marginal | 36 → 34 | 8.3e-7 | 3.5e-7 | 1.6e-8 | 7.0e-6 | 8.8e-7 |
  | bru_logsumexp | 10 → 10 | 4.2e-14 | 1.5e-14 | 0 | 0 | 7.1e-15 |
  | example_nonlinear_bru | 6 → 6 | 2.0e-10 | 7.5e-11 | 4.6e-12 | 0 | 5.7e-12 |

  What remains in `bru_marginal` is the final run's θ optimisation, which
  starts from θ̂s 1e-6 apart and stops within its own tolerance.
* **AS 241 and the k largest values**, the last two pieces: `normal_quantile`
  (`numerics/normal_quantile.jl`, Wichura 1988) agrees with the port of
  GSL's quantile it replaces on 300,005 of 300,005 arguments, and
  `top_indices` (`numerics/selection.jl`) with GCPO's `largest_indices` on
  20,000 random cases with ties.

## Phase 1a: the switch

ExactNumerics now takes LAPACK's eigendecomposition (with the convention
above), Golub–Welsch Gauss–Hermite rules (`gmrflib_ghq` keeps no Numerical
Recipes code: INLACompat's sizes are R-INLA's values stored as numbers),
Wichura's AS 241 (the GSL port is deleted), the textbook Durbin–Levinson
recursion (`pacf_to_ar`, also for INLACompat: bit for bit both), netlib's
Brent in `hpd_interval`, and for bru the new line search and the fixed-point
criterion. Still to switch, in files other agents are editing: the splines
(their numerics must reach `spline_density`, whose callers are in
`src/inference`), the incomplete beta's continued fraction
(`likelihoods/special_functions.jl`) and `top_indices` (`criteria/gcpo.jl`);
the measurements above show these change results in the last bits at most.

The snapshot of the switch, main at a5fe76a merged (2e55f9f) against phase
1a, in the units of "The fits":

| model | latent mean, quantiles | latent mode | latent sd | θ mean, quantiles | θ mode | θ sd | θ̂ | mlik | DIC, WAIC | CPO | bru runs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| frontend | 7.2e-14 | 3.0e-08 | 1.8e-14 | 9.2e-14 | 2.9e-09 | 8.5e-16 | 1.4e-15 | 0 | 0 |  |  |
| poisson_iid_rw1 | 1.1e-09 | 2.5e-08 | 2.9e-10 | 8.5e-14 | 3.4e-15 | 4.3e-16 | 0 | 8.8e-10 | 3.4e-09 | 2.8e-09 |  |
| gaussian_regression | 1.3e-14 | 0 | 2.3e-16 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| latent_rw2_irregular | 5.6e-11 | 1.2e-08 | 1.3e-10 | 8.8e-14 | 9.4e-09 | 1.5e-16 | 0 | 0 | 0 |  |  |
| latent_rw_scaled | 3.0e-09 | 3.7e-08 | 1.6e-09 | 1.4e-11 | 2.8e-09 | 1.6e-12 | 0 | 1.5e-12 | 0 |  |  |
| latent_ar1 | 3.8e-12 | 2.1e-08 | 1.1e-14 | 1.5e-13 | 4.9e-09 | 2.6e-16 | 0 | 0 | 0 |  |  |
| family_t | 6.8e-11 | 2.7e-08 | 3.7e-11 | 6.6e-14 | 6.3e-09 | 6.7e-16 | 0 | 5.5e-11 | 0 |  |  |
| family_beta | 8.5e-12 | 3.8e-08 | 2.1e-12 | 6.4e-15 | 3.7e-09 | 2.3e-16 | 0 | 5.0e-12 | 0 |  |  |
| family_nbinomial | 2.3e-10 | 3.0e-08 | 7.1e-11 | 7.0e-14 | 8.6e-10 | 3.7e-16 | 0 | 2.6e-11 | 0 |  |  |
| family_weibullsurv | 6.1e-14 | 2.6e-08 | 3.1e-16 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_beta_censor | 8.8e-14 | 7.2e-08 | 4.2e-16 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_sn | 1.1e-11 | 3.1e-08 | 3.6e-12 | 2.9e-12 | 7.8e-09 | 6.5e-14 | 0 | 9.3e-12 | 0 |  |  |
| family_cenpoisson | 2.1e-13 | 2.6e-08 | 4.4e-16 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| vignette_seeds | 1.0e-13 | 3.3e-08 | 3.9e-16 | 0 | 0 | 0 | 0 | 0 | 5.7e-14 |  |  |
| vignette_seeds_pc | 3.8e-14 | 3.4e-08 | 2.5e-16 | 0 | 0 | 0 | 0 | 0 | 4.3e-14 |  |  |
| vignette_tokyo_rw2 | 3.7e-11 | 5.8e-08 | 7.5e-12 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| vignette_tokyo_rw1 | 6.0e-14 | 4.4e-08 | 1.0e-15 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| vignette_drivers_rw2 | 7.3e-12 | 5.5e-08 | 1.1e-13 | 3.6e-14 | 8.9e-09 | 1.6e-16 | 0 | 0 | 1.2e-11 |  |  |
| vignette_drivers_ar1 | 6.7e-10 | 4.8e-08 | 1.9e-10 | 3.1e-13 | 8.2e-09 | 1.3e-14 | 0 | 2.5e-12 | 8.3e-09 |  |  |
| vignette_kidney_weibull | 3.4e-10 | 3.7e-08 | 1.0e-10 | 9.4e-15 | 4.0e-17 | 1.6e-16 | 0 | 3.7e-09 | 9.4e-10 |  |  |
| vignette_kidney_coxph | 2.7e-13 | 4.2e-08 | 2.3e-15 | 5.2e-15 | 5.4e-09 | 4.4e-16 | 0 | 0 | 1.1e-13 |  |  |
| vignette_epil | 6.4e-13 | 5.6e-08 | 1.1e-14 | 3.7e-15 | 8.7e-09 | 2.3e-16 | 0 | 0 | 6.8e-13 | 5.4e-13 |  |
| simulated_six_theta | 8.5e-04 | 2.9e-04 | 2.7e-04 | 1.4e-13 | 2.0e-08 | 9.2e-15 | 0 | 9.3e-06 | 0 |  |  |
| bru_nonlinear | 4.8e-08 | 3.6e-08 | 2.5e-08 | 8.3e-11 | 5.4e-09 | 2.1e-11 | 0 | 2.5e-08 | 0 |  | 4 → 6 |
| bru_nonlinear_m3 | 3.7e-08 | 2.7e-08 | 1.9e-08 | 7.9e-12 | 1.4e-08 | 3.5e-12 | 0 | 1.9e-08 | 0 |  | 4 → 6 |
| bru_marginal | 1.3e-03 | 5.1e-04 | 4.2e-04 | 1.5e-05 | 9.2e-06 | 2.0e-06 | 2.6e-05 | 1.3e-03 | 0 |  | 7 → 34 |
| bru_logsumexp | 7.2e-04 | 7.0e-05 | 2.8e-04 | 0 | 0 | 0 | 0 | 6.0e-05 | 0 |  | 4 → 10 |
| example_nonlinear_bru | 5.6e-09 | 3.3e-08 | 2.8e-09 | 9.0e-12 | 3.5e-09 | 2.5e-12 | 0 | 2.8e-09 | 0 |  | 4 → 6 |

The bru fits now stop at the fixed point instead of within 0.1 sds of it:
the old results of `bru_marginal` and `bru_logsumexp` were 1.3e-3 and
7.2e-4 sds from it; the new ones depend on the line search by less than
1e-6 sds (above). Everything else moves in the last bits, but
`simulated_six_theta`, whose CCD design changed fraction.

So ExactNumerics no longer stops where inlabru does. The one test that
compared an ExactNumerics bru fit with inlabru's (the `bru_logitaverage`
golden: exact derivatives through the aggregation's Jacobian) moved from
1.6e-8 to 6.8e-4 sds of R's summaries (12 runs instead of inlabru's 5); it
now checks that fit with `fixed_point_tol = nothing`, inlabru's criterion,
at 1e-5 sds (3.4e-7: the line searches' paths), and the default fixed point
within 2e-3 sds.

## Phase 1b: no change

Phase 1b moved code that only INLACompat calls (GSL's log K₁ and Poisson
distribution function, R's splines, `optimize()` and `as.character()`
digits). The 28 fits above are identical, bit for bit, before (`91a86e4`)
and after it.

## Phases 1c and 1d: the splines

Phases 1c and 1d moved GSL's dense linear algebra, the θ optimiser's
iteration, its line search and robust regression, GSL's splines and sorts,
and METIS's quicksort to the companion. Of these, ExactNumerics used only the
splines, behind `GMRFLibSpline` (θ marginals, leave-one-out densities, the
table prior and the PC prior of H, scopy's basis); it now takes the package's
`NaturalInterpolant` and `SteffenInterpolant`, and GCPO takes `top_indices`
(identical). `INLAOptimizer()`, which ExactNumerics uses only when a user asks
for it (its default optimiser is Optim's), now iterates with the package's
memoryless BFGS and strong Wolfe line search instead of GSL's.

The snapshot, main at 031cbea against phases 1c and 1d, in the units of
"The fits":

| model | latent mean, quantiles | latent mode | latent sd | θ mean, quantiles | θ mode | θ sd | θ̂ | mlik | DIC, WAIC | CPO | bru runs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| frontend | 0 | 0 | 0 | 5.1e-15 | 6.4e-09 | 0 | 0 | 0 | 0 |  |  |
| poisson_iid_rw1 | 0 | 0 | 0 | 1.7e-15 | 0 | 0 | 0 | 0 | 0 | 4.5e-14 |  |
| gaussian_regression | 0 | 0 | 0 | 9.6e-15 | 0 | 1.4e-16 | 0 | 0 | 0 |  |  |
| latent_rw2_irregular | 0 | 0 | 0 | 1.8e-15 | 0 | 0 | 0 | 0 | 0 |  |  |
| latent_rw_scaled | 0 | 0 | 0 | 3.8e-15 | 4.4e-09 | 0 | 0 | 0 | 0 |  |  |
| latent_ar1 | 0 | 0 | 0 | 5.1e-16 | 9.2e-10 | 0 | 0 | 0 | 0 |  |  |
| family_t | 0 | 0 | 0 | 7.7e-15 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_beta | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_nbinomial | 0 | 0 | 0 | 5.1e-15 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_weibullsurv | 0 | 0 | 0 | 8.2e-15 | 6.0e-11 | 1.4e-16 | 0 | 0 | 0 |  |  |
| family_beta_censor | 0 | 0 | 0 | 6.5e-14 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_sn | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| family_cenpoisson | 0 | 0 | 0 | 0 | 2.0e-09 | 1.8e-16 | 0 | 0 | 0 |  |  |
| vignette_seeds | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| vignette_seeds_pc | 0 | 0 | 0 | 2.4e-13 | 2.1e-09 | 5.8e-14 | 0 | 0 | 0 |  |  |
| vignette_tokyo_rw2 | 0 | 0 | 0 | 2.2e-14 | 0 | 1.0e-15 | 0 | 0 | 0 |  |  |
| vignette_tokyo_rw1 | 0 | 0 | 0 | 1.8e-15 | 0 | 2.9e-16 | 0 | 0 | 0 |  |  |
| vignette_drivers_rw2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| vignette_drivers_ar1 | 0 | 0 | 0 | 3.9e-14 | 0 | 1.5e-16 | 0 | 0 | 0 |  |  |
| vignette_kidney_weibull | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  |  |
| vignette_kidney_coxph | 0 | 0 | 0 | 1.7e-15 | 6.8e-09 | 0 | 0 | 0 | 0 |  |  |
| vignette_epil | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.9e-13 |  |
| simulated_six_theta | 0 | 0 | 0 | 2.6e-14 | 5.1e-09 | 2.5e-16 | 0 | 0 | 0 |  |  |
| bru_nonlinear | 0 | 0 | 0 | 0 | 1.4e-09 | 0 | 0 | 0 | 0 |  | 6 → 6 |
| bru_nonlinear_m3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  | 6 → 6 |
| bru_marginal | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  | 34 → 34 |
| bru_logsumexp | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |  | 10 → 10 |
| example_nonlinear_bru | 0 | 0 | 0 | 1.4e-15 | 2.5e-09 | 0 | 0 | 0 | 0 |  | 6 → 6 |

As measured before the switch ("The fits"), the splines change only the θ
marginals' summaries and the leave-one-out densities, in the last bits:
2.4e-13 sds at most (θ modes move by up to 7e-9 sds, the tolerance of the
optimiser that locates them), CPO by 1.9e-13 relative; nothing else moves.
With phase 2's `incomplete_beta_fraction` in place of Numerical Recipes'
`betacf`, ExactNumerics uses none of the GPL-derived or Numerical Recipes
code that INVENTORY.md lists.

## Phase 3: the Monte Carlo summaries; the moves no change

The audit of `src/bru` (BRU_AUDIT.md) found one line-by-line translation
in the code ExactNumerics runs: `summarise`'s moments and Monte Carlo
errors, inlabru's formulas. They are rewritten from the definitions (the
moment estimators of the skewness and excess kurtosis, the standard errors
`s/√N` and `s √((κ - 1)/(4N))`, 0 for a row without spread), which changes
`predict`'s `mean.mc_std_err` and `sd.mc_std_err` once (and `skew`,
`ekurtosis` with `max_moment` 3 or 4): the snapshot of the inlabru path (49
entries, 1,838,929 values: the bru and LGCP goldens' fits, linearisations
and predictions, and vignettes 06, 07 and 19) differs in exactly those 298
values (the mean's error 4–43% smaller, the standard deviation's 0.1–0.6%,
`NaN` → 0 for a row without spread); every fit, mean, standard deviation and
quantile is identical. The moves that followed (inlabru's operations to the
companion) leave that snapshot identical, bit for bit, as they leave the
INLACompat one with the companion (1,981,543 values).

The fitted values of a bru model's rows without data (prediction rows) now
apply their observation model's inverse link, as inlabru's do (its
`BRU.link`); the package's own inlabru model had left them on the linear
predictor's scale (INLACompat with the companion, whose model is inlabru's
stack, already applied it). Found while measuring INLACompat's gaps without
the companion. Of the snapshot's bru goldens (33 entries, 22,526 values)
this changes only those rows: the quantiles of the two prediction rows of
`bru_linear` and of its programmatic twin (24 values).

## Reproducing

```sh
export JULIA_LOAD_PATH="@:<an environment with JSON>:@stdlib"
O=$INLA_REFERENCE_DIR/build-gpl/measure    # any directory for the runs' output
for w in before all eigen splines ghq brent betacf linesearch; do
    julia -t 1 --project=. measure/exact_numerics_change.jl run $w $O $([ $w = before ] || echo $w)
done
julia --project=. measure/exact_numerics_change.jl compare $O all eigen splines ghq brent betacf linesearch
julia --project=. measure/exact_numerics_change.jl functions
```

`MEASURE_MODELS=name,...` restricts a run to some models. The runs above
took about 2.5 minutes of fitting each (main at 678aea5 plus the new files,
Julia 1.12.7, macOS arm64, one thread). When the call sites switch (phase
1e), this harness gives the before/after snapshot for the commit that
re-baselines ExactNumerics' tests.
