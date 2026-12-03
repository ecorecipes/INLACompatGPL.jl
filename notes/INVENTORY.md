# Provenance inventory of `src/` and `ext/` (phase 0, main at 678aea5)

Updated 2026-11-29 with the lead's and owner's decisions (PLAN.md,
"Decisions") and the findings of the upstream licensing reports
(LICENSING_EVIDENCE.md).

Every file of `src/` (176) and `ext/` (2) is classified by where its code
comes from, function by function where a file is mixed, with where it goes
under the owner's decision of 2026-11-29 (scope "everything": all GPL-derived
code to the companion package `INLACompatGPL`), the MIT fallback the core
needs in its place, and the agent who owns the move (compat agent:
numerics, gmrf, inference, latent, spde, marginals, model, criteria, hyper
except the families' priors; family agent: likelihoods and the families'
priors; bru agent: `src/bru`; lead: frontend, ext, module file).

## How the classification was made

* The code's own citations (every port names its source: `gsl_*`, "R's",
  "inlabru's", "as GSL arranges", "Rmath's", ...), the git log, and the
  upstream sources: R-INLA ([hrue/r-inla](https://github.com/hrue/r-inla),
  tag Version_26.11.21), inlabru ([inlabru-org/inlabru](https://github.com/inlabru-org/inlabru)),
  fmesher (`fmesher/` in R-INLA's repository), R 4.5.3 (CRAN tarball), GSL
  2.8, GKlib b4c45d1 and METIS 456244e ([KarypisLab/GKlib](https://github.com/KarypisLab/GKlib),
  [KarypisLab/METIS](https://github.com/KarypisLab/METIS)), Arm Optimized
  Routines v26.07.
* The owner's test: **code whose purpose is to reproduce a GPL
  implementation's exact operations goes to the companion; a clean
  independent algorithm stays.** Calling a GPL-backed function through a
  hook is not derivation: a file that only calls `gsl_cdf_poisson_P` or
  `rmath_qgamma` stays, and its call sites switch to the hooks
  (`notes/DESIGN.md`).
* **De minimis rule** (proposed, borderline cases below): a one-line formula
  or a loop with one natural order (a sequential sum, `x·x·x·x`, a dot
  product with fused multiply-adds, `log n! - log m! - log (n-m)!`) carries
  no protectable expression even when it was written to match a GPL
  library's order; such code stays in the core under a neutral name. Code
  with a GPL implementation's own control flow, special cases, constants,
  thresholds, pivoting, deflation or convergence rules moves.
* R-INLA's repository is MIT, but some of its files are GPL-derived, and our
  ports of them are GPL-derived by the same chain: `gmrflib/bfgs3.c`,
  `bfgs4.c` (modified copies of GSL's `vector_bfgs2.c`, `linear_minimize.c`
  and `linear_wrapper.c`), `gmrflib/integrator.c` (Steven G. Johnson's
  cubature, GPL-2+; ported to the companion for R-INLA's numerical
  interpolators of the hyperparameters' marginals), `inlaprog/src/ar.c` (`ar_pacf2phi`, "taken
  from R's arima.c"), short GSL snippets in `inlaprog/src/my.c` and
  `inla-priors.c`. They and our ports are listed in "R-INLA's GPL-derived
  files and our ports" below; LICENSING_EVIDENCE.md has the evidence for
  the upstream reports: R-INLA bugs 080 and 081 (the fork's
  [`fix/080-bfgs-gsl-derived-notice-removed`](https://github.com/ecorecipes/r-inla/tree/fix/080-bfgs-gsl-derived-notice-removed)
  and [`fix/081-ghq-numerical-recipes`](https://github.com/ecorecipes/r-inla/tree/fix/081-ghq-numerical-recipes)) and
  METIS's `libmetis/gklib.c`.

## Summary

| provenance | files | move whole / in part | notes |
|---|---|---|---|
| **GPL: GSL** (GPL-3+) | 10 | 4 / 6 | incl. R-INLA's GSL-derived bfgs3/bfgs4 and `ext/INLAGSLExt.jl` |
| **GPL: R / Rmath** (GPL-2+) | 5 | 3 / 2 | `ext/INLARmathExt.jl`, R's splines/optimize/seq/sum/`^`, R's arithmetic in inlabru's mappers; `latent/ar.jl`'s Durbin–Levinson (R's `arima.c` via R-INLA's `ar.c`, replaced in the core by `pacf_to_ar`) |
| **GPL: inlabru** (GPL-2+) | 6 | 2 / 4 | the INLACompat mirrors of inlabru's R code |
| **GPL: Matrix/CHOLMOD** (GPL-2+) | 1 (+3 borderline) | `r_spmatmul` (PLAN.md, decision 2) | `cholmod_ssmult`'s order: Gustavson with FMAs |
| **distinct files with GPL-derived code** | **19** (17 src + 2 ext) | **8 / 11** | ≈ 3,000 of 40,400 lines |
| other: LGPL-2.1+ (glibc qsort via GKlib) | 1 | 0 / 1 (PLAN.md, decision 4) | `gmrf/metis/gklib.jl` `sort_by_key!` (moved in 1d) |
| MIT-clean: R-INLA ports, own design, papers | 140 | stay | incl. 2 files with Numerical Recipes code (not GPL; below) and 2 with de minimis GSL snippets via R-INLA (`binomial_families.jl`, `priors.jl`) |
| MIT OR Apache-2.0: Arm Optimized Routines | 1 | stays | `numerics/amath.jl` |
| Apache-2.0: METIS 5.2.1 / GKlib | 7 (+ gklib.jl) | stay | notice in NOTICE (in LICENSE until the release preparation); GKlib's sort template is LGPL-2.1+ (row above) |
| TAUCS (LGPL-2.1 or its own permissive licence) | 1 | stays | TAUCS notice in NOTICE (decision 6; in LICENSE until the release preparation) |
| MPL-2.0: fmesher-derived | 9 | stay, under MPL-2.0 (NOTICE) | 8 in spde/, `bru/integration.jl`; at release 39 files, with MPL-2.0 headers, listed in NOTICE |

The rows from "distinct files" down partition the 178 files:
19 + 1 + 140 + 1 + 7 + 1 + 9 (`latent/ar.jl` moved from MIT-clean to
R-derived after the licensing reports).

Functions, methods and constants that move: about 150 (GSL ≈ 85, R ≈ 30,
inlabru ≈ 30, CHOLMOD 1), listed below, besides the two extensions' 40
methods, which `INLAGPLExt` replaces.

## The conflict with "ExactNumerics stays identical"

ExactNumerics (the default) uses some of this GPL-derived code today, so it
cannot both stay bit-identical and need nothing from the companion unless
MIT replacements reproduce the same operations. Owner decision 1 (PLAN.md):

| code | source | used by ExactNumerics in | MIT replacement | identical? |
|---|---|---|---|---|
| `symmetric_eigen` and helpers (`tridiagonalise!`, `qr_step!`, `wilkinson_shift`, `householder!`) | GSL `eigen/symmv.c`, `qrstep.c`, `linalg/symmtd.c` | `ThetaMode` (every fit: design directions, Σ), `spd_matrix` | Golub & Van Loan §8.3 written afresh, or LAPACK `eigen` with a sign/order convention | unlikely; θ design rotates/flips: changes at integration-error level |
| `NaturalCubicSpline`, `SteffenSpline`, `symmetric_tridiagonal_solve` | GSL `interpolation/cspline.c`, `steffen.c`, `linalg/tridiag.c` | `spline_density`: θ marginals, latent spline marginals, criteria; prior and link tables; `scopy`'s basis (`latent/scopy.jl`, both modes) | natural spline from Engeln-Müllges & Uhlig (GSL's own reference), Steffen (1990) from the paper | likely for cspline; Steffen except GSL's copysign quirk |
| `gsl_normal_quantile` | GSL `cdf/gaussinv.c` (Wichura's AS 241) | `std_quantile(::GaussianINLADensity)` only (θ sampling with `improve_marginals` if a θ marginal is Gaussian; rare) | AS 241 from Wichura (1988) with fused Horner (needed anyway as INLACompat's fallback) | likely (same polynomials, same Horner order) |
| `brent_minimize` | R `optimize.c` (Brent_fmin), itself a translation of netlib's public-domain `fmin.f` | `hpd_interval(::PosteriorMarginal)`, bru line search | port of netlib `fmin.f` (public domain) | likely |
| `bru_line_search` (generic method) | inlabru `bru_line_search` (line-by-line translation) | every non-linear `bru` fit | written from inlabru's published method description | no: same fixed point, other path |
| `largest_indices` | GSL `gsl_sort_largest_index` | GCPO groups | any "k largest, decreasing, ties in index order" | **yes** (semantics fully specified) |
| `gmrflib_ghq` (Numerical Recipes, below) | R-INLA's `ghq.c`, NR's `gauher` | `GHQ15`, the leave-one-out grid, θ marginals (51), `frontend/marginals.jl` and `latent_posterior.jl` (64) | Golub–Welsch with Newton steps and Christoffel weights | last bits |
| `beta_continued_fraction` (Numerical Recipes) | NR's `betacf` | `log_incomplete_beta` (censored beta and counts, beta quantiles) | A&S 26.5.8 with modified Lentz | last bits |
| `ar_coefficients` | R's `arima.c` via R-INLA's `ar.c` (below) | AR(p) precision | the Durbin–Levinson recursion from the textbook (`pacf_to_ar`, written) | **yes** (checked bit for bit) |
| `gsl_gemm_nn`, `gsl_gemm_nt`, `gsl_ddot`, ... | gslcblas loop orders | `spd_matrix` | the same loops under neutral names (de minimis) | **yes** |

Recommendation: write the MIT replacements from the primary sources listed,
test them against the companion's GSL/R ports for bit equality (the companion
is the oracle), and accept a one-time, documented last-bits change of
ExactNumerics where they differ (eigen, Steffen, the bru line search):
ExactNumerics has no bit-parity contract with R, and its tests compare to
R-INLA with tolerances. The alternative, keeping these GPL-arranged routines
in the core, leaves GPL-derived code in the MIT package.

**Decided** (lead, 2026-11-29; PLAN.md decisions 1 and 5): MIT
replacements written from the primary sources, in new files, not yet
called: `lapack_symmetric_eigen` (LAPACK through LinearAlgebra),
`NaturalInterpolant`/`SteffenInterpolant`, `brent_fmin` (netlib `fmin.f`),
`bru_exact_line_search`, `incomplete_beta_fraction`, and
`gauss_hermite_rule` (R-INLA's nodes and weights as data for INLACompat's
sizes, Golub–Welsch for other sizes and ExactNumerics). EXACT_NUMERICS.md
measures the change on 28 fits: the last bits (≤ 3e-9 posterior sds),
except two places: the θ design with five or more hyperparameters (CCD's
fractional factorial follows the eigenvectors' signs: 8.5e-4 sds with six)
and inlabru's line search (another path to the same fixed point: up to
1.9e-3 sds). `pacf_to_ar` (Durbin–Levinson, below) is written too and
agrees bit for bit, and `normal_quantile` and `top_indices` (AS 241, the k
largest values) too; phase 1a switched ExactNumerics to most of them
(EXACT_NUMERICS.md); `gsl_normal_quantile` is deleted, and `largest_indices`
gave way to `top_indices` in phase 1d, which also switched the splines.

## Borderline cases and recommendations

| case | where | reasoning | recommendation |
|---|---|---|---|
| AS 241 in GSL's arrangement | `numerics/gsl_normal_quantile.jl` | AS 241 is a published algorithm with published code (Wichura 1988); GSL's `gaussinv.c` adds its arrangement (rat_eval, p = 0/1 handling) | move the GSL port (owner's own example); core gets an AS 241 written from the paper (likely bit-identical; verify against the companion) |
| sparse products in CHOLMOD's order | `bru/r_aggregation.jl` `r_spmatmul`; `latent/z.jl` `cholmod_crossprod`; `spde/bspline.jl` `cholmod_crossprod`; `spde/fem.jl` `weighted_gram` (1-D) | Gustavson's (1978) textbook algorithm, the one SparseArrays (MIT) uses too; CHOLMOD contributes only fused multiply-adds (a compiler artefact) and row order; no CHOLMOD expression copied | keep in the core (de minimis/textbook); if the owner prefers the strict test, move all four together to the companion with SparseArrays' `*` as fallback (last bits only, INLACompat only) |
| BLAS loop orders | `numerics/dense_linear_algebra.jl` `gsl_ddot`, `gsl_dnrm2`, `gsl_daxpy!`, `gsl_gemm_nt`, `gsl_gemm_nn`, `gsl_gemv`, `lower_symmetric_product` | natural loops with fused multiply-adds (`dnrm2` is the reference BLAS's scaled sum of squares, netlib, BSD) | done in 1c: the loops the core still calls stay, renamed (`fused_gemm_nt`, `fused_gemm_nn`, `fused_gemv`, `scaled_norm2`); ExactNumerics unchanged in `spd_matrix`; those only GSL's decompositions use moved with them (`ports/dense_linear_algebra.jl`, `GSLBLAS`) |
| R's arithmetic one-liners | `r_sum`, `r_cumsum` (sequential), `r_seq`, `r_seq_int`, `r_seq_by` (`from + i·by`), `r_mean` (two-pass), `r_row_norms` (`rowSums(x²)^0.5`), `r_written` (7 significant digits), `coxph_cutpoints`/`coxph_interval` (R's `seq`, `cut`), R's `model.matrix` names | emulations of R's documented semantics; no R code copied beyond one formula | keep in the core (de minimis), except the ones inside files that move whole (`r_numerics.jl`): move them with the file and give the core plain versions |
| `r_pow` (R's `^`) | `bru/r_arithmetic.jl` | transliterates `R_pow`'s special-case structure (arithmetic.c) | move (owner's explicit example) |
| GSL one-liners | `gsl_pow_int` (binary exponentiation), `gsl_pow_4/5`, `gsl_ugaussian_pdf`, `gsl_lu_lndet!` (Σ log\|Uᵢᵢ\|), `inla_lnchoose` (R-INLA's "copy of gsl_sf_lnchoose_e": `lnfact(n) - lnfact(m) - lnfact(n-m)` with m ≤ n/2) | formulas | keep (de minimis) |
| `gsl_approx_equal` | `inference/inla_optimizer.jl` (GSL's `gsl_fcmp`) | Knuth's relative comparison (TAOCP vol. 2 §4.2.2), one natural implementation | keep, cite Knuth |
| Durbin–Levinson | `latent/ar.jl` `ar_coefficients`, `inla_pacf2phi` | R-INLA's `ar_pacf2phi`, which R-INLA says it took from R's `arima.c` (`partrans`, with R's comment); 8 lines of the textbook recursion (Barndorff-Nielsen & Schou 1973, Monahan 1984) with one natural order | GPL-derived by the chain (lead, 2026-11-29): rewrite both from the textbook in the core, one function with fused products for INLACompat (written: `pacf_to_ar`, bit for bit both); no hook (see "R-INLA's GPL-derived files") |
| Fletcher/Brent line searches | `inference/inla_linesearch.jl` | Fletcher's algorithm is textbook, but the code is GSL's `linear_minimize.c` arrangement via R-INLA's bfgs3 (constants, interpolation guards, caching) | moved in 1c (`ports/inla_linesearch.jl`); core fallback a strong Wolfe search from Nocedal & Wright's Algorithms 3.5–3.6 with R-INLA's constants (in place of LineSearches.jl: no new dependency, and R-INLA's stall fallback still applies) |
| R-INLA's own additions inside GSL-derived files | `robust_line_minimum`, `gmrflib_argmin` (bfgs3.c), `optimizer_run!`, `SmartDirections`, `pseudo_inverse` (domin-interface.c) | R-INLA's own MIT code around GSL's | keep in the core, calling hooks (`robust_regression`, `svd`) |
| bru generic code that follows inlabru's R closely | `bru/predict.jl` `summarise` (inlabru's formulas incl. `(N/(N-1))³`, `(N/(N-1))⁴`, its MC error estimates), `bru/lgcp.jl` `lgcp_sample`, `bru/spatial_covariates.jl` `fill_missing`, `bru/mappers.jl` | not INLACompat branches, so outside the owner's list; spot checks show `summarise` is a close translation (short formula sequence) | audit `src/bru` function by function against inlabru/R in phase 3; rewrite from inlabru's documentation where a function is a line-by-line translation |
| GKlib's qsort | `gmrf/metis/gklib.jl` `sort_by_key!` | GKlib's `gk_mksort.h` is "adopted from GNU glibc" `qsort.c`, LGPL-2.1+; GKlib has documented this since May 2026 (KarypisLab/GKlib#30, PR #62: "Apache-2.0 AND LGPL-2.1-or-later AND BSD-3-Clause"), but METIS's own `libmetis/gklib.c` expands the macro ten times while METIS's LICENSE says Apache-2.0 only (an upstream report to METIS; LICENSING_EVIDENCE.md). The port reproduces METIS's `ikvsorti` expansion, whose partitioning decides the order of equal keys and hence METIS's orderings | decided (decision 4) and moved in 1d (`ports/gklib.jl`, `GKlibSort.ikvsorti!`; LGPL-2.1 §3 allows GPL-3); core fallback Julia's sort by (key, value): METIS's orderings then differ without the companion (INLACompat only; ExactNumerics does not order with METIS) |

## R-INLA's GPL-derived files and our ports

R-INLA's MIT repository holds code from GPL sources (R-INLA bugs 080 and
081; LICENSING_EVIDENCE.md). Our ports of it are GPL-derived by the same
chain:

| R-INLA | from | our functions | destination | MIT fallback | owner |
|---|---|---|---|---|---|
| `gmrflib/bfgs3.c`, `bfgs4.c` (+ .h): GSL's functions token for token, R-INLA's fallback, parameters and parallel search added; GSL headers removed in d58f32e (2025), `rinla/inst/COPYRIGHTS` L45–70 still has GSL's notice for bfgs3.c/.h, not for bfgs4.c/.h (2021) | GSL `multimin/vector_bfgs2.c`, `linear_minimize.c`, `linear_wrapper.c` (GPL-3+) | `inference/inla_optimizer.jl`, `inference/inla_linesearch.jl` (rows below) | companion (moved in 1c: `ports/inla_optimizer.jl`, `ports/inla_linesearch.jl`) | memoryless BFGS (Nocedal & Wright §6.1, §7.2) with a strong Wolfe line search (Algorithms 3.5–3.6); R-INLA's driver and robust fallback stay | compat |
| `gmrflib/integrator.c` (`adapt_integrate`; GPL-2+ header intact, in COPYRIGHTS) | S. G. Johnson's cubature, with GSL and HIntLib parts (GPL-2+) | `Cubature.adapt_integrate` (GSL's qk15 in one dimension, Genz and Malik's rule in more, the heap of regions; the official binary's fused multiply-adds), for the interpolators `ccdintegrate`, `nearest`, `linear`, `quadratic` and `weighted.distance` (`inference/theta_interpolators.jl`, R-INLA's own code) | companion (`ports/cubature.jl`), through the hook `adapt_integrate`; bit for bit the C as R-INLA's binary compiles it | the package's own cubature (`cubature`: QuadGK in one dimension, Genz and Malik's rule from their 1980 paper in more; HCubature.jl not added as a dependency) | gpl-split |
| `inlaprog/src/ar.c` `ar_pacf2phi` | R `stats/src/arima.c` `partrans` (GPL-2+) | `latent/ar.jl` `inla_pacf2phi` (INLACompat, fused) and `ar_coefficients` (ExactNumerics); through `inla_ar_marginal` also the AR(p) log-normalising constants (`latent/compat_constants.jl`) and grouped AR (`latent/group.jl`) | rewrite in the core from the textbook (Barndorff-Nielsen & Schou 1973; Monahan 1984), one function, fused under INLACompat: written (`pacf_to_ar`, `latent/durbin_levinson.jl`), bit for bit both ports, so neither a hook nor the companion is needed | (the rewrite itself) | compat |
| `inlaprog/src/ar.c` `ar_phi2pacf` | R's `invpartrans` | not ported; R-INLA's R helpers `inla.ar.pacf2phi` and `inla.ar.phi2pacf` ("translated from arima.c") are `ar_pacf2phi` (`pacf_to_ar`) and `ar_phi2pacf` (`latent/model_helpers.jl`) | written from the textbook (the Durbin–Levinson recursion run backwards, Monahan 1984), R's unfused arithmetic, bit for bit; no hook | — | rinla-gaps |
| `inlaprog/src/ar.c` `ar_marginal_distribution` (Yule–Walker for the ACF, Toeplitz inverse, σ²) | R-INLA's own (MIT), on GSL's LU | `ar_marginal`, `inla_ar_marginal` | stay; GSL's LU through the hook (`gsl_lu_*`, below) | `LinearAlgebra.lu` | compat |
| `inlaprog/src/my.c` `my_gsl_sf_lnchoose_e` ("copy of gsl_sf_lnchoose_e") | GSL `specfunc/gamma.c` | `likelihoods/binomial_families.jl` `inla_lnchoose` | stay (de minimis, decision 3: `log n! - log m! - log (n-m)!`, m ≤ n/2) | — | family |
| `inlaprog/src/my.c` `my_gsl_sf_lnfact_e` ("copy of gsl_sf_lnfact_e") | GSL | not ported as such: `numerics/amath.jl` `inla_lnfact` is R-INLA's own table of running sums (`my_gsl_sf_lnfact`), GSL's `log n!` above 2²⁰ through `gsl_lnfact` (hook) | stay | `loggamma(n + 1)` (already) | compat |
| `inlaprog/src/inla-priors.c` `priorfunc_gamma` (its special cases "code copied from GSL") | GSL `randist/gamma.c` `gsl_ran_gamma_pdf` | `hyper/priors.jl` `logdensity(::LogGamma, θ, ::INLACompat)` (the `a = 1` case and the general formula) | stay (de minimis, decision 3: the Gamma log density) | — | compat |
| `gmrflib/ghq.c` (Numerical Recipes, not GPL) | NR's `gauher` | `marginals/inla_summaries.jl` `gmrflib_ghq` | replaced: R-INLA's nodes and weights as data for INLACompat, Golub–Welsch (+ Newton, Christoffel weights) for other sizes and ExactNumerics (decision 5; fix/081-ghq-numerical-recipes proposes the same routine upstream) | (the replacement) | compat |

## Other licence findings (not GPL; PLAN.md, decisions 4–7, 11)

* **Numerical Recipes.** `likelihoods/special_functions.jl`
  `beta_continued_fraction` is NR's `betacf` (variables `qab`, `qap`, `qam`,
  `m2`, `aa`, FPMIN), used by `log_incomplete_beta` in every mode;
  `marginals/inla_summaries.jl` `gmrflib_ghq` ports R-INLA's `ghq.c`, which is
  NR's `gauher` (initial guesses 1.85575·(2n+1)^-0.16667, 1.14 n^0.426/z, ...,
  π^-1/4 = 0.7511255444649425), used by the θ marginals in every mode. NR's
  licence forbids redistributing its code, under MIT or GPL alike, so these
  cannot simply move. Decided (decision 5): `beta_continued_fraction` →
  `incomplete_beta_fraction` (A&S 26.5.8 with modified Lentz, written);
  `gmrflib_ghq` → `gauss_hermite_rule`: R-INLA's nodes and weights stored as
  numbers for the sizes it uses (15, 19, 31, 51, 101; bit for bit, so
  INLACompat keeps its parity without NR code), Golub–Welsch with Newton
  steps and Christoffel weights for other sizes and for ExactNumerics.
  `inla_lgamma_fast` (R-INLA's Lanczos g = 5 with NR's coefficients) is a
  formula with published constants: keep.
* **TAUCS.** `gmrf/taucs.jl` ports TAUCS 2.2, which is LGPL or, at the
  user's choice, TAUCS's own licence (UMFPACK-style: keep the copyright, the
  licence, the availability note and "used by permission" in user
  documentation, and say the code was modified). The second is compatible
  with MIT; its notice is in NOTICE (decision 6; LICENSE until the release preparation), and README and the
  documentation's index cite TAUCS with "Used by permission."
* **fmesher (MPL-2.0)**: `spde/basis.jl`, `bspline.jl`, `fem.jl`,
  `fmesher_locator.jl`, `mesh_generation.jl`, `meshes.jl`, `sphere.jl`,
  `split_lines.jl`, `bru/integration.jl`. Decided (2026-12-02):
  they keep MPL-2.0 inside the MIT core. At release 39 files carry an MPL-2.0
  header and NOTICE lists them; `bru/integration.jl`'s geometry types, the
  package's own, moved to `bru/geometry.jl` (MIT).
* **GEOS (LGPL-2.1)**, behaviour reproduced without its code:
  `bru/cv_partition.jl`'s order of GEOS's STR tree, and
  `spde/mesh_utilities.jl`'s `polygon_centroid` (the centroid formula in the
  order of GEOS's `Centroid`, as sf's `st_centroid` computes it). De minimis
  (BRU_AUDIT.md, "Additions since phase 3").
* **Behaviour of proprietary or system libraries**, reproduced without their
  code: `gmrf/armpl_kernels.jl` (LAPACK's algorithms, BSD, in ArmPL 26.07's
  arrangement), `gmrf/metis/gklib.jl` `MacRand` (macOS `rand()`,
  Park–Miller). (`fused_hypot`, Apple's `hypot`, is gone: since 1c GSL's
  decompositions are the companion's, which call the C library's `hypot`.)
  Not GPL; whether ArmPL's licence restricts reverse engineering is a
  separate question.
* **Runtime dependencies.** The core's own dependency tree already loads GPL
  libraries: Distributions → StatsFuns → Rmath → Rmath_jll (R's nmath,
  GPL-2), and SparseArrays → SuiteSparse_jll (CHOLMOD's GPL modules, used by
  `gmrf/cholesky.jl`). Calling them is not derivation; "the main package stays
  MIT" concerns its source.

## The files

Legend: **stay** = no GPL-derived code (call sites may change to hooks);
**move** = to INLACompatGPL; **split** = the functions named move;
fallback = the MIT implementation the core keeps for the hook.

### ext/

| file | provenance | destination | fallback | owner |
|---|---|---|---|---|
| `INLAGSLExt.jl` | glue that calls GSL 2.8 (GSL.jl → GSL_jll) for 20 functions | replaced by `ext/INLAGPLExt.jl` (calls `INLACompatGPL.GSL`); GSL leaves `[weakdeps]` | the hooks' MIT methods (`numerical_libraries.jl`) | lead |
| `INLARmathExt.jl` | glue that calls Rmath_jll (Rmath.jl): R-INLA's Rmath functions and R's mapper arithmetic | replaced by `INLAGPLExt` (calls `INLACompatGPL.Rmath`, R-INLA's own build, and `INLACompatGPL.RSession`); Rmath leaves `[weakdeps]` | same | lead |

### src/

| file | provenance | destination | owner |
|---|---|---|---|
| `IntegratedNestedLaplaceApproximation.jl` | module, includes, exports | stay (includes/exports change per phase) | lead |

### src/numerics/ (12)

| file | provenance | destination | GPL-derived parts → fallback | owner |
|---|---|---|---|---|
| `amath.jl` | Arm Optimized Routines ports (MIT); R-INLA's log-factorial table (MIT) | stay | — | compat |
| `dense_linear_algebra.jl` | **GSL** (mixed) | **split in 1c**: GSL's SVD, symmetric eigensolver, Cholesky and LU and the BLAS loops they use moved to the companion (`ports/dense_linear_algebra.jl`: `GSLBLAS`, `GSLLinalg`, with the C library's `hypot`, bit for bit); the core keeps the hooks `golub_reinsch_svd`, `symmetric_eigen`, `gsl_cholesky!`, `gsl_cholesky_solve!`, `gsl_lu_decomp!`, `gsl_lu_solve`, `gsl_lu_invert`, `gmrflib_spd_inverse` (R-INLA) and the renamed BLAS loops (`fused_gemm_nt`, `fused_gemm_nn`, `fused_gemv`, `scaled_norm2`); `fused_hypot` and `gsl_hypot` are gone | `LinearAlgebra.svd`, `lapack_symmetric_eigen` (ExactNumerics' too), `LinearAlgebra.cholesky`, `LinearAlgebra.lu` (to rounding) | compat |
| `derivatives.jl` | R-INLA's stencils (MIT) | stay | — | compat |
| `gsl_bessel.jl` | **GSL** `specfunc/bessel_K.c`, `bessel_temme.c` (Temme series, Steed CF2 in GSL's arrangement) | **moved in 1b** to the companion (`ports/gsl_bessel.jl`, bit for bit; the extension calls it outside GSL's domain); the hook `gsl_bessel_lnK1` is in `numerical_libraries.jl` | `gsl_bessel_lnK1(::MITBackend)` = `log(besselkx(1, x)) - x` (SpecialFunctions; within 10⁻¹³ of GSL) | gpl |
| `gsl_normal_quantile.jl` | **GSL** `cdf/gaussinv.c` (AS 241), borderline | **deleted in 1a**: `normal_quantile` (`numerics/normal_quantile.jl`, AS 241 from Wichura 1988) replaced it, bit for bit on 300,005 arguments | — | compat |
| `incomplete_gamma.jl` | **GSL** `specfunc/gamma_inc.c`, `gamma.c`, `log.c` (`gsl_cdf_poisson_P` and its helpers) | **moved in 1b** to the companion (`ports/incomplete_gamma.jl`, bit for bit; the extension calls it where GSL would report an underflow); the hook `gsl_cdf_poisson_P` is in `numerical_libraries.jl` | `gsl_cdf_poisson_P(::MITBackend)` = Distributions' Poisson CDF (SpecialFunctions' `gamma_inc`; within 10⁻¹⁰ relative) | gpl |
| `normal_cdf.jl` | R-INLA (`GMRFLib_cdfnorm`, `inla_logcdf_normal`, with AOR's erf); `gsl_ugaussian_pdf` (formula, de minimis) | stay | — | compat |
| `numerical_libraries.jl` | the hook layer (MIT): `MITBackend`/`GPLBackend` (phase 1a; `JuliaPort`/`GSLLibrary`/`RmathLibrary` before), `gsl_*`/`rmath_*` hooks with Distributions/SpecialFunctions fallbacks | stay; generalised in phase 1a under its name (DESIGN) | `gsl_cdf_ugaussian_Pinv(::MITBackend)` is `normal_quantile` (AS 241, 1a) | compat |
| `r_numerics.jl` | **R**: `RSpline` (`spline_eval`), `fmm_spline`, `hyman_spline`, `r_spline_derivative`, `r_splinefun`, `regularize_values`, `r_spline` (stats `splines.c`, `splinefun`), `brent_minimize` (`optimize.c`), `r_seq_int`, `r_seq`, `r_mean`, `r_cumsum`, `r_sum`, `r_character_value` (format.c), `r_gammafn`/`r_chebyshev_eval`/`R_GAMMA_CHEBYSHEV` (nmath `gamma.c`) | **split in 1b**: the ports of R's code (`fmm_spline`, `hyman_spline`, `spline_eval`, `Brent_fmin`, `scientific()`'s digits) moved to the companion (`ports/r_numerics.jl`: `r_fmm_spline`, `r_hyman_spline`, `r_spline_eval`, `r_brent_fmin`, `r_character_value`, bit for bit); `r_gammafn`'s port was bit for bit `Rmath.gammafn` on [1, 10] (280,057 arguments) and is now the hook `rmath_gammafn`; the core keeps `RSpline` (R's representation), `r_splinefun`, `r_spline`, `r_spline_derivative`, `regularize_values` and the R one-liners (`r_seq_int`, `r_seq`, `r_mean`, `r_cumsum`, `r_sum`), with the hooks `r_spline_coefficients`, `r_spline_eval`, `brent_minimize`, `r_character_value` | `fmm_splines.jl` (new, MIT): `fmm_spline_coefficients` (FMM's SPLINE, netlib), `hyman_slopes` (Hyman 1983) and `hermite_coefficients`, `spline_values` (FMM's SEVAL), within 10⁻¹² of R's; `brent_fmin` (netlib `fmin`), within the tolerance; `r_character_value` → 15 significant digits (0.6% differ); `r_gammafn` → SpecialFunctions' `gamma` | gpl |
| `serial_blas.jl` | own (MIT) | stay | — | compat |
| `strategies.jl` | own (MIT) | stay | — | compat |
| `system_libm.jl` | own (MIT); `ccall`s the platform's libm | stay | — | compat |

### src/gmrf/ (16)

| file | provenance | destination | notes | owner |
|---|---|---|---|---|
| `armpl_kernels.jl` | LAPACK's dpotrf/dpbtrf/dtrsm (BSD) as ArmPL runs them | stay | see "other findings" | compat |
| `cholesky.jl` | own; CHOLMOD through SparseArrays (a call) | stay | | compat |
| `conditioned_gaussian.jl` | R-INLA / own | stay | | compat |
| `constraints.jl` | own | stay | | compat |
| `gmrflib_problem.jl` | R-INLA (GMRFLib problem-setup.c) on TAUCS | stay | | compat |
| `metis/bisection.jl`, `metis/coarsen.jl`, `metis/graph.jl`, `metis/Metis521.jl`, `metis/mmd.jl` (SPARSPAK GENMMD via METIS), `metis/nested_dissection.jl`, `metis/separator_refinement.jl` | METIS 5.2.1 (Apache-2.0) | stay | 7 files | compat |
| `metis/gklib.jl` | GKlib (Apache-2.0); `sort_by_key!` is glibc's qsort via `gk_mksort.h` (**LGPL-2.1+**) | **split in 1d** (PLAN.md, decision 4): the quicksort moved to the companion (`ports/gklib.jl`, `GKlibSort.ikvsorti!`); `sort_by_key!` is its hook | `sort_by_key!(::MITBackend)`: a sort by (key, value) | compat |
| `numerical_constant.jl` | R-INLA | stay | | compat |
| `reordering.jl` | R-INLA (smtp-taucs.c) | stay | | compat |
| `taucs.jl` | TAUCS 2.2 (LGPL-2.1 or TAUCS licence) | stay | add TAUCS notice | compat |

### src/hyper/ (9)

| file | provenance | destination | calls through hooks | owner |
|---|---|---|---|---|
| `extended_priors.jl` | R-INLA priors (MIT) | stay | — | compat |
| `hyperparameter.jl` | own | stay | — | compat |
| `likelihood_priors.jl` | R-INLA priors | stay | `gsl_sf_psi`, `gsl_sf_psi_1`, `r_gammafn` (moves with r_numerics) | family |
| `link_priors.jl` | R-INLA priors | stay | `gsl_ran_beta_pdf` | family |
| `mvnorm_prior.jl` | R-INLA | stay | — | compat |
| `pc_matern.jl` | Fuglstad et al. (2019) | stay | — | compat |
| `priors.jl` | R-INLA; `logdensity(::LogGamma, θ, ::INLACompat)` follows `priorfunc_gamma`, whose cases R-INLA copied from GSL (de minimis, stays) | stay | `libm_lgamma` | compat |
| `transforms.jl` | own | stay | — | compat |
| `wishart.jl` | R-INLA (`GMRFLib_gsl_spd_*`, `GMRFLib_Wishart_logdens`); `gsl_lu_lndet!` (formula, de minimis) | stay | GSL Cholesky, LU, gemm → hooks | compat |

### src/inference/ (16)

| file | provenance | destination | GPL-derived parts → fallback | owner |
|---|---|---|---|---|
| `compat_engine.jl` | R-INLA (approx-inference.c, pre-opt.c) | stay | — | compat |
| `compat_latent.jl` | R-INLA; `gmrflib_dgemm_sym` (R-INLA's, GSL dgemm loops) | stay | calls `gsl_gemv`, `gmrflib_spd_inverse` → hooks | compat |
| `control_mode.jl` | R-INLA | stay | — | compat |
| `designs.jl` | R-INLA designs; `gsl_sort_index` is **GSL** `sort/sortind_source.c` (heapsort, its tie order) | **split in 1d**: the heapsort moved to the companion (`ports/designs.jl`, `GSLSort.sort_index`, bit for bit GSL_jll's); `gsl_sort_index` is its hook, also for `GMRFLibSpline`'s sort of 128 or more unsorted knots (`gsl_sort2`'s order, GMRFLib's `my_sort2_dd`) | `sortperm` (ties differ; INLACompat only) | compat |
| `grid_tables.jl` | R-INLA | stay | — | compat |
| `implicit_gradient.jl` | own | stay | — | compat |
| `initial_values.jl` | R-INLA | stay | — | compat |
| `inla_linesearch.jl` | **GSL** via R-INLA's bfgs3/bfgs4: `LineFunction`, `move_to!`, `line_value!`, `line_slope!`, `line_value_and_slope!`, `change_direction!`, `LineSearchConstants`, `fletcher_line_search`, `interpolate`, `interpolate_quadratic`, `interpolate_cubic`, `quadratic_roots` (`gsl_poly_solve_quadratic`), `bisquare_regression`, `mad_sigma`, `sample_sd`, `balanced_svd`, `svd_least_squares`, `linear_residuals` (`gsl_multifit_robust`), GSL's machine constants | **split in 1c**: the line search and the robust regression moved to the companion (`ports/inla_linesearch.jl`: `GSLLineSearch`, `GSLMultifit`); stay: `robust_line_minimum`, `gmrflib_argmin` (R-INLA), GSL's machine constants, and the hook `bisquare_regression` | the strong Wolfe search of Nocedal & Wright (Algorithms 3.5–3.6: `strong_wolfe_search`, `zoom`, `interpolated_step`, with `LineValues`), IRLS bisquare on a truncated SVD from the papers | compat |
| `inla_optimizer.jl` | R-INLA's optimiser (MIT) around **GSL**'s `vector_bfgs2` as R-INLA modified it: `MemorylessBFGS`, `bfgs_iterate!` | **split in 1c**: `MemorylessBFGS` and `bfgs_iterate!` moved to the companion (`ports/inla_optimizer.jl`, `GSLMultimin`) behind the hooks `bfgs_start` and `bfgs_step!` (INLACompat only); stay: `INLAOptimizer`, `INLAObjective`, `SmartDirections`, `modified_gram_schmidt`, `pseudo_inverse`, `directional_gradient`, `optimizer_run!`, `inla_optimize!`, `inla_hessian!`, `hessian_attempt!`, `from_directions`, `inla_theta_mode!`, `moved_to_best`, `gsl_approx_equal` (Knuth) | the core's `MemorylessBFGS` (Nocedal & Wright §6.1 and §7.2: the BFGS update of the identity by the last step) with the strong Wolfe search; ExactNumerics' `INLAOptimizer` takes it | compat |
| `laplace.jl` | own / R-INLA | stay | — | compat |
| `latent_posterior.jl` | R-INLA (VB correction, `GMRFLib_gsl_spd_inv` logic) | stay | `gsl_ugaussian_pdf`; eigen/Cholesky → hooks | compat |
| `optimize.jl` | own (Optim's BFGS for ExactNumerics) | stay | — | compat |
| `sampling.jl` | R-INLA (`inla.posterior.sample`) | stay | `std_quantile` | compat |
| `theta_mode.jl` | R-INLA (`ThetaMode`, `GMRFLib_gsl_ensure_spd`) | stay | **`symmetric_eigen` (ExactNumerics)**, gemm loops | compat |
| `theta_interpolators.jl` | R-INLA (`GMRFLib_ai_marginal_one_hyperparamter`'s integrating branch, `GMRFLib_ai_integrator_func`, the interpolators of `approx-inference--classic.c`); `adapt_integrate` is **integrator.c** (GPL-2+), `gsl_sort_smallest_index` **GSL** `sort/subsetind_source.c` (its tie order) | stay; the cubature and GSL's index in the companion (`ports/cubature.jl`, `ports/designs.jl` `GSLSort.smallest_index`), behind the hooks `adapt_integrate` and `gsl_sort_smallest_index`; GSL's LU through `gsl_lu_*` | the package's cubature (QuadGK, Genz–Malik), the smallest by insertion (ties in index order), Gaussian elimination for the plane's system | gpl-split |
| `theta_posterior.jl` | R-INLA | stay | splines (ExactNumerics), `gmrflib_ghq` (NR) | compat |

### src/latent/ (34)

All stay: ports of R-INLA's latent models (MIT) and the package's own
design. `ar.jl` (`ar_coefficients` and `inla_pacf2phi`: Durbin–Levinson
via R-INLA's `ar.c` from R's `arima.c`, GPL-derived by the chain: replaced
by `pacf_to_ar` (`durbin_levinson.jl`, from the textbook, bit for bit);
`inla_ar_marginal` calls
GSL's LU → hook; see "R-INLA's GPL-derived files"),
`ou.jl` (`r_crossprod`: R's reference BLAS dgemm order — netlib, BSD — stays;
calls GSL Cholesky → hook), `z.jl` (`cholmod_crossprod`: CHOLMOD's order,
borderline with `r_spmatmul`), `generic.jl` (`generic1_eigenvalues` calls
`symmetric_eigen` → hook), `dmatern.jl`, `intslope.jl`,
`multivariate_iid.jl` (R-INLA's `GMRFLib_gsl_*` → hooks; `rmath_gammafn`,
`rmath_bessel_k`), `pc_bym2.jl` (R-INLA's R `inla.pc.bym.phi` in R's
arithmetic → calls `r_splinefun`, `r_seq`, `r_mean`, `r_character_value`:
hooks), `rw2d.jl` (`rw2diid_phi_table`, R-INLA's R code in R's arithmetic; its
eigenvalues the hook `rw2diid_eigenvalues`: R's `fft()` from the companion
(`r_fft`, ext/INLAGPLExt/rw2d.jl) with R's complex division, C99 Annex G,
or closed-form cosines, since 2026-11-30), `scopy.jl` (`NaturalCubicSpline` in both modes, ExactNumerics'
included → the MIT natural spline: done in 1d), `measurement_error.jl` (`r_written`,
de minimis), `prw2.jl` (`band_cholesky`: LAPACK dpbtf2, BSD). The other 23
(`ar1`, `besag`, `besag2`, `bym`, `compat_constants`, `copy`, `crw2`, `fgn`,
`fixed_effects`, `generic3`, `graph`, `group`, `iid`, `interface`,
`matern2d`, `parametric_effects`, `random_walk`, `scaling`, `seasonal`,
`slm`, `term`, `user_defined`) have no GPL-derived code. Owner: compat.

### src/likelihoods/ (42)

All stay: ports of R-INLA's likelihoods and links (MIT) and the family API's
own design; their INLACompat code calls GSL and Rmath through hooks
(`gsl_cdf_*`, `gsl_ran_*`, `gsl_bessel_lnK1`, `gsl_sf_lambert_W0`,
`gsl_cdf_gamma_Qinv`, `gsl_cdf_ugaussian_Pinv`, `rmath_qbeta`,
`rmath_qgamma`, `rmath_pt`, `rmath_dt`, `rmath_pnorm`, `rmath_dnorm`,
`rmath_pbeta`, `rmath_bessel_i_scaled`, `rmath_pnchisq` (new in 1a: fmri's CDF went
through Distributions to Rmath_jll)), in `binomial_families`,
`censored_poisson`, `compat_cdfs`, `compat_logliks`, `continuous_families`,
`inla_link_tables`, `nmixture`, `noncentral_chi`, `ordinal`,
`parameterised_links`, `poisson_families`, `quantile_links`, `stochvol`,
`survival`. Borderline, keep (de minimis): `compat_cdfs.jl` `gsl_pow_int`,
`blended_gev.jl` `gsl_pow_4`/`gsl_pow_5`, `binomial_families.jl`
`inla_lnchoose`. Other licence: `special_functions.jl`
`beta_continued_fraction` (Numerical Recipes, see above). No GPL-derived
code in the remaining files (`binomial_logit`, `binomial_mixture`,
`count_families`, `extended_pareto`, `families`, `family`,
`fancy_likelihood`, `generalized_pareto`, `gompertz`, `inflated`,
`likelihood`, `links`, `mdata`, `mix`, `occupancy`, `predictor_densities`,
`probability_links`, `real_line_families`, `skew_normal`,
`survival_families`, `tweedie`, `unit_interval_families`, `user_family`,
`user_likelihood`, `xpoisson`, `zero_inflated`). Owner: family.

R-INLA's C calls 15 Rmath functions (`MATHLIB_FUN`). All have hooks except
`qt` (the robit link's backward map, inla-map-and-link.c, which the port does
not use) and `dnchisq` at a noncentrality of exactly 0 (fmri's
`inla_dnchisq`; the port takes Distributions', i.e. Rmath_jll's, and the log
link never gives 0). Phase 2 adds hooks if a golden reaches them. Tables built from hooks are kept
per backend since 1a (`PerBackend`, `gpl_cache_key`); new ones should be too.

### src/marginals/ (5)

| file | provenance | destination | GPL-derived parts → fallback | owner |
|---|---|---|---|---|
| `exact_summaries.jl` | own | stay | — | compat |
| `inla_density.jl` | R-INLA (`GMRFLib_density`) | stay | calls splines; `normal_quantile` (MIT, since 1a), `gsl_approx_equal` | compat |
| `inla_summaries.jl` | R-INLA (`inla_integrate_func`); `gmrflib_ghq` (NR via R-INLA) | stay; since 1a `gmrflib_ghq` returns `gauss_hermite_rule`'s rules: no Numerical Recipes code left (decision 5) | `gsl_cdf_ugaussian_Pinv` hook | compat |
| `splines.jl` | **GSL** `cspline.c`, `steffen.c`, `tridiag.c`, `bsearch` (mixed) | **split in 1d**: GSL's splines moved to the companion (`ports/splines.jl`, `GSLInterp`: `Cspline`, `Steffen`, bit for bit GSL_jll's) behind the hook `gsl_interpolant`; stay: `GMRFLibSpline` (now with the numerics), `CompatSplines` (INLACompat's spline of a prior's table, per backend), `gmrflib_logit`, `unique_additive`, `GMRFLIB_PROBABILITY_EPS` (R-INLA) | `NaturalInterpolant`, `SteffenInterpolant` (`interpolants.jl`), which ExactNumerics now takes too | compat |
| `tabulated_marginal.jl` | R-INLA's R marginal utilities (MIT) in R's arithmetic | stay | calls `r_splinefun`, `r_spline`, `r_seq`, `r_cumsum`, `r_mean`, `brent_minimize` → hooks; `r_seq_by` de minimis | compat |

### src/model/ (4)

`latent_gaussian_model.jl` (R-INLA; `compat_log_normalizing_constant`
calls `symmetric_eigen` → hook), `model_ini.jl` (R's 7-digit `cat`, de
minimis), `observations.jl`, `precision_structure.jl`: all stay. Owner:
compat.

### src/spde/ (12)

fmesher-derived (MPL-2.0, NOTICE), stay: `basis.jl`, `bspline.jl`
(`cholmod_crossprod`, borderline CHOLMOD), `fem.jl` (`weighted_gram`, 1-D in
the Matrix package's order, borderline), `fmesher_locator.jl`,
`mesh_generation.jl`, `meshes.jl`, `sphere.jl` (`r_row_norms`,
`r_square_root`: R's `^0.5` through the C library's `pow`, de minimis;
`r_mean`, `r_sum` → hooks), `split_lines.jl`. R-INLA (MIT), stay:
`frontend.jl`, `spde2.jl`, `spde3.jl`, `spde_result.jl` (R-INLA's R
constants with R's lgamma/log → `r_side_lgamma` hook). Owner: compat.

### src/criteria/ (2)

| file | provenance | destination | GPL-derived parts → fallback | owner |
|---|---|---|---|---|
| `criteria.jl` | R-INLA (DIC, WAIC, CPO/PIT) | stay | — | compat |
| `gcpo.jl` | R-INLA (`GMRFLib_gcpo_build`); `largest_indices` was **GSL** `gsl_sort_largest_index` | **done in 1d**: `largest_indices` removed, GCPO takes `top_indices` (`numerics/selection.jl`, the same specification, identical results, no hook) | — | compat |

### src/frontend/ (12)

All stay (the package's own front end, R-INLA's and inlabru's documented
APIs): `coxph.jl` (R's `seq`/`cut` semantics, de minimis), `deprecated.jl`,
`expressions.jl`, `factors.jl`, `formula.jl`, `inla.jl` (`libraries` field
and `note_missing_gsl` change in phase 1), `marginals.jl` (`hpd_interval` calls
`brent_minimize`), `models.jl`, `predictive.jl`, `rinla_names.jl`,
`sampling.jl`, `stack.jl`. Owner: lead.

### src/bru/ (12)

| file | provenance | destination | GPL-derived parts → fallback | owner |
|---|---|---|---|---|
| `components.jl` | own design (inlabru's documented components) | **split in 3** | `component_effect`'s INLACompat branch calls the hook `inlabru_marginal_transform` (r_arithmetic.jl) | bru |
| `iinla.jl` | own design | **split in 3**: inlabru's settings and rules moved to the companion (`ports/inlabru/iinla.jl`: `control_inla`, `RULES`, `state_order`, `line_weights`), behind the hooks `inlabru_control_inla`, `inlabru_rules`, `inlabru_state_order`, `inlabru_line_weights`, which `bru_optimizer`, `bru_newton`, `bru_state_order`, `bru_joint_mode`, `bru_theta_sd`, `bru_line_weights` and the final run call under INLACompat; `bru_max_iter`/`bru_fixed_point_tol` (inlabru's documented defaults) and the warm start (de minimis) stay | MIT methods: R-INLA's default settings, the model's order, the Laplace mode at θ̂, the Gaussian sds of θ, θ re-optimised in the final run, `1/sd²` | bru |
| `integration.jl` | fmesher's `fm_int` (MPL-2.0); its geometry types since in `geometry.jl` (own, MIT) | stay | `line_points`/`proto_points` R arithmetic via hooks | bru |
| `lgcp.jl` | own design (inlabru's `lgcp`, `cp`) | stay (audited in 3: `lgcp_sample` is the package's thinning, BRU_AUDIT.md) | — | bru |
| `line_search.jl` | **inlabru** `bru_line_search` (the INLACompat method was a translation; the generic one, also a translation, was replaced in 1a by `bru_exact_line_search`) | **moved in 3** to the companion (`ports/inlabru/line_search.jl`: `Inlabru.line_search`, with R's `optimize()` as `r_brent_fmin`); the core keeps `LineSearch` and the hook `inlabru_line_search` | `inlabru_line_search(::MITBackend)` = `exact_line_search` (`bru_exact_line_search`'s, on closures) | bru |
| `mappers.jl` | own design; its INLACompat branch is fmesher's bases (MPL), not inlabru | stay | — | bru |
| `model.jl` | own design | **split in 3**: inlabru's operations moved to the companion (`ports/inlabru/model.jl`: `taylor_predictor`, `taylor_offset`, `effect_derivative`, `latent_jacobian`, `stack_nodes`, `state_order`), behind the hooks `inlabru_taylor_predictor`, `inlabru_taylor_offset`, `inlabru_effect_derivative`, `inlabru_latent_jacobian`, `inlabru_stack_nodes`; `joint_mode_order`, `stack_predictor_nodes` and `latent_jacobian`'s INLACompat branch deleted; the stack model given its nodes (R-INLA's A representation) with `stack_links`, `stack_aux_data` and `rinla_term_ids` (own, R-INLA's conventions) and the pipe's chain rule (de minimis) stay | MIT methods: `offset + A u`, `η₀ - A u`, dual numbers, no stack (the linearisation's model); a compressed Poisson process as any aggregation (`inlabru_rules`) | bru |
| `observations.jl` | own design | stay | — | bru |
| `predict.jl` | own design; `summarise` followed inlabru's formulas closely | **audited and split in 3**: `summarise` rewritten from the definitions (moment estimators, textbook Monte Carlo errors; ExactNumerics' one-time change, EXACT_NUMERICS.md); inlabru's formulas moved to the companion (`ports/inlabru/predict.jl`: `summary_moments`), behind the hook `inlabru_summary_moments` | the moment estimators | bru |
| `r_aggregation.jl` | **inlabru** aggregation mappers in **R**'s arithmetic, **CHOLMOD** `r_spmatmul` | **split in 3**: the aggregation mappers (`r_block_*`, `r_aggregate`, `r_aggregation_jacobian`, `bru_compress_cp`'s predictor) moved to the companion (`ports/inlabru/r_aggregation.jl`: `aggregate`, `aggregation_jacobian`), behind the hooks `inlabru_aggregate`, `inlabru_aggregation_jacobian`; `r_spmatmul` stays (decision 2) | `aggregate`, `aggregation_jacobian` (own) | bru |
| `r_arithmetic.jl` | **R** (`r_pow`), **inlabru** (`r_marginal_transform`, `r_marginal_derivative`); own mechanism | **split in 3**: `r_pow`, `r_exp` … `r_atan`, `R_OPS` and the marginal mapper moved to the companion (`ports/inlabru/r_arithmetic.jl`: `Inlabru.R_OPS`, `r_pow`, `marginal_transform`, `marginal_derivative`; the C library through the companion's own `libm.jl`), behind the hooks `inlabru_predictor_ops`, `inlabru_marginal_transform`, `inlabru_marginal_derivative`; stay: `JULIA_OPS`, `predictor_ops`, `PREDICTOR_OPS`, `call_predictor`, `rmath_call` (hook) with `rmath_dist`/`rmath_family` | `JULIA_OPS`; `marginal_transform`, `marginal_derivative` | bru |
| `spatial_covariates.jl` | own design (inlabru's `eval_spatial`, `bru_fill_missing`) | stay (audited in 3: two messages reworded; `raster_cell` is terra's `cellFromXY` rule, de minimis, with a provenance comment) | — | bru |

## Outside src/ and ext/ (for the plan)

* `test/` loads GSL (`using GSL` in `runtests.jl`) and Rmath (through
  Distributions); `test/numerics/test_numerical_libraries.jl`,
  `test/inference/test_inla_optimizer.jl`, `test/criteria/test_criteria_pit.jl`,
  `test/frontend/test_families_m15_inla.jl`, `test/frontend/test_links_gaps_inla.jl`
  name GSL/Rmath directly. Test code that only runs GPL libraries is not
  distributed with the package's code; its parity tests move to the
  "with companion" run (PLAN).
* `test/reference/build_inla/` documents R-INLA's build (scripts; no GPL code
  copied). `data/` and `vignettes/` hold inlabru's example data and R
  companions that the plan's earlier decision already handles (GPL data
  written at render time).
