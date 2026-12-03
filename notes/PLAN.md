# Migration plan: GPL-derived code to INLACompatGPL

Phase 0 (this branch, `gpl-companion`) is done: the inventory
(`INVENTORY.md`), the design (`DESIGN.md`), the companion's skeleton
(`INLACompatGPL`: wrappers of R-INLA's Rmath, R's Rmath, GSL 2.8, R's fft and
the Arm routines; 80 tests, bit-for-bit parity checks opt-in), the JLL
(`jll`: the macOS arm64 build with GCC 16.2.0, bit for bit the official
binary's Rmath and libamath, and BinaryBuilder's builds for four more
platforms, bound as local artifacts). Then, on the decisions below: the
TAUCS notice, the MIT replacements ExactNumerics needs (`EXACT_NUMERICS.md`),
and the evidence for the licensing reports (`LICENSING_EVIDENCE.md`).

**Phase 1a is done** (2026-11-29, below): the hook layer, `ext/INLAGPLExt.jl`
in place of `INLAGSLExt` and `INLARmathExt`, the companion as a weak
dependency (`[sources]`), the two test runs, the one-time note, the 18 Rmath
goldens regenerated with the official program, and ExactNumerics switched to
the MIT replacements wherever that touches no file the compat or family agent
is editing.

**Phase 1b is done** (2026-11-30): GSL's log K₁ and Poisson distribution
function and R's splines, `optimize()` and `as.character()` digits are in the
companion's `ports/`, behind hooks with MIT fallbacks; the extension is a
directory, one file per area, and new hooks follow DESIGN's "Where hooks go".
Phase 3 (inlabru) can start: `brent_minimize` is a hook.

**rw2diid is bit for bit** (2026-11-30) with the companion: its φ table takes
R's `fft()` through the hook `rw2diid_eigenvalues` (ext/INLAGPLExt/rw2d.jl),
in R's complex arithmetic; INLACompat's rw2diid precision keeps R-INLA's graph
and arithmetic (`Qfunc_rw2diid`) and BYM2's constant. Without the companion
the eigenvalues are the closed-form cosines (fits to about 10⁻³ sd).
ExactNumerics' rw2diid fits are unchanged. Full suite: 12,425/12,425 with
the companion; standalone 12,002 pass, 362 broken, no failures.

**Phases 1c and 1d are done** (2026-11-30): GSL's SVD, symmetric eigensolver,
Cholesky and LU, the θ optimiser's memoryless BFGS, its line search and
robust regression, GSL's cubic and Steffen splines and heapsort index, and
glibc's quicksort as METIS uses it are in the companion's `ports/`, behind
hooks with MIT fallbacks; ExactNumerics takes the MIT splines and GCPO
`top_indices`.

**Phase 3 is done** (2026-11-30): the audit of `src/bru` against inlabru
and R (BRU_AUDIT.md) and the move of inlabru's operations to the
companion's `Inlabru` module, behind hooks whose MIT methods are the
generic bru path.

**INLACompat requires the companion** (owner's amendment of decision 3
below, 2026-11-30; done by gpl): without INLACompatGPL, `INLACompat()`
throws a `CompanionRequiredError` wherever a hook would take its MIT method
(and every fit at once), unless opted in with `INLACompat(fallbacks =
true)`, which warns once per session, or `inlacompat_fallbacks!(true)` for
the session (the standalone test run's harness). The policy is a
`ScopedValue` set from the numerics at the entry points (DESIGN, "Without
the companion"); ExactNumerics' entry points force the MIT methods and count
any hook reached (`EXACT_HOOK_CALLS`, zero at the end of the standalone
run); fits record `libraries.fallbacks`; `note_missing_gpl` is gone. The
vignettes load the companion (`vignettes/parity.jl`). Full suite (main
d8c2be7 merged): 14,146/14,146 with the companion; standalone 11,238 pass,
2,633 broken, 0 failures; docs clean.

The standalone run then lost its excuse: each INLACompat parity check holds
without the companion within a tolerance measured in that run (about ten
times the 90th percentile of the gaps, at least three times the largest;
`test/golden.jl`, the numerics guide's "How close without the companion"),
the checks of R-INLA's own path run with the companion only, and nine fits
whose posterior of θ the package's BFGS cannot reach as R-INLA does are
fitted but not compared (`STANDALONE_SKIP`). Full suite (main e0cddda
merged): 15,155/15,155 with the companion; standalone 14,188 pass, 69 broken,
0 failures; docs clean.

The moves follow, phase by phase, each by the owner of the files, on its own
branch from main, merged by the lead after the full suite (both runs below).
They start when the compat and family agents' current work has merged, and
touch one area at a time to keep conflicts small.

## Decisions (2026-11-29)

1. **ExactNumerics and the GPL-derived code it uses today** (`symmetric_eigen`,
   GSL's splines, `gsl_normal_quantile`, `brent_minimize`, the generic
   `bru_line_search`; INVENTORY, "The conflict"). *Lead:* replace them with
   MIT implementations written from the primary sources (LAPACK's
   eigensolver through LinearAlgebra, fresh splines, fresh Brent, a fresh
   line search for bru's ExactNumerics path): a one-time change, documented
   with a before/after snapshot. *Done in this round:* the replacements, in
   new files, not called yet; EXACT_NUMERICS.md measures the change.
2. **Sparse products in CHOLMOD's order** (`r_spmatmul`, `cholmod_crossprod`
   ×2, `weighted_gram` 1-D). *Lead:* keep in the core.
3. **The de minimis rule** (one-line formulas and natural loops stay, renamed).
   *Lead:* approved.
4. **METIS's tie order from glibc's qsort** (`sort_by_key!`, LGPL-2.1+ via
   GKlib and METIS's `libmetis/gklib.c`). *Lead:* to the companion, with
   Julia's sort as the core's fallback.
5. **Numerical Recipes code.** *Lead:* rewrite `beta_continued_fraction`
   from Abramowitz & Stegun and Lentz (done: `incomplete_beta_fraction`);
   replace `gmrflib_ghq` by the nodes and weights R-INLA uses, stored as
   numbers, for INLACompat's sizes (15, 19, 31, 51, 101), and Golub–Welsch
   for other sizes and for ExactNumerics (done: `gauss_hermite_rule`,
   `golub_welsch_hermite`; the fix of R-INLA bug 081,
   `fix/081-ghq-numerical-recipes`, proposes the same Golub–Welsch routine
   upstream, but INLACompat keeps R-INLA's exact values).
6. **TAUCS.** *Lead:* its notice in LICENSE (done, with README and the
   documentation's index; in NOTICE and the documentation's licence page
   since the release preparation).
7. **fmesher** (MPL-2.0): deferred, then decided (2026-12-02): the files stay
   MPL-2.0 inside the core, with headers and NOTICE (the owner's checklist,
   item 5).
8. **Repository layout.** *Lead:* `gpl/` moves to its own repository
   (GPL-3) before the core is registered; developed here until then.
9. **Docker for BinaryBuilder.** *Owner:* a new colima profile for
   BinaryBuilder only (done: profile `binarybuilder`; BinaryBuilder built
   all five platforms, `jll/README.md`).
10. **JLL publication.** *Owner:* a separate JLL repository with prebuilt
    artifacts (GCC 16.2.0 for macOS arm64, BinaryBuilder elsewhere), set up
    at release; local deployment until then.
11. **Upstream.** *Owner:* licensing reports (done: R-INLA bug 080,
    bfgs3/bfgs4 and the other GPL-derived files, and 081, ghq.c, with the
    fork's branches `fix/080-bfgs-gsl-derived-notice-removed` and
    `fix/081-ghq-numerical-recipes`; METIS's LGPL sort in libmetis;
    LICENSING_EVIDENCE.md has this side's evidence). Two corrections to phase 0's wording: R-INLA's
    `rinla/inst/COPYRIGHTS` still carries GSL's notice for bfgs3.c/.h and
    misses only bfgs4.c/.h (added 2021); GKlib documented its LGPL sort in
    May 2026 (KarypisLab/GKlib#30), so what remains is METIS's own
    `libmetis/gklib.c`, which expands the macro.
12. **R-INLA's other GPL-derived pieces** (from the licensing reports; INVENTORY, "R-INLA's
    GPL-derived files and our ports"): our ports are GPL-derived by the same
    chain. Recommended: replace the Durbin–Levinson recursion
    (`ar_coefficients`, `inla_pacf2phi`) by the textbook's in the core
    (written: `pacf_to_ar`, bit for bit both; no hook); keep `inla_lnchoose`
    and the log-gamma prior's INLACompat formula (de minimis); nothing of
    `integrator.c` is ported.

13. **The θ design of ExactNumerics with five or more hyperparameters**
    (CCD's fraction follows the eigenvectors, 8.5e-4 sds). *Lead:* accepted,
    with a deterministic sign convention (largest-magnitude component
    positive, the first on ties; eigenvalues increasing), documented.
14. **The bru line search under ExactNumerics** (1.9e-3 sds). *Lead:* the
    answer must not depend on the path: iterate to the fixed point
    (`fixed_point_tol` 1e-8 posterior sds, `max_iter` 100), so the old and
    new line searches agree to 8e-7 sds (EXACT_NUMERICS.md).
15. **AS 241 and GCPO's `largest_indices`.** *Lead:* write them from the
    paper and the specification (done: `normal_quantile`, `top_indices`,
    both identical to what they replace).

## Phases

| phase | area | owner | what | depends on | effort |
|---|---|---|---|---|---|
| 1a | hooks, extension, tests | gpl | **done**: the hooks in `numerical_libraries.jl` (kept under its name, to ease merges) dispatch on `MITBackend`/`GPLBackend` (`gpl_backend()`; `JuliaPort`, `gsl_source`, `rmath_source` remain as transition aliases); `ext/INLAGPLExt.jl` (today's GSL domain guards; R-INLA's Rmath from libinlacompatgpl, R's nmath from Rmath_jll for what R computes) replaces `INLAGSLExt` and `INLARmathExt`; GSL and Rmath left `[weakdeps]`, INLACompatGPL joined them with `[sources]` (also in the test target, which `Pkg.test` resolves); `INLA_TEST_GPL=false` runs the suite without the companion (failed checks in testsets that took an MIT fallback recorded as broken; `MIT_FALLBACK_CALLS`); `note_missing_gpl` (once per session); a new hook `rmath_pnchisq` (fmri's distribution function had gone through Distributions to Rmath_jll, so the official goldens showed it) and per-backend tables built from hooks (`PerBackend`, `gpl_cache_key`: one line each in `compat_logliks.jl`, `parameterised_links.jl`, `inla_link_tables.jl`); `numerical_libraries()` and `fit.libraries` are `(gpl, rinla_rmath)`; the 18 goldens made with `rmathjl` (the 16 of NOTES.md and the two `compat_latent_dmatern*`) regenerated with the official program; ExactNumerics switched (EXACT_NUMERICS.md, "Phase 1a"). Full suite (main 8718921 merged): 12,113/12,113 with the companion; standalone 11,458 pass, 609 broken, 0 failures | decisions 1, 8 | done |
| 1b | `src/numerics` | gpl | **done**: `gsl_bessel.jl` and `incomplete_gamma.jl` moved to the companion's `ports/` (their hooks into `numerical_libraries.jl`; MIT: SpecialFunctions' `besselkx`, Distributions' Poisson CDF); from `r_numerics.jl` the ports of R's splines, `optimize()` and `as.character()`'s digits to `ports/r_numerics.jl` behind the hooks `r_spline_coefficients`, `r_spline_eval`, `brent_minimize`, `r_character_value` (MIT: `fmm_splines.jl` from FMM's SPLINE/SEVAL and Hyman 1983, `brent_fmin`, 15 digits), `r_gammafn` now `rmath_gammafn`; the R one-liners stay; `ext/INLAGPLExt/r_numerics.jl`; every port bit for bit the code it replaces, each fallback tested against it (none is ExactNumerics', which is unchanged: 28 fits identical). Full suite: 12,135/12,135 with the companion; standalone 11,234 pass, 846 broken (609 before: parity checks that now meet the MIT fallbacks), 0 failures | 1a | done |
| 1c | `src/numerics/dense_linear_algebra.jl`, `src/inference` | compat | **done**: GSL's SVD, symmetric eigensolver, Cholesky and LU (with the BLAS loops they use and the C library's `hypot`) to `ports/dense_linear_algebra.jl`, the memoryless BFGS to `ports/inla_optimizer.jl`, Fletcher's line search and the robust regression to `ports/inla_linesearch.jl`; hooks `golub_reinsch_svd`, `symmetric_eigen`, `gsl_cholesky!`, `gsl_cholesky_solve!`, `gsl_lu_decomp!`, `gsl_lu_solve`, `gsl_lu_invert`, `bisquare_regression`, `bfgs_start`, `bfgs_step!`; R-INLA's driver stays. MIT fallbacks: LinearAlgebra; a memoryless BFGS (Nocedal & Wright §7.2) with a strong Wolfe line search (Algorithms 3.5–3.6, R-INLA's constants and stall fallback) in place of LineSearches.jl, which would add a dependency; IRLS bisquare. The remaining BLAS loops renamed (`fused_*`, `scaled_norm2`). ExactNumerics' `INLAOptimizer()` (never its default) takes the MIT iteration | 1a | done |
| 1d | `src/marginals`, `src/inference/designs.jl`, `src/criteria/gcpo.jl`, `src/gmrf/metis/gklib.jl` | compat | **done**: GSL's splines to `ports/splines.jl` behind `gsl_interpolant` (the numerics reach `GMRFLibSpline`, `spline_density` and `SplineINLADensity`; INLACompat-only tables per backend; `CompatSplines` for the table prior and the PC prior of H), `gsl_sort_index` to `ports/designs.jl`, `sort_by_key!`'s quicksort to `ports/gklib.jl` (decision 4); GCPO takes `top_indices`. ExactNumerics switched to `NaturalInterpolant`/`SteffenInterpolant`: θ summaries and CPO move by ≤ 2.4e-13 sds (EXACT_NUMERICS.md). Full suite (main be44158 merged): 13,217/13,217 with the companion; standalone 10,246 pass, 2,683 broken (the INLACompat checks that now meet the MIT optimiser's path), 0 failures | 1a | done |
| 1e | ExactNumerics | gpl, then compat and family | **mostly done in 1a**: `lapack_symmetric_eigen` (with the sign convention), `gauss_hermite_rule` (no NR code left), `normal_quantile`, `pacf_to_ar`, `brent_fmin` in `hpd_interval`, the bru line search and fixed-point criterion. The splines and `top_indices` followed in 1d, `incomplete_beta_fraction` in 2: ExactNumerics uses none of the listed code | 1b–1d (each with its move) | done |
| 2 | `src/likelihoods`, families' priors | family | call sites to the hooks (most already go through `gsl_*`/`rmath_*`); `rmath_*` now R-INLA's Rmath; standalone tolerances for the family goldens; `log_incomplete_beta` calls `incomplete_beta_fraction` (Numerical Recipes' `betacf` removed) | 1a; parallel with 1b–1d | 2–3 days |
| 3 | `src/bru` | bru | **done**: the audit (BRU_AUDIT.md): of the generic code only `summarise`'s formulas were a translation, rewritten from the definitions (ExactNumerics' one-time change of `predict`'s Monte Carlo errors, EXACT_NUMERICS.md), two messages reworded, `raster_cell` kept as de minimis with a provenance comment; the INLACompat code moved to `INLACompatGPL.Inlabru` (`ports/inlabru.jl`, `ports/inlabru/<file>.jl`, the companion's own `libm.jl`) behind 16 hooks `inlabru_*` next to their callers, whose MIT methods are the generic path (no stack, exact derivatives, the package's aggregation and line search, R-INLA's default settings), with `ext/INLAGPLExt/inlabru.jl`; `r_spmatmul` (decision 2), the stack model given its nodes and the predictor mechanism stay. The INLACompat (with the companion) and ExactNumerics snapshots of the inlabru path are identical (1,981,543 and 1,838,929 values). Full suite (main `f28b2cf` merged): 13,290/13,290 with the companion; standalone 12,830 pass, 407 broken (on `b038c27` 398 against main's 352: the inlabru goldens' bit-for-bit checks now meet the generic path, which lands within inlabru's stopping tolerance, 0 to 0.055 sds, and a plain test set checks), 0 failures | 1b | done |
| 4 | docs, licences, CI, publication | lead | these decisions, the documentation, CI jobs (with/without companion, companion tests); with the owner: repository split, JLL repository and publication (`jll/README.md`), registration (README and the numerics guide already say that INLACompat needs the companion). **Prepared** (gpl, 2026-11-30; nothing pushed): the CI workflows, written and not enabled (`.github/workflows-pending/`: the core with and without the companion, the docs, TagBot, CompatHelper; `.github/workflows-pending/`: the companion's tests on five platforms; the companion jobs wait for the repository variable `INLACOMPATGPL_JLL_PUBLISHED`), `ci/test_standalone.jl` (the run without the companion in an environment that never installs it, so it needs no artifacts); the JLL repository's layout (`jll/make_jll_repo.jl`; its dry run: wrapper, `Artifacts.toml` at the future release URLs, the five tarballs and `SHA256SUMS` to upload, checked by download from a local server); the split into the ecorecipes organisation's three repositories and their registration in EcorecipesRegistry, dry-run end to end (`dev/split_gpl.sh`, below) and the owner's checklist (below) | 1–3 | 2 days |

Total about 20–28 agent-days; with the compat, family and bru agents in
parallel after 1a, about two weeks.

New GPL-derived code after the phases follows the same pattern. R-INLA
coverage item 21 (gpl, 2026-12-01), control.inla's numerical interpolators
of the hyperparameters' marginals: the interpolators and their integrating
driver are R-INLA's own code (MIT, `src/inference/theta_interpolators.jl`);
the adaptive cubature R-INLA bundles (gmrflib/integrator.c, Steven G.
Johnson's, GPL-2+) and GSL's `gsl_sort_smallest_index` are ported in the
companion (`ports/cubature.jl`, `ports/designs.jl`) behind the hooks
`adapt_integrate` and `gsl_sort_smallest_index`, with GSL's LU through the
existing `gsl_lu_*`; MIT fallbacks: the package's cubature (QuadGK, Genz and
Malik's rule from their paper), the smallest by insertion, Gaussian
elimination. With the companion the interpolated marginals are R-INLA's bit
for bit (the cubature also bit for bit the C as the official binary compiles
it, on random integrands).

## Test strategy

* Every move is test-neutral with the companion: the full suite with
  `INLACompatGPL` loaded passes at today's tolerances (bit for bit where it
  is), before and after.
* The standalone run (`INLA_TEST_GPL=false`, no companion, opted in to the
  fallbacks for the session) proves the core is complete and MIT-only: all
  ExactNumerics tests unchanged (decision 1's
  one-time change was made in 1a, EXACT_NUMERICS.md), checks that no GPL
  package of ours is loaded and that ExactNumerics fits reach no hook, and
  INLACompat's parity checks within tolerances measured in that run (about
  ten times the largest gap; DESIGN, "Tests"), but for the few fits whose
  posterior of θ the package's BFGS leaves elsewhere (`STANDALONE_SKIP`,
  skipped and counted as broken). Phases 1a to 3 recorded every failing
  check of a testset that took an MIT fallback as broken; that excuse is
  gone, and the run is kept free of failures and errors.
* Each MIT fallback written to reproduce a port gets a test that compares it
  with the companion's port on many arguments (bit for bit, or the
  documented ulp distance).
* The companion's own tests run in CI; its parity checks
  (`INLACOMPATGPL_PARITY=1`) on the macOS arm64 machine with the references.
* Golden regeneration (1a): the 18 goldens made with Rmath.jl (`rmathjl`)
  were regenerated with the official program (`run_goldens.sh official`);
  with the companion they hold bit for bit.

## Risks

* **ExactNumerics changes** where no MIT implementation reproduces GSL's
  eigensolver or inlabru's line search (decision 1), measured in
  EXACT_NUMERICS.md: the last bits (≤ 3e-9 posterior sds) for up to four
  hyperparameters; with five or more, CCD's fractional factorial follows the
  eigenvectors' signs (8.5e-4 sds with six); bru fits move within the
  iteration's tolerance (up to 1.9e-3 sds). LAPACK's results also depend on
  the BLAS build, where the GSL port did not.
* **Parity without the companion** degrades from bit for bit to the
  optimiser's tolerance; many goldens need a relaxed path, which is work in
  every area (counted above).
* **Local artifacts.** Until the JLL is published (phase 4), its
  Artifacts.toml points at this machine's tarballs (`file://`), and the core's
  test target lists the companion: `Pkg.test` works only where those files
  exist, i.e. here. `ci/test_standalone.jl` runs the suite without the
  companion in an environment that never installs it, so the MIT run works
  anywhere; publication lifts the rest.
* **Platforms.** libinlacompatgpl is built for macOS (arm64: the parity
  build; x86_64), Linux (x86_64, aarch64; glibc) and Windows (x86_64).
  Outside macOS arm64 it is BinaryBuilder's build, correct but not R-INLA's
  bit for bit (last bits of a few nmath functions); the Windows DLL has not
  been run.
* **Concurrency.** R's fft keeps static state (calls serialised); GSL's error
  handler is global (turned off around each call under a lock, which
  serialises GSL calls in threaded fits; if that costs, turn it off once when
  no other user has installed a handler).
* **Conflicts with ongoing work.** The compat and family agents are editing
  `src/` now; the moves wait for their merges and go area by area.
* **Licence judgement.** The borderline calls (INVENTORY) are engineering
  judgements, not legal advice; the owner may want them reviewed, especially
  Numerical Recipes and the de minimis rule.
* **Repository and registration** (decision 8): the core's tree would carry
  `gpl/` (hence the split before registration). General reserves `_jll`
  names for Yggdrasil's packages and admits no unregistered dependencies, so a
  JLL built outside Yggdrasil keeps the companion out of General (checklist,
  item 2).
* **Dependency versions.** The repository commits no manifest: CI and users
  resolve the newest compatible versions. The split's dry run resolved afresh
  (newer DataFrames, ForwardDiff, ...) and its parity suite still passed, but
  a dependency release can move an MIT fallback's last bits (standalone
  tolerances) or, through Distributions/SpecialFunctions, a code path.

## What changes for users

* INLACompat reproduces R-INLA and inlabru bit for bit only with
  `using INLACompatGPL` (GPL-3.0-or-later). Without it, INLACompat throws a
  `CompanionRequiredError`; `INLACompat(fallbacks = true)` (or
  `inlacompat_fallbacks!(true)` for the session) runs on MIT fallbacks
  instead, agrees with R only approximately, and warns once per session.
* With it, R-INLA's Rmath is the official binary's own build
  (libinlacompatgpl), not Rmath_jll's: the Rmath-dependent results (quantile
  and robit links, censored beta, sn link, fmri, dmatern) match the official
  binary rather than the `rmathjl` rebuild.
* `using GSL` no longer changes INLACompat (`INLAGSLExt` is gone), and
  `using Rmath` neither (`INLARmathExt` is gone): the package no longer calls
  Rmath.jl itself (Distributions.jl's functions, some of the MIT fallbacks,
  still use it).
* `numerical_libraries()` is `(gpl = …, rinla_rmath = …)` instead of
  `(gsl = …, rmath = …)`, and an INLACompat fit's `libraries` adds
  `fallbacks`.
* ExactNumerics, the default, needs nothing new; it changes once (decision
  1; EXACT_NUMERICS.md): in the last bits for most models, by up to 1e-3
  posterior sds for models with five or more hyperparameters (the CCD
  design's fraction) and for non-linear inlabru fits, which now iterate to
  their fixed point (`fixed_point_tol`, more INLA runs: 4 → 6, 7 → 34 in
  the measured models; `max_iter` defaults to 100 under ExactNumerics).
* Installation from EcorecipesRegistry once published (phase 4, below:
  `Pkg.add("INLACompatGPL")`); until then `Pkg.develop(path =
  "INLACompatGPL.jl")`, the library's artifacts being local tarballs
  (`jll/build_local.sh` builds the macOS arm64 parity library,
  `jll/build_tarballs.jl` the others).

## Phase 4: the owner's checklist

The owner's decision (2026-11-30): route (b), in the ecorecipes
organisation. The three packages are its repositories
`ecorecipes/IntegratedNestedLaplaceApproximation.jl` (MIT),
`ecorecipes/INLACompatGPL.jl` (GPL-3.0-or-later) and
`ecorecipes/INLACompatGPL_jll.jl` (the JLL, whose release
`INLACompatGPL-v0.1.0+0` holds the five tarballs, the macOS arm64 one built
with GCC 16.2.0), registered in
[EcorecipesRegistry](https://github.com/ecorecipes/EcorecipesRegistry). Users
install with

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/ecorecipes/EcorecipesRegistry.git")
Pkg.add("IntegratedNestedLaplaceApproximation")
Pkg.add("INLACompatGPL")          # for INLACompat's parity with R-INLA
```

Prepared and checked here (2026-11-30); nothing has been pushed, uploaded or
registered.

**The split and the registration, dry run** (in a local workspace):

* `dev/split_gpl.sh <workspace> --local --check --register` makes the three
  repositories as sibling checkouts named as the GitHub repositories, the
  layout EcorecipesRegistry's `scripts/sync_registry.jl` reads:
  INLACompatGPL_jll.jl (`make_jll_repo.jl`'s layout, its release assets in
  `release/INLACompatGPL-v0.1.0+0/`, outside git), INLACompatGPL.jl (`gpl/`
  with its history, 38 commits, the package moved to the repository's root
  by `git filter-repo`, gpl/'s notes in `notes/`, `jll/` and `measure/`
  beside it) and the core (531 commits, without `gpl/`). `--local` points
  the `[sources]` entries at the workspace's repositories (without it, at
  ecorecipes'); `--check` then ran the companion's tests (116/116, the
  package at the root) and three of the core's test files with the
  companion (192/192, the companion and its JLL by URL) and without it (140
  pass, 8 broken); `--register` adds one commit to each: the versions to
  register and no `[sources]` entries for the three packages.
* `julia +1.13 scripts/sync_registry.jl <workspace>` in a scratch clone of
  the registry indexed the three (0.1.0 each) and validated them; merged
  with the 56 packages already there, all 59 validate.
* In a fresh depot of its own (A), with the registry's `repo` URLs pointed
  at the workspace and the release assets served over HTTP: INLACompatGPL
  and its JLL installed from the registry, the JLL's artifact downloaded
  from the release URL and checked, and the companion's tests passed
  (116/116). In a fresh depot stacked on the usual ones (B, to reuse their
  packages and compiled caches): the core and the companion installed from
  the registry, and an INLACompat fit (poisson_iid_rw1) was R-INLA's golden
  bit for bit (10/10 checks), `fit.libraries = (gpl = true, rinla_rmath =
  true, fallbacks = false)`.

What `sync_registry.jl` needs, which the split's `--register` provides:

* each package's `Project.toml` at its repository's root (it writes no
  `subdir`): hence the companion at INLACompatGPL.jl's root;
* versions without pre-release or build parts: it registers 0.1.0-DEV as
  0.1.0 (the core's version is set to 0.1.0 so that the registered tree says
  so), and it writes the version as the range of `Deps.toml` and
  `Compat.toml`, where the JLL's 0.1.0+0 is not a range and Pkg then fails
  to load the registry: the JLL is registered as 0.1.0 (or the script keys
  those files by major.minor.patch: the draft patch below);
* the state to register committed (the tree hash is `HEAD^{tree}`);
* no `[sources]` entries for registered packages: Pkg reads them only for
  path-tracked packages and test environments, and after registration the
  companion and the JLL come from the registry (which the pending CI adds);
  the vignettes keep their path to the core, the companion's tests theirs to
  the companion;
* Julia 1.13 (as its usage line says): its validation calls
  `Pkg.Registry.registry_info(registry, entry)`, which Pkg 1.12 lacks;
* the whole workspace: it rewrites `Registry.toml` from the packages it
  finds, so the three must sit beside the registry's other 56.

A draft patch of the script, for the owner to apply or not
(kept with the dry run, not pushed): `Deps.toml` and
`Compat.toml` keyed by major.minor.patch, so that a JLL keeps its build
suffix in `Versions.toml`; an optional `scripts/subdirs.toml` mapping a
repository to its package's subdirectory (`subdir` in `Package.toml`, the
subdirectory's tree hash); and Pkg 1.12's `registry_info` where 1.13's is
missing. Checked on a workspace with the JLL at 0.1.0+0 and the companion in
a subdirectory: synced and validated with Julia 1.12 and 1.13, and Pkg
installed both from the registry.

**Superseded by the release script (2026-12-02).** The core and
the companion are published from fresh root commits, so `dev/release/make_release.jl`
takes the place of `dev/split_gpl.sh`, which kept the history: `build <commit>`
makes the three repositories beside the development repository, one root
commit each;
`sync` runs EcorecipesRegistry's own `sync_registry.jl` (the owner's
decision, 2026-12-02) in a scratch workspace of the registry's clone and
the three, and checks their entries (the JLL at version 0.1.0, without a
build suffix, which that script cannot register); `check` is the dry run
in a fresh depot; and the checklist rendered from
`dev/release/CHECKLIST.md` is the owner's publication, step by step.

**The owner's steps:**

1. **Repositories, the JLL's release and the registration**: as the
   release's checklist (`dev/release/CHECKLIST.md`) lists them (`gh repo create`, the settings,
   the JLL's push and release assets, the registry's push, the companion's
   and the core's pushes, the first CI runs, TagBot's v0.1.0).
2. (merged into 1)
3. (merged into 1)
4. **History.** Decided (2026-12-02): the core and the companion
   are published from fresh root commits of their current trees; the
   development history stays in the owner's private repository. The release
   preparation makes them (its part 2).
5. **fmesher's MPL-2.0.** Decided (2026-12-02): the fmesher-derived files stay
   under MPL-2.0 inside the MIT core. Done in the release preparation: an
   MPL-2.0 header on each of the 39 files NOTICE lists, `LICENSES/MPL-2.0.txt`,
   LICENSE's exception, and the README's and the documentation's licence
   sections (`Polygon`, `Polyline` and `MultiPoint`, the package's own, moved
   from `bru/integration.jl` to `bru/geometry.jl`, MIT).
6. **CI.** Written in the release preparation (`.github/workflows/`,
   `.github/workflows/`; README there): the standalone suite on macOS
   arm64, Linux and Windows (the last two `continue-on-error` until they
   pass: INLACompat's checks without the companion call the platform's
   libm), the parity suite on hosted macOS arm64 (`macos-26`), the
   documentation built and deployed (`deploydocs`), TagBot (daily, with
   `registry: ecorecipes/EcorecipesRegistry`) and CompatHelper (General and
   EcorecipesRegistry). The owner: the `DOCUMENTER_KEY` deploy key and
   secret, Pages from `gh-pages`, read-and-write workflow permissions, and
   the registry pushed before the repositories. Bit for bit holds on the
   reference machine (macOS 27.2.1, Apple M1 Max); if the hosted arm64 image
   does not reproduce the goldens, a self-hosted runner there.
7. **After the split, by hand:** 33 files of the core still mention `gpl/`
   (comments in `src/`, `ext/` and `test/`, docs' development notes); 34 of
   the companion's, mostly its notes, whose `gpl/…` paths are now the
   repository's root (the README says so).
8. **General, optionally and later.** General reserves `_jll` names for
   Yggdrasil's packages and a package in General cannot depend on one
   outside it, so registering there needs the JLL from Yggdrasil or no JLL
   (`jll/README.md`, routes 1 and 3). General's LLM policy (its README:
   "Is there any policy regarding the use of LLMs in registered packages?"):
   disclose substantial contributions of a generative AI tool in the README,
   with a human maintainer who understands the code; concise READMEs; tests
   in CI with coverage; docs built in CI.
9. **Upstream licensing reports** (R-INLA bug 080, its COPYRIGHTS for
   bfgs4, and METIS's gklib.c): the owner files them.
10. **Housekeeping.** The colima profile `binarybuilder` (stopped) can go
    when no more BinaryBuilder builds are needed, and the dry runs' local
    directories with it (the three repositories' workspace, the scratch
    registry and the install scripts, the split and the JLL's repository).
