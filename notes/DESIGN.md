# Design: the MIT core and its GPL companion

Owner's decision (2026-11-29): everything GPL-derived leaves the core — the
compiled C (R's nmath, R's fft, GSL) and the pure-Julia GSL-, R- and
inlabru-derived code — into an optional companion package, with the C built
as a JLL. INLACompat reaches R's last bits only with the companion loaded;
without it INLACompat refuses, unless opted in to MIT implementations
(amendment of 2026-11-30, below). ExactNumerics needs nothing from the
companion. This note fixes the architecture;
`INVENTORY.md` lists what moves and `PLAN.md` how.

## Packages

| package | where | licence | depends on |
|---|---|---|---|
| `IntegratedNestedLaplaceApproximation` (the core) | repository root | MIT, its fmesher-derived files MPL-2.0 (its NOTICE) | (as today) − GSL, Rmath weak deps + `INLACompatGPL` weak dep |
| `INLACompatGPL` (the companion) | `INLACompatGPL.jl` | GPL-3.0-or-later | `GSL_jll`, `Rmath_jll`, `INLACompatGPL_jll`, `Libdl` |
| `INLACompatGPL_jll` | `INLACompatGPL_jll.jl` (built by `jll`) | wrapper MIT, library GPL-2.0-or-later | `JLLWrappers` |

```
IntegratedNestedLaplaceApproximation ──(weak)──▶ INLACompatGPL ──▶ INLACompatGPL_jll  (libinlacompatgpl)
        └── ext/INLAGPLExt/ (loaded when both are)          ├──▶ GSL_jll           (GSL 2.8)
                                                             └──▶ Rmath_jll         (R's nmath, R-session builds)
```

**The companion does not depend on the core.** It is a library of kernels on
plain data (numbers, vectors, matrices, sparse matrices, closures): the
GSL/R/inlabru ports and the compiled libraries. The core's extension is the
only place where the core's types meet it. This avoids an extension whose
trigger depends on its parent (a load/precompile cycle), lets the companion be
tested on its own against GSL and R (`jll/verify_parity.jl`), and keeps
the boundary between MIT and GPL code a package boundary.

Name: **INLACompatGPL** — it is INLACompat's GPL part, short, and says its
licence; its JLL is `INLACompatGPL_jll` (BinaryBuilder's UUID for that name)
and its library `libinlacompatgpl`. Considered: `IntegratedNestedLaplaceApproximationGPL`
(mirrors the core's name, but long, and its JLL longer), `RINLAParity`
(hides the licence, which is the point).

## Hooks

The core calls every capability that moves through a hook: a function with
an MIT method and a GPL method, chosen by a backend type. This generalises
`numerical_libraries.jl` (`JuliaPort`/`GSLLibrary`/`RmathLibrary`,
`gsl_source()`, `rmath_source()`), which already worked this way for GSL and
Rmath. Phase 1a implemented it there, keeping the file's name (other
branches edit it), with `JuliaPort`, `gsl_source` and `rmath_source` as
transition aliases of `MITBackend` and `gpl_backend`, and
`GPL_RINLA_RMATH`, which says whether the companion's `libinlacompatgpl`
exists for the platform.

```julia
# core, src/numerics/numerical_libraries.jl
struct MITBackend end            # the core's own implementations
struct GPLBackend end            # INLACompatGPL, through ext/INLAGPLExt/
const GPL_LOADED = Ref(false)
const MIT_FALLBACK_CALLS = Threads.Atomic{Int}(0)   # MIT answers given (for the standalone tests)
gpl_backend() = GPL_LOADED[] ? GPLBackend() : (Threads.atomic_add!(MIT_FALLBACK_CALLS, 1); MITBackend())

gsl_cdf_poisson_P(k::Integer, μ::Float64) = gsl_cdf_poisson_P(gpl_backend(), k, μ)
gsl_cdf_poisson_P(::MITBackend, k, μ) = cdf(Poisson(μ), k)          # MIT fallback

# ext/INLAGPLExt/gsl.jl (MIT glue; the extension is the only code that names both packages)
INLA.gsl_cdf_poisson_P(::INLA.GPLBackend, k, μ) = INLACompatGPL.GSL.cdf_poisson_P(UInt32(k), μ)
```

Rules:

* The core defines only `MITBackend` methods; `INLAGPLExt` defines only
  `GPLBackend` methods. No method is defined twice, so nothing depends on
  load order and no method is overwritten (which precompilation forbids).
* Tables built from hooks and kept for the process are kept per backend
  (`PerBackend{T}(f)` in place of `OncePerProcess{T}(f)`, `gpl_cache_key()`
  in a cache's key; 1a: bell's Lambert W table, the gamma quantile link's
  splines, the link tables), so that a table built with the MIT functions is
  not used after `using INLACompatGPL`, and every use counts as an MIT
  answer in the standalone tests.
* Where hooks go (so that agents adding hooks do not all edit one file): the
  backends and the library hooks (GSL, R-INLA's Rmath, R's nmath) live in
  `src/numerics/numerical_libraries.jl`; any other hook is defined next to
  the code that calls it, in `src/<dir>/<file>.jl` (docstring, the method
  that calls `gpl_backend()`, the `MITBackend` method), its `GPLBackend`
  methods in `ext/INLAGPLExt/<file>.jl` and the GPL code they call in
  `src/ports/<file>.jl`, each new file with one line in
  the sorted include list of `ext/INLAGPLExt/INLAGPLExt.jl` and
  `src/INLACompatGPL.jl`. Parity tests go in the area's
  own test file (`TEST_GPL && @testset ...`, the hook against the companion's
  code, bit for bit), not in `test/numerics/test_numerical_libraries.jl`.
  A hook is called only under INLACompat: code that both numerics run calls
  the hook under `INLACompat` and the MIT function under `ExactNumerics`.
* Hooks take plain data. A hook whose INLACompat code needs the core's
  structures (the bru model, the linearisation) is split: the core collects
  plain arrays and closures and calls a kernel (`Inlabru.line_search(nonlinear,
  linear, u0, u1, weights; options...)`, `Inlabru.offset(η0, A, u, blocks)`).
* ExactNumerics never reaches a hook (today's rule for `gsl_*`/`rmath_*`;
  the core's `docs/src/design.md`, "The GPL companion"), so its results cannot depend on the companion. Code that both
  modes use and that is GPL-derived today must first get an MIT
  implementation in the core (INVENTORY, "The conflict with ExactNumerics";
  PLAN.md, decision 1).
* `gpl_backend()` is read per call today, a small dynamic dispatch. If that
  shows in profiles, phase 1 can make `INLACompat` carry its backend
  (`INLACompat() = INLACompat(gpl_backend())`, a type parameter), so that a
  fit's backend is fixed when it starts and dispatch is static.

The hooks, by capability (INVENTORY gives every function):

| capability | hooks (today's names) | companion | MIT fallback | numerics |
|---|---|---|---|---|
| GSL's special functions and distributions | `gsl_sf_lngamma`, `gsl_cdf_{gamma_P,gamma_Qinv,binomial_P,negative_binomial_P/Q,poisson_P/Q,tdist_P/Q,ugaussian_Pinv}`, `gsl_ran_{poisson,negative_binomial,beta}_pdf`, `gsl_ran_dirichlet_lnpdf`, `gsl_lnfact`, `gsl_sf_lambert_W0`, `gsl_sf_psi`, `gsl_sf_psi_1`, `gsl_bessel_lnK1` | `INLACompatGPL.GSL` (GSL_jll, handler off) with today's domain guards | Distributions, SpecialFunctions; an AS 241 written from Wichura (1988) for the normal quantile | INLACompat |
| R-INLA's Rmath (what its C computes) | `rmath_{qbeta,qgamma,pt,dt,pnorm,dnorm,pbeta,gammafn,bessel_k,bessel_i_scaled}` | `INLACompatGPL.Rmath` (libinlacompatgpl: the official binary's Rmath bit for bit on macOS arm64, where Rmath_jll differs for 0.06–7.5% of arguments) | Distributions, SpecialFunctions | INLACompat |
| R's own computations (what R-INLA's and inlabru's R code computes) | `rmath_lgammafn`/`r_side_lgamma`, `rmath_call` (mapper arithmetic), `rw2diid_eigenvalues` (rw2diid's φ table: R's `fft()`, done) | `INLACompatGPL.RSession` (Rmath_jll), `INLACompatGPL.r_fft` | SpecialFunctions, Distributions; FFT-free closed-form eigenvalues | INLACompat |
| R's arithmetic and numerics | `inlabru_predictor_ops` (R's `^` and the C library's functions, `Inlabru.R_OPS`; phase 3), `r_spline_coefficients`, `r_spline_eval`, `brent_minimize`, `r_character_value`, `rmath_gammafn` (phase 1b); the R one-liners (`r_seq`, `r_mean`, `r_cumsum`, `r_sum`) stay in the core | ports from `r_numerics.jl`, `r_arithmetic.jl` | `JULIA_OPS`; MIT splines; Brent from netlib `fmin.f`; plain sums | INLACompat (ExactNumerics: `brent_fmin` and its own splines, decision 1) |
| dense linear algebra in GSL's arrangement | `symmetric_eigen`, `golub_reinsch_svd(_qr)`, `gsl_cholesky!`/`_solve!`, `gsl_lu_*` | GSL ports from `dense_linear_algebra.jl` | `LinearAlgebra` (`eigen`, `svd`, `cholesky`, `lu`); ExactNumerics uses LAPACK's eigensolver directly (`lapack_symmetric_eigen`, decision 1) | INLACompat (eigen: both) |
| R-INLA's optimiser internals | the BFGS iteration and line search behind `INLAOptimizer`, robust regression | `vector_bfgs2`/bfgs3 ports, Fletcher line search, `gsl_multifit_robust` | an MIT memoryless BFGS (Nocedal & Wright §7.2) with LineSearches.jl's Hager–Zhang; IRLS bisquare from the papers. R-INLA's driver (smart directions, schedule, Hessian) stays in the core | INLACompat |
| splines of R-INLA's densities | `NaturalCubicSpline`, `SteffenSpline` behind `GMRFLibSpline` | GSL `cspline`/`steffen` ports | MIT natural and Steffen splines | both (decision 1) |
| sorting with a library's tie order | `gsl_sort_index`; METIS's `sort_by_key!` (LGPL) | ports | `sortperm`; a stable sort | INLACompat |
| R-INLA's numerical interpolators of the hyperparameters' marginals (control.inla's `ccdintegrate`, `nearest`, `linear`, `quadratic`, `weighted.distance`) | `adapt_integrate` (integrator.c's cubature), `gsl_sort_smallest_index`; GSL's LU through `gsl_lu_*` | `Cubature.adapt_integrate`, `GSLSort.smallest_index` | the package's cubature (QuadGK; Genz and Malik's rule), the smallest by insertion, Gaussian elimination | INLACompat (ExactNumerics: the fallbacks, decision 1) |
| inlabru's INLACompat path | phase 3: `inlabru_marginal_transform`, `inlabru_marginal_derivative`, `inlabru_aggregate`, `inlabru_aggregation_jacobian`, `inlabru_taylor_predictor`, `inlabru_taylor_offset`, `inlabru_effect_derivative`, `inlabru_latent_jacobian`, `inlabru_stack_nodes`, `inlabru_line_search`, `inlabru_control_inla`, `inlabru_state_order`, `inlabru_rules`, `inlabru_line_weights`, `inlabru_summary_moments` (src/bru; `r_spmatmul` stays, decision 2) | `INLACompatGPL.Inlabru` kernels on arrays and closures (`ext/INLAGPLExt/inlabru.jl` adapts the core's types) | the generic bru path: exact derivatives, the core's aggregation and arithmetic, no stack, R-INLA's default settings, the package's line search (decision 1), with inlabru's stopping rule | INLACompat |

## Activation

* Core `Project.toml`: `[weakdeps] INLACompatGPL = "975ef66f-575c-4a15-9f75-b4dedba243b7"`,
  `[sources] INLACompatGPL = {path = "INLACompatGPL.jl"}` (until it is
  registered), `[extensions] INLAGPLExt = "INLACompatGPL"`; GSL and Rmath
  left `[weakdeps]`, and `INLAGSLExt` and `INLARmathExt` were deleted in the
  same commit, so no two extensions ever define the same method.
* `ext/INLAGPLExt/` (MIT: it calls the companion and copies nothing; one file per area) defines
  the `GPLBackend` methods and, in `__init__`, sets `GPL_LOADED[] = true`.
  If `libinlacompatgpl` has no artifact for the platform
  (`INLACompatGPL.is_available()` false), the R-INLA-Rmath hooks use
  `RSession` (Rmath_jll, today's behaviour) and say so once.
* Users: `using IntegratedNestedLaplaceApproximation, INLACompatGPL`.
  `numerical_libraries()` reports `(gpl, rinla_rmath)`: whether the
  companion is loaded, and whether its R-INLA Rmath is the platform's
  `libinlacompatgpl`; an INLACompat fit's `libraries` adds `fallbacks`,
  whether it took the MIT methods; the fit's display says "INLACompat with
  INLACompatGPL" or "without".

Sketch (phase 1; phase 1a's `ext/INLAGPLExt/` has the GSL and Rmath part):

```julia
module INLAGPLExt
using INLACompatGPL: INLACompatGPL, GSL, Rmath, RSession
using IntegratedNestedLaplaceApproximation: IntegratedNestedLaplaceApproximation as INLA, GPLBackend
INLA.gsl_sf_lngamma(::GPLBackend, x::Float64) = x > 0 && isfinite(x) ? GSL.sf_lngamma(x) : INLA.gsl_sf_lngamma(INLA.MITBackend(), x)
INLA.rmath_qgamma(::GPLBackend, p, a, lower) = Rmath.qgamma(p, a, 1.0, lower, false)
INLA.rmath_call(::GPLBackend, ::Val{name}, args...) where {name} = RSession.call(name, args...)
INLA.symmetric_eigen(::GPLBackend, A, numerics) = INLACompatGPL.symmetric_eigen(A, numerics isa INLA.INLACompat)
# ...
__init__() = (INLA.GPL_LOADED[] = true; nothing)
end
```

## Without the companion

**Amendment (owner, 2026-11-30): INLACompat requires the companion by
default**, so that nobody gets non-parity results by accident (it amends
PLAN.md's decision 3).

* **Refusal.** Every hook takes its backend from `gpl_backend()`: the
  `GPLBackend` once the companion is loaded; otherwise the MIT method only
  where it is allowed, and else a `CompanionRequiredError` ("INLACompat
  reproduces R-INLA only with the companion package INLACompatGPL ... `using
  INLACompatGPL`, or ... `INLACompat(fallbacks = true)`"). The check sits
  where fallbacks happen, so no path takes one silently: a fit, a
  lower-level function, R-INLA's marginal utilities, inlabru's line search.
  The fitting functions also check at once, before any work. Computations
  that reach no hook (fmesher's, MPL-2.0) run under INLACompat without the
  companion.
* **Opt-in.** `INLACompat(fallbacks = true)` (a field, default `false`,
  stored behind `Base.inferencebarrier`: a constant `INLACompat(false)` would
  be propagated through every call of a fit, and inference would not end; a
  type parameter instead made every `::INLACompat` signature abstract and
  doubled a fit's compile time) lets a computation take the MIT methods; the first MIT answer of the session
  warns that results agree with R-INLA only approximately; with the
  companion loaded the flag changes nothing. The policy travels in a
  `ScopedValue` (`HOOK_SCOPE`), set from the numerics by `with_numerics` at
  the entry points (`inla`, `bru`, `lgcp`, `theta_posterior`,
  `find_theta_mode`, `laplace`, `latent_posterior`, `inla_result`,
  `posterior_sample`, `generate`/`predict`, a fit's marginals), so that it
  holds for the `INLACompat()` objects made deep inside; hooks given the
  numerics object also read its flag. Objects made with the MIT methods keep
  them: R's splines record their backend, and a fit's `TabulatedMarginal`s
  run `mode`, `hpd_interval` and `transform_marginal` with it. For functions not given
  the numerics, `inlacompat_fallbacks!(true)` opts in for the session (the
  test suite's standalone run does). A fit records whether it took MIT
  methods (`fit.libraries.fallbacks`).
* **The fallbacks** themselves: R-INLA's θ optimiser's iteration as a
  memoryless BFGS with a strong Wolfe line search (Nocedal & Wright) instead
  of R-INLA's GSL BFGS, SpecialFunctions and Distributions instead of GSL and
  Rmath, LinearAlgebra instead of GSL's eigen/SVD/Cholesky/LU, Julia's
  arithmetic and the generic (linearised, exactly differentiated) inlabru
  path instead of inlabru's R arithmetic, forward differences and line
  search. R-INLA's own algorithms (its Laplace engine on the TAUCS port, its
  designs, densities, VB correction, priors, likelihoods, AOR exp/log) are
  MIT and stay, so INLACompat keeps R-INLA's method; what it loses is the
  last bits and, through the optimiser, the path: θ* agrees with R-INLA to
  the optimiser's tolerance and summaries to a small fraction of a posterior
  sd instead of bit for bit.
* This replaced phase 1a's one-time note (`note_missing_gpl`), which let
  INLACompat run on the fallbacks by default.

## ExactNumerics

Calls no hook. Its entry points set the policy `:exact`, under which a hook
reached anyway takes the MIT method and is counted (`EXACT_HOOK_CALLS`, which
the standalone run checks is zero at its end), so that ExactNumerics never
needs the opt-in. Where it uses GPL-derived or Numerical Recipes code today
(`symmetric_eigen`, the GSL splines, `brent_minimize`, the generic
`bru_line_search`, `gmrflib_ghq`, `beta_continued_fraction`,
`largest_indices`, `ar_coefficients`, the GSL BLAS loops, rarely
`gsl_normal_quantile`), the core gets MIT implementations written from the
primary sources (decisions 1 and 5): LAPACK's eigensolver, fresh natural and
Steffen splines, netlib's Brent, a line search from inlabru's published
method, Golub–Welsch Gauss–Hermite rules, the incomplete beta's continued
fraction from Abramowitz & Stegun with Lentz's algorithm. ExactNumerics
changes once, documented with a before/after snapshot (EXACT_NUMERICS.md).
The Gauss–Hermite rules are no hook either: INLACompat takes R-INLA's
nodes and weights for its sizes from a table of numbers in the core, so it
keeps its parity there without the companion.

## Tests

* The core's test target lists the companion (`[extras]`, `[targets]`), and
  `Pkg.test` finds it through the core's `[sources]` entry (and the JLL
  through the companion's), as phase 1a checked.
* Run 1, **with the companion** (`Pkg.test()`, the default): `runtests.jl`
  loads it, every parity test keeps its present tolerance (bit for bit where
  it is bit for bit today).
* Run 2, **standalone** (`INLA_TEST_GPL=false`, `ci/test_standalone.jl`):
  the companion is not loaded, and the suite opts in to the fallbacks for the
  session (`inlacompat_fallbacks!(true)`), so its INLACompat checks run
  approximately. Each parity check is R-INLA's bit for bit with the
  companion and, without it, within a tolerance measured in this run, about
  ten times the largest gap seen (`parity(tol, standalone)` and the helpers
  of `test/golden.jl`; `INLA_PARITY_LOG=<file>` records every gap, and
  `INLA_PARITY_MEASURE=true` lifts the tolerances so that one run measures
  them all). Checks of R-INLA's own path (its optimiser's evaluations, GSL's
  eigenvectors and the θ design laid along them, METIS's tie order) run with
  the companion only (`TEST_GPL && @test`); without it, log π̃ is compared
  at R-INLA's configurations, the skewness scales along R-INLA's
  eigenvectors, and the marginals' modes apart from the other summaries (a
  marginal with a flat top moves its mode far). The fits whose standalone
  answer cannot be compared with R-INLA's (`STANDALONE_SKIP`: a bimodal or a
  flat posterior of θ, where the package's BFGS stops elsewhere) skip their
  parity checks, counted as broken. Every other failure is a failure: the
  `StandaloneTestSet` of phases 1a to 3, which excused every failing check
  of a testset that reached an MIT fallback, is gone. The core counts the
  MIT answers its hooks give (`MIT_FALLBACK_CALLS`, per test file in the
  timings, `INLA_TEST_TIMINGS`), and the checks of this run itself
  (`test/numerics/test_numerical_libraries.jl`: no extension loaded, the
  hooks give the MIT functions, INLACompat's refusal without the opt-in, the
  warning once with it, and ExactNumerics fits of several families reaching
  no hook) use `Test.DefaultTestSet` explicitly. ExactNumerics reaches no
  hook (`EXACT_HOOK_CALLS` is zero at the end of both runs), so its tests run
  unchanged in both runs.
* Phase 1a's results (main 8718921 merged): with the companion 12,113 of
  12,113 checks pass; standalone 11,458 pass and 609 are broken (front end
  512, model criteria 41, likelihoods 33, θ level 18, inlabru 5), with no
  failure or error. Phase 1b's: 12,135 of 12,135; standalone 11,234 pass and
  846 broken (the R splines, `optimize()`, log K₁ and Poisson parity checks
  now meet MIT fallbacks), with no failure or error. Phases 1c and 1d's
  (main be44158 merged): 13,217 of 13,217; standalone 10,246 pass and 2,683
  broken (every INLACompat fit now takes the MIT optimiser's path, so its
  bit-for-bit checks are excused), with no failure or error. INLACompat
  requiring the companion (main d8c2be7 merged): 14,146 of 14,146; standalone
  11,238 pass and 2,633 broken, with no failure or error. Phase 3's (main
  `f28b2cf` merged): 13,290 of 13,290; standalone 12,830 pass and 407
  broken (on `b038c27`, 398 against main's 352: the inlabru goldens'
  bit-for-bit checks now meet the generic bru path, which a plain test set
  checks), with no failure or error. Measured standalone tolerances, the
  excuse gone (main `e0cddda` merged): with the companion 15,155 of 15,155;
  standalone 14,188 pass and 69 broken (62 the checks of STANDALONE_SKIP's
  nine fits, 7 the inlabru checks skipped without the companion), with no
  failure or error.
* The companion's own tests (`test`, 116 tests since 3; with
  `INLACOMPATGPL_PARITY=1` also bit-for-bit checks against libamath,
  R-INLA's Rmath and R's `fft()`).
* CI: the two core runs as two jobs; the companion's tests as a third.

## Licences and the repository

* The companion is GPL-3.0-or-later: compatible with R, inlabru and CHOLMOD
  (GPL-2.0-or-later), GSL (GPL-3.0-or-later), glibc's qsort (LGPL-2.1+, which
  §3 lets one take as GPL), and the MIT/Apache sources (R-INLA, Arm Optimized
  Routines). LICENSE has the full GPL-3 text; NOTICE.md the upstream notices.
* `libinlacompatgpl` is GPL-2.0-or-later (R's code; the Arm routines under
  MIT); its artifact carries R's COPYING and COPYRIGHTS and the routines'
  LICENSE. The JLL's wrapper code is MIT, as BinaryBuilder's.
* The core stays MIT in its source, but for its fmesher-derived files, which
  keep MPL-2.0 (NOTICE lists them). Its dependency tree already
  loads GPL binaries it calls (Rmath_jll through Distributions → StatsFuns → Rmath;
  CHOLMOD's GPL modules through SparseArrays), as most Julia statistics
  packages do.
* Registration: General registers a package from its repository's tree; the
  core at the root would carry `gpl/` in its tree (GPL source shipped, unused,
  with the MIT package). Before registering, move `INLACompatGPL.jl` (and
  the JLL) to their own repository, or register the core from a
  subdirectory (PLAN.md, decision 8).
