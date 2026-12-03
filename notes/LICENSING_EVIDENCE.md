# Evidence for the upstream licensing reports

Independent checks behind the upstream licensing reports, R-INLA bugs 080
(its bfgs3.c and bfgs4.c are modified GSL code, whose notice the MIT
relicensing removed: the fork's [`fix/080-bfgs-gsl-derived-notice-removed`](https://github.com/ecorecipes/r-inla/tree/fix/080-bfgs-gsl-derived-notice-removed))
and 081 (ghq.c's Gauss–Hermite routine is Numerical Recipes' `gauher`:
[`fix/081-ghq-numerical-recipes`](https://github.com/ecorecipes/r-inla/tree/fix/081-ghq-numerical-recipes)), and the
report to METIS (GKlib's LGPL quicksort expanded in libmetis), with files, line ranges and short excerpts, and which of the package's
functions port each piece (INVENTORY.md, "R-INLA's GPL-derived files and our
ports"). Sources: R-INLA at b696fc7 (identical files at 26.11.21;
[hrue/r-inla](https://github.com/hrue/r-inla)), GSL 2.8
(https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz), GKlib b4c45d1 and
METIS 456244e ([KarypisLab/GKlib](https://github.com/KarypisLab/GKlib),
[KarypisLab/METIS](https://github.com/KarypisLab/METIS)), glibc 2.17's
`stdlib/qsort.c` (GitHub mirror bminor/glibc). Not legal advice.

## 1. bfgs3.c and bfgs4.c are GSL's multimin code (GPL-3-or-later)

Token comparison, function by function, ignoring comments and layout, after
renaming `vector_bfgs3`/`vector_bfgs4` → `vector_bfgs2`, `bfgs3_wrapper_t` →
`wrapper_t`, `fminn` → `fmin` (Python `difflib` ratio;
`measure/gsl_similarity.py`):

| R-INLA (`gmrflib/`) | GSL 2.8 (`multimin/`) | similarity |
|---|---|---|
| bfgs3.c L77–190 `interp_quad`, `cubic`, `check_extremum`, `interp_cubic`, `interpolate` | linear_minimize.c L10–124 | 1.00 each |
| bfgs3.c L195–482 `minimize` | linear_minimize.c L129–247 | 0.47 (GSL's 564 tokens inside 1,790: R-INLA's robust-regression fallback and debug output added) |
| bfgs3.c L484–652 `moveto`, `slope`, `wrap_f`, `wrap_df`, `wrap_fdf`, `prepare_wrapper`, `update_position`, `change_direction` | linear_wrapper.c L24–185 | 1.00 each (`slope` by eye: GSL's comment sits between its header and body, which the script skips) |
| bfgs3.c L654–795 `vector_bfgs3_alloc`, `_set`, `_free`, `_restart` | vector_bfgs2.c L64–205 | 1.00, 0.86 (`_set` adds `bfgs-param.h`), 1.00, 1.00 |
| bfgs3.c L797–919 `vector_bfgs3_iterate` | vector_bfgs2.c L207–318 | 0.95 |
| bfgs4.c L11–432: the same functions | the same | 1.00 each, `_set` 0.96 |
| bfgs4.c L434–556 `vector_bfgs4_iterate` | vector_bfgs2.c L207–318 | 0.94 |
| bfgs4.c L795–884 `minimize`, bracketing | linear_minimize.c L129–199 | GSL's loop (R-INLA's parallel sectioning follows) |

A fingerprint: GSL's typo comment survives in both.

GSL 2.8 `multimin/linear_minimize.c` L145:
```c
  /* Avoid uninitialized variables morning */
```
R-INLA `gmrflib/bfgs3.c` L249–251 (and `bfgs4.c` L820–822):
```c
	/*
	 * Avoid uninitialized variables morning 
	 */
```
R-INLA's own call site says where the code comes from,
`gmrflib/domin-interface.c` L1332–1337:
```c
	// T = gsl_multimin_fdfminimizer_vector_bfgs2; /* GSL version */
	if (G.parallel_linesearch) {
		T = gsl_multimin_fdfminimizer_vector_bfgs4;
	} else {
		T = gsl_multimin_fdfminimizer_vector_bfgs3;
	}
```

**Correction to phase 0's wording:** the .c files lost their GSL headers in
January 2025 (d58f32e, the MIT relicensing), but R-INLA's
`rinla/inst/COPYRIGHTS` (L45–70) still reproduces GSL's notice for
bfgs3.c/.h; only bfgs4.c/.h (added 2021) are missing from it.

Our ports: `inference/inla_optimizer.jl`, `inference/inla_linesearch.jl`
(→ INLACompatGPL, phase 1c).

## 2. ghq.c follows Numerical Recipes' `gauher`

No NR code is reproduced here; the correspondence can be checked against
*Numerical Recipes in C*, 2nd ed. (1992), §4.5. `gmrflib/ghq.c` L3–73
(`GMRFLib_ghq__intern`) has `gauher`'s
* starting values: `sqrt(2n+1) - 1.85575*pow(2n+1, -0.16667)` (L24),
  `z -= 1.14*pow(n, 0.426)/z` (L29), `1.86*z - 0.86*x[1]` (L34),
  `1.91*z - 0.91*x[2]` (L39), `2*z - x[i-2]` (L42);
* iteration: Newton on the normalised recurrence from
  `p1 = 0.7511255444649425` (π^(-1/4), L48), `pp = sqrt(2n)*p2`, tolerance
  `3.0e-14` (L7), weights `2/(pp*pp)` (L67–70);
* style: 1-based arrays by `x--`, `w--` (L14–17), NR's variable names
  (`i, its, j, m, p1, p2, p3, pp, z, z1`), positive roots only, negatives by
  symmetry.

Our port: `marginals/inla_summaries.jl` `gmrflib_ghq` → replaced by data
(R-INLA's nodes and weights for 15, 19, 31, 51 and 101 points,
`numerics/gauss_hermite_tables.jl`) for INLACompat, and by Golub–Welsch with
Newton steps and Christoffel weights (`numerics/gauss_hermite.jl`) for
other sizes and ExactNumerics: the routine fix/081-ghq-numerical-recipes proposes upstream.

## 3. GKlib's sort template is glibc's quicksort (LGPL-2.1-or-later)

GKlib `gk_mksort.h` L14–35 says so and keeps glibc's notice ("Adopted from
GNU glibc by Mjt. See stdlib/qsort.c in glibc", "Copyright (C) 1991, 1992,
1996, 1997, 1999 Free Software Foundation, Inc. … Written by Douglas C.
Schmidt", LGPL-2.1+). The macro follows glibc's `_quicksort` step by step:

| | GKlib `gk_mksort.h` | glibc 2.17 `stdlib/qsort.c` |
|---|---|---|
| threshold, stack | L108 `_GKQSORT_MAX_THRESH 8`, L111–114 stack, `PUSH`, `POP`, `STACK_NOT_EMPTY` | L44 `MAX_THRESH 4`, L58–61 the same four |
| median of three, `jump_over` | L142–158 | L114–130 |
| "Here's the famous ``collapse the walls'' section of quicksort." | L163 | L135 |
| "… Otherwise, push the larger partition's …" | L191 | L167 |
| final insertion sort with the minimum as sentinel: "Find smallest element in first threshold …", "Insertion sort, running from left-hand-side …" | L234, L245 | L211, L222 |

**Correction:** GKlib documented this in May 2026 (KarypisLab/GKlib#30,
PR #62, commit 9725f79: GKlib is "Apache-2.0 AND LGPL-2.1-or-later AND
BSD-3-Clause"). The remaining upstream issue is METIS's own
`libmetis/gklib.c`, which expands `GK_MKQSORT` ten times (L50–119: `isorti`,
`isortd`, `rsorti`, `rsortd`, `ikvsorti`, `ikvsortii`, `ikvsortd`,
`rkvsorti`, `rkvsortd`, `uvwsorti`) while METIS's `LICENSE` and `README.md`
say Apache-2.0 only (the report to METIS).

Our port: `gmrf/metis/gklib.jl` `sort_by_key!` (METIS's `ikvsorti`, as
`coarsen.jl` and `graph.jl` call it) → INLACompatGPL with Julia's sort as the
core's fallback (decision 4).

## 4. R-INLA's other GPL-derived pieces and our ports

| R-INLA | from | our port | destination |
|---|---|---|---|
| `gmrflib/integrator.c` (`adapt_integrate`, L1–27 GPL-2+ header intact, in COPYRIGHTS) | S. G. Johnson's cubature, with GSL and HIntLib parts (GPL-2+) | none: R-INLA calls it (`approx-inference.c` L7887) for the θ-marginal interpolators other than gridsum and CCD, which the package does not implement | — (if added: HCubature.jl, MIT) |
| `inlaprog/src/ar.c` L19–54 `ar_pacf2phi` ("taken from R's arima.c"; its comment "Step two: run the Durbin-Levinson recursions to find phi_{j.}" is R's) | R 4.5.3 `src/library/stats/src/arima.c` L439–457 `partrans` (GPL-2+) | `latent/ar.jl` `inla_pacf2phi` (INLACompat, fused), `ar_coefficients` (ExactNumerics); used by `compat_constants.jl` and `group.jl` through `inla_ar_marginal` | replaced in the core by `pacf_to_ar`, written from the textbook (`latent/durbin_levinson.jl`; bit for bit both) |
| `inlaprog/src/ar.c` L56–92 `ar_phi2pacf` | `arima.c` L525–542 `invpartrans` | not ported | — |
| `inlaprog/src/my.c` L104–127 `my_gsl_sf_lnchoose_e` ("copy of gsl_sf_lnchoose_e") | GSL `specfunc/gamma.c` | `likelihoods/binomial_families.jl` `inla_lnchoose` | core (de minimis, decision 3) |
| `inlaprog/src/my.c` L95–102 `my_gsl_sf_lnfact_e` ("copy of gsl_sf_lnfact_e") | GSL | only its value: `numerics/amath.jl` `inla_lnfact`, R-INLA's own table | core |
| `inlaprog/src/inla-priors.c` L2255–2289 `priorfunc_gamma` ("code copied from GSL", `gsl_ran_gamma_pdf`'s cases) | GSL `randist/gamma.c` | `hyper/priors.jl` `logdensity(::LogGamma, θ, ::INLACompat)` (the `a = 1` case and the general formula) | core (de minimis, decision 3) |
