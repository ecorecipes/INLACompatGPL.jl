# INLACompatGPL

The GPL-licensed half of
[IntegratedNestedLaplaceApproximation.jl](https://github.com/ecorecipes/IntegratedNestedLaplaceApproximation.jl)'s `INLACompat`
numerics, the mode that reproduces R-INLA 26.11.21 (and inlabru) bit for bit.
The core package is MIT (its fmesher-derived files MPL-2.0); everything it
used to take from GPL sources (GSL, R and Rmath, inlabru, and possibly R's
Matrix/CHOLMOD) lives here, and INLACompat reaches R's last bits only with
this package loaded:

```julia
using IntegratedNestedLaplaceApproximation, INLACompatGPL
fit = inla(formula, data; numerics = INLACompat())
```

Without it, INLACompat refuses (`CompanionRequiredError`), unless opted in
to MIT implementations with `INLACompat(fallbacks = true)`, which agree with
R only approximately (notes/DESIGN.md). ExactNumerics, the default, never uses
this package.

The package holds the compiled
libraries' wrappers and the Julia ports of GSL's, R's and inlabru's code
(and of the GPL-derived parts of R-INLA's), and the core's extension
`INLAGPLExt` routes the core's hooks here (`using
IntegratedNestedLaplaceApproximation, INLACompatGPL`).

| | |
|---|---|
| `Rmath` | R 4.5.3's nmath as R-INLA's `inla` program computes it (libinlacompatgpl: GCC 16.2.0, Arm Optimized Routines for libamath) |
| `RSession` | R's nmath as an R session computes it (Rmath_jll), for R-INLA's and inlabru's R code |
| `GSL` | GSL 2.8 (GSL_jll), with GSL's error handler off around each call, as R-INLA runs it |
| `r_fft` | R's `fft()` (stats' fft.c in libinlacompatgpl, R's driver) |
| `amath_exp`, ... | the Arm Optimized Routines inside libinlacompatgpl |
| `Inlabru` | inlabru's operations, which the core's INLACompat inlabru fits take: R's arithmetic of its predictors (`R_OPS`: the C library's functions and R's `^`), its marginal and aggregation mappers, its linearisation (offsets, forward differences, the stack's layout, the state's order), its line search and the settings of its iterated INLA, `bru_summarise`'s moments |
| `src/ports/` | the Julia ports of GSL's, R's and inlabru's code, one file per core file they come from: `gsl_bessel.jl` (`gsl_bessel_lnK1`), `incomplete_gamma.jl` (`gsl_cdf_poisson_P`), `r_numerics.jl` (`r_fmm_spline`, `r_hyman_spline`, `r_spline_eval`, `r_brent_fmin`, `r_character_value`), `designs.jl` (`GSLSort`: GSL's heapsort index and index of the smallest values), `cubature.jl` (`Cubature`: the adaptive cubature R-INLA bundles, gmrflib/integrator.c), `inlabru.jl` and `inlabru/` (the `Inlabru` module, one file per file of the core's `src/bru`), and the others listed in `src/INLACompatGPL.jl` |

## Installing

INLACompatGPL, its JLL (INLACompatGPL_jll) and the core are registered in
the ecorecipes organisation's registry,
[EcorecipesRegistry](https://github.com/ecorecipes/EcorecipesRegistry):

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/ecorecipes/EcorecipesRegistry.git")
Pkg.add(["IntegratedNestedLaplaceApproximation", "INLACompatGPL"])
```

`libinlacompatgpl` ([INLACompatGPL_jll.jl](https://github.com/ecorecipes/INLACompatGPL_jll.jl)) is built for macOS arm64 by
`jll/build_local.sh` (GCC 16.2.0: R-INLA's Rmath and libamath bit for
bit) and for x86_64 macOS, x86_64 and aarch64 Linux and x86_64 Windows by
BinaryBuilder (`jll/build_tarballs.jl`: correct, but not R-INLA's bit
for bit). Where it is missing (`INLACompatGPL.is_available()`), the GSL and
RSession parts work and the rest throws. `jll/README.md` covers the
library's builds and publication.

## Tests

```julia
Pkg.test("INLACompatGPL")                 # 116 tests
ENV["INLACOMPATGPL_PARITY"] = "1"         # and, where the references exist,
Pkg.test("INLACompatGPL")                 # jll/verify_parity.jl: bit for bit
                                          # against libamath, R-INLA's Rmath and R's fft
```

## Licence

GPL-3.0-or-later (LICENSE); upstream notices in NOTICE.md.

## This repository

INLACompatGPL.jl was the directory `gpl/` of the core's development
repository, and is published from a fresh root commit.

| | |
|---|---|
| `src/`, `test/` | the package: wrappers of libinlacompatgpl and GSL, the Julia ports (`src/ports/`), tests |
| `jll/` | libinlacompatgpl, which [INLACompatGPL_jll.jl](https://github.com/ecorecipes/INLACompatGPL_jll.jl) publishes: its sources (`bundled/`), the macOS arm64 parity build (`build_local.sh`, GCC 16.2.0), BinaryBuilder's recipe for the other platforms (`build_tarballs.jl`), the JLL repository's layout (`make_jll_repo.jl`), parity checks (`verify_parity.jl`) |
| `measure/` | one-off measurements against a checkout of the core |
| `notes/` | the design (hooks, extension, tests), the inventory of the core's code by provenance, the migration plan, ExactNumerics' one-time change, the licensing evidence, the audit of the inlabru ports |

The notes were written in the core's development repository: their paths
`src/ports/…`, `jll/…`, `measure/…` and `notes/…` are this repository's,
other `src/`, `test/`, `ext/` and `docs/` paths the core's
([IntegratedNestedLaplaceApproximation.jl](https://github.com/ecorecipes/IntegratedNestedLaplaceApproximation.jl)).
