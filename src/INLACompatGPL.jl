# INLACompatGPL: the GPL-licensed numerics with which IntegratedNestedLaplaceApproximation's
# INLACompat mode reproduces R-INLA (and inlabru) bit for bit.
#
# Copyright (c) 2026 Simon Frost and contributors.
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. It is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
# (LICENSE) for more details. Upstream notices: NOTICE.md.

"""
    INLACompatGPL

The GPL-licensed half of IntegratedNestedLaplaceApproximation's `INLACompat`
numerics: the C libraries R-INLA's official binary links (R 4.5.3's standalone
nmath, the Arm Optimized Routines that stand in for Arm's libamath, R's fft and
GSL 2.8) and, as the migration proceeds (notes/PLAN.md), the pure-Julia ports of
GSL's, R's and inlabru's algorithms. It does not depend on the core package:
loading both activates the core's extension `INLAGPLExt`, which routes the
core's hooks here (notes/DESIGN.md).

* [`Rmath`](@ref): R's nmath as R-INLA's binary computes it (`libinlacompatgpl`).
* [`RSession`](@ref): R's nmath as an R session computes it (Rmath_jll), for
  the computations R-INLA and inlabru do in R.
* [`r_fft`](@ref): R's `fft()`.
* [`amath_exp`](@ref) and friends: the routines inside `libinlacompatgpl`.
* [`GSL`](@ref): GSL 2.8 (GSL_jll) with R-INLA's error handling.
* Ports, in their sources' order of operations (and R-INLA's arithmetic):
  GSL's `gsl_bessel_lnK1` and `gsl_cdf_poisson_P`; R's splines
  (`r_fmm_spline`, `r_hyman_spline`, `r_spline_eval`), `optimize()`
  (`r_brent_fmin`), `as.character()`'s digits (`r_character_value`) and
  `contr.poly()` (`r_contr_poly`, with LINPACK's QR as R computes it);
  GSL's dense linear algebra (`GSLBLAS`, `GSLLinalg`), the θ optimiser's
  memoryless BFGS (`GSLMultimin`), line search (`GSLLineSearch`) and robust
  regression (`GSLMultifit`), interpolating splines (`GSLInterp`) and
  heapsort index and index of the smallest values (`GSLSort`), glibc's
  quicksort as METIS uses it (`GKlibSort`), and the adaptive cubature R-INLA
  bundles (gmrflib/integrator.c, Steven G. Johnson's; `Cubature`).
* [`Inlabru`](@ref): inlabru's operations (R's arithmetic of its predictors,
  its mappers, linearisation, stack, line search and iteration settings), as
  kernels on plain data and closures.
"""
module INLACompatGPL

using Libdl: Libdl
using GSL_jll: GSL_jll
using INLACompatGPL_jll: INLACompatGPL_jll
using Rmath_jll: Rmath_jll

include("library.jl")
include("rmath.jl")
include("amath.jl")
include("fft.jl")
include("gsl.jl")
include("libm.jl")

# The Julia code that moves from the core, phase by phase (notes/PLAN.md): one
# file per core file it comes from (or serves), keep the list sorted.
include("ports/chull.jl")                 # R's chull (fmesher's fm_delaunay_2d)
include("ports/contour_lines.jl")         # R's contourLines (fmesher's non-convex hulls)
include("ports/cubature.jl")              # R-INLA's adaptive cubature (integrator.c; hyperparameter marginals)
include("ports/dense_linear_algebra.jl")  # GSL's BLAS loops, SVD, eigensolver, Cholesky and LU (phase 1c)
include("ports/designs.jl")               # GSL's heapsort index (phase 1d)
include("ports/gklib.jl")                 # glibc's quicksort as GKlib and METIS expand it (phase 1d)
include("ports/gsl_bessel.jl")            # GSL's log K₁ (phase 1b)
include("ports/gsl_ports.jl")
include("ports/incomplete_gamma.jl")      # GSL's Poisson distribution function (phase 1b)
include("ports/inla_linesearch.jl")       # GSL's line search and robust regression (phase 1c)
include("ports/inla_optimizer.jl")        # GSL's memoryless BFGS (phase 1c)
include("ports/inlabru.jl")               # inlabru's operations (phase 3)
include("ports/r_contr_poly.jl")          # R's contr.poly(): LINPACK's QR on R's BLAS
include("ports/r_numerics.jl")            # R's splines, optimize() and as.character() digits (phase 1b)
include("ports/r_ports.jl")
include("ports/splines.jl")               # GSL's cubic and Steffen splines (phase 1d)

export Rmath, RSession, GSL, Inlabru, r_fft, library_info, is_available

end # module INLACompatGPL
