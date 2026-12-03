# Notices

INLACompatGPL is distributed under the GNU General Public License, version 3
or (at your option) any later version (LICENSE). It contains code derived
from the works below, whose notices follow. The licences of all of them allow
distribution under GPL-3.0-or-later.

## R

R's standalone mathematical library (src/nmath) and Fourier transform
(src/library/stats/src/fft.c), compiled into libinlacompatgpl
(INLACompatGPL_jll), the Julia port of the driver of R's fft()
(src/library/stats/src/fourier.c, in src/fft.jl), and the Julia emulations of R's arithmetic, splines (stats/src/splines.c),
optimize() (src/library/stats/src/optimize.c), seq(), sum(), mean() and
format(), the port of grDevices' contourLines() (src/main/plot3d.c and
src/main/contour-common.h, the latter originally written by Nicholas
Hildreth and adapted by Paul Murrell), the port of grDevices' chull()
(src/library/grDevices/src/chull.c, B. D. Ripley's double-precision C
version of W. F. Eddy's ACM TOMS algorithm 523), and the port of stats' contr.poly()
with R's LINPACK QR (src/appl/dqrdc2.f, Ross Ihaka's modification of
LINPACK's dqrdc, and dqrsl.f) on R's reference BLAS (src/extra/blas, from
netlib's LAPACK 3.12.1, under its modified BSD licence):

    R : A Computer Language for Statistical Data Analysis
    Copyright (C) 1995, 1996  Robert Gentleman and Ross Ihaka
    Copyright (C) 1997--2025  The R Core Team
    Copyright (C) 2000--2025  The R Foundation

    This program is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

Individual nmath files carry further copyrights (Ross Ihaka, the R Core
Team, Morten Welinder, Martin Maechler; toms708.c is ACM TOMS Algorithm 708
by A. R. DiDonato and A. H. Morris as R distributes it); R's doc/COPYRIGHTS,
shipped in the library's artifact, lists them.

## GSL

Called from GSL_jll (GSL 2.8), and the Julia ports of GSL's algorithms in GSL's order of operations (multimin's
vector_bfgs2 and line minimisation, linalg's Cholesky, LU, SVD and symmetric
eigensolver, gslcblas, specfunc's Bessel K and incomplete gamma, cdf's
gaussinv, interpolation's cspline and steffen, sort, multifit's robust
regression):

    GNU Scientific Library
    Copyright (C) 1996--2024 Gerard Jungman, Brian Gough, Jim Davies,
    Michael Booth, Fabrice Rossi, Patrick Alken and the GSL authors.

    This program is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

R-INLA's gmrflib/bfgs3.c and bfgs4.c, whose memoryless BFGS and line search
the core's optimiser ports, are modified copies of GSL's
multimin/vector_bfgs2.c and linear_minimize.c, and are therefore GSL's
(GPL-3.0-or-later), although R-INLA's repository is otherwise MIT.

## Adaptive cubature (R-INLA's gmrflib/integrator.c)

The Julia port of the adaptive cubature R-INLA bundles in gmrflib/integrator.c
(src/ports/cubature.jl), with which its numerical interpolators integrate the
hyperparameters' marginals:

    Copyright (c) 2005 Steven G. Johnson

    Portions (see comments) based on HIntLib (also distributed under
    the GNU GPL, v2 or later), copyright (c) 2002-2005 Rudolf Schuerer.
        (http://www.cosy.sbg.ac.at/~rschuer/hintlib/)

    Portions (see comments) based on GNU GSL (also distributed under
    the GNU GPL, v2 or later), copyright (c) 1996-2000 Brian Gough.
        (http://www.gnu.org/software/gsl/)

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

## R-INLA

Code of R-INLA ported along with the above (its drivers of GSL's routines,
e.g. GMRFLib_gsl_optimize) keeps R-INLA's licence, which is MIT:

    Copyright 2025 Haavard Rue

    Permission is hereby granted, free of charge, to any person obtaining a
    copy of this software and associated documentation files (the
    "Software"), to deal in the Software without restriction, including
    without limitation the rights to use, copy, modify, merge, publish,
    distribute, sublicense, and/or sell copies of the Software, and to
    permit persons to whom the Software is furnished to do so, subject to the
    following conditions: The above copyright notice and this permission
    notice shall be included in all copies or substantial portions of the
    Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.

## inlabru

The INLACompat code that mirrors inlabru's R code step by step (its line
search, linearisation, aggregation mappers and iterated INLA settings):

    inlabru: Bayesian Latent Gaussian Modelling using INLA and Extensions
    Copyright (C) Finn Lindgren, Fabian E. Bachl, David L. Borchers,
    Daniel Simpson, Lindesay Scott-Howard, Man Ho Suen, Pierre Roudier,
    Tim Meehan and contributors. License: GPL (>= 2).

## Arm Optimized Routines

exp, log, pow, log1p, expm1, erf, atan, log10, log2 and sinh, compiled into
libinlacompatgpl (math/ of optimized-routines v26.07):

    Copyright (c) 1999-2026, Arm Limited.
    SPDX-License-Identifier: MIT OR Apache-2.0 WITH LLVM-exception

used here under the MIT licence (the text is in the artifact's
share/licenses/INLACompatGPL/LICENSE).

## GNU C Library's quicksort, as GKlib and METIS expand it

src/ports/gklib.jl (`GKlibSort`) ports GKlib's quicksort template
(gk_mksort.h's GK_MKQSORT, "Adopted from GNU glibc ... See stdlib/qsort.c in
glibc") as METIS 5.2.1 expands it for `ikvsorti` (libmetis/gklib.c), whose
order of equal keys decides METIS's orderings:

    Copyright (C) 1991, 1992, 1996, 1997, 1999 Free Software Foundation, Inc.
    This file is part of the GNU C Library.
    Written by Douglas C. Schmidt (schmidt@ics.uci.edu).

    The GNU C Library is free software; you can redistribute it and/or
    modify it under the terms of the GNU Lesser General Public License as
    published by the Free Software Foundation; either version 2.1 of the
    License, or (at your option) any later version.

used here under GPL-3.0-or-later, as section 3 of LGPL-2.1 allows; and

    GKlib and METIS: Copyright 1995-2018, Regents of the University of
    Minnesota. Licensed under the Apache License, Version 2.0
    (http://www.apache.org/licenses/LICENSE-2.0), which GPL-3.0 can include.

The sparse products in CHOLMOD's order (`r_spmatmul` and the like) stayed in
the MIT core (notes/PLAN.md, decision 2).
