/* The entry points of libinlacompatgpl that are not R's.
 *
 * The Arm Optimized Routines are compiled hidden, so that nmath's calls to
 * exp, log, ... bind to them inside the library, as the calls of R-INLA's
 * statically linked Rmath bind to Arm's libamath. These wrappers export them
 * again under their own names, for tests and for the companion package.
 *
 * Copyright (c) 2026 Simon Frost and contributors. GPL-2.0-or-later, as the
 * library it is part of.
 */
#include <math.h>

#ifndef INLAGPL_BUILD_INFO
#define INLAGPL_BUILD_INFO "libinlacompatgpl"
#endif

/* Arm Optimized Routines' erf (math/aarch64/experimental/erf_2u5.c), the
   one libamath exports as erf. */
double arm_math_erf(double);

double inlagpl_amath_exp(double x) { return exp(x); }
double inlagpl_amath_log(double x) { return log(x); }
double inlagpl_amath_pow(double x, double y) { return pow(x, y); }
double inlagpl_amath_log1p(double x) { return log1p(x); }
double inlagpl_amath_expm1(double x) { return expm1(x); }
double inlagpl_amath_erf(double x) { return arm_math_erf(x); }
double inlagpl_amath_atan(double x) { return atan(x); }
double inlagpl_amath_log10(double x) { return log10(x); }
double inlagpl_amath_log2(double x) { return log2(x); }
double inlagpl_amath_sinh(double x) { return sinh(x); }

/* What was built, with which compilers and flags. */
const char *inlagpl_build_info(void) { return INLAGPL_BUILD_INFO; }

/* The version of this interface: incremented when an entry point is added,
   removed or changed. */
int inlagpl_abi_version(void) { return 1; }
