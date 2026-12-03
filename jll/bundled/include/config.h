/* config.h for a standalone build of R's nmath, as R-INLA's CI writes it
   (ci/deps-macos.sh) and test/reference/build_inla/build.sh's rnmath stage
   reproduces: fprec.c, fround.c and pcauchy.c include it unconditionally. */
#define HAVE_EXPM1 1
#define HAVE_HYPOT 1
#define HAVE_LOG1P 1
#define HAVE_WORKING_LOG1P 1
