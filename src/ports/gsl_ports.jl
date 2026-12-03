# Pure-Julia ports of GSL 2.8's algorithms in GSL's order of operations (and
# of R-INLA's GSL-derived bfgs3/bfgs4), moving here from the core in phase 1
# (notes/PLAN.md and notes/INVENTORY.md), each in the file named after the core
# file it comes from:
#
#   dense_linear_algebra.jl: GSL's BLAS loops, Golub–Reinsch SVD, symmetric
#       eigensolver, Cholesky and LU (phase 1c)
#   gsl_bessel.jl, incomplete_gamma.jl: GSL's log K₁ and Poisson distribution
#       function (phase 1b; gsl_normal_quantile was replaced by the core's
#       AS 241 in 1a)
#   inla_linesearch.jl, inla_optimizer.jl: the line search, its robust
#       regression and the memoryless BFGS of R-INLA's θ optimiser (phase 1c)
#   splines.jl, designs.jl: GSL's cubic and Steffen splines and its heapsort
#       index (phase 1d)
#
# GSL's one-line formulas stay in the core (de minimis), e.g. gsl_lu_lndet!
# in src/hyper/wishart.jl.
