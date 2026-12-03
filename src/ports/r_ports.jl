# Pure-Julia emulations of R's own computations (R's arithmetic, its splines,
# optimize(), seq(), sum(), mean(), format()) and of R's Matrix/CHOLMOD
# sparse products, moving here from the core in phases 1 and 3 (owners:
# compat agent for src/numerics, bru agent for src/bru; see notes/PLAN.md).
# Empty in phase 0.
#
#   from src/numerics/r_numerics.jl: moved in phase 1b, to ports/r_numerics.jl
#       (R's splines, Brent_fmin, as.character's digits; R's gammafn is
#       Rmath.gammafn); R's one-liners (r_seq, r_mean, ...) stay in the core
#   from src/bru/r_arithmetic.jl and r_aggregation.jl: moved in phase 3, to
#       ports/inlabru/ (R's `^` and elementary functions with inlabru's
#       mappers; r_spmatmul stays in the core, decision 2)
#   rw2diid's φ table with R's fft: done (r_fft, called by ext/INLAGPLExt/rw2d.jl)
