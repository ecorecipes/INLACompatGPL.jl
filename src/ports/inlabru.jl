# inlabru's operations for INLACompat, moved here from the core's src/bru in
# phase 3 (notes/PLAN.md): the steps of inlabru's R code (GPL-2.0-or-later) that
# the core's inlabru fits take under INLACompat to reproduce inlabru
# 2.15.0.9007 bit for bit, as kernels on plain data and closures. One file
# per core file they come from (ports/inlabru/<file>.jl from src/bru/<file>.jl);
# the core's hooks (`inlabru_*`) reach them through its extension INLAGPLExt
# (ext/INLAGPLExt/inlabru.jl), which adapts the core's types.

"""
    INLACompatGPL.Inlabru

inlabru's operations, which the core's `INLACompat` inlabru fits take to
reproduce inlabru bit for bit: R's arithmetic of inlabru's predictors
([`Inlabru.R_OPS`](@ref)), its marginal and aggregation mappers, its
linearisation (offsets, forward differences, the stack's layout and the
state's order), its line search and the settings of its iterated INLA, the
moments of `summarise`, and the credible bands of `materncov.bands`. Kernels on numbers, vectors, matrices and
closures: the package does not depend on the core.
"""
module Inlabru

import ..INLACompatGPL
using ..INLACompatGPL: RSession, libm_exp, libm_log, libm_expm1, libm_log1p, libm_sin, libm_cos, libm_tan, libm_asin,
                       libm_acos, libm_atan, libm_pow

include("inlabru/r_arithmetic.jl")
include("inlabru/r_aggregation.jl")
include("inlabru/model.jl")
include("inlabru/line_search.jl")
include("inlabru/iinla.jl")
include("inlabru/predict.jl")
include("inlabru/spde_posterior.jl")

end # module Inlabru
