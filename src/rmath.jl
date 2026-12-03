# R's standalone nmath in two builds, with R's C signatures (`give_log`,
# `lower_tail` and `log_p` as Bools, the distributions' parameters as R's:
# `scale`, not rate):
#
# * `Rmath`: R 4.5.3's nmath as R-INLA's inla program computes it. The
#   library's nmath is compiled as R-INLA's CI compiles it and calls the Arm
#   Optimized Routines where R-INLA's calls Arm's libamath, so that on macOS
#   arm64 (jll/build_local.sh) every function returns the official
#   binary's doubles. For what R-INLA's C computes.
# * `RSession`: R's nmath as an R session computes it (R's own build, the C
#   library's exp and log), for what R computes: R-INLA's and inlabru's R
#   code (inlabru's mapper arithmetic, the SPDE models' constants). From
#   Rmath_jll, which agrees with R 4.6 on macOS arm64 for the functions the
#   core takes (test/reference/build_inla/diagnosis/bru_stack/rmath_cmp.jl).

# (Julia names of the density, distribution function and quantile, their C
# symbols, the number of parameters); then `give_log`, or `lower_tail, log_p`.
const RMATH_DISTRIBUTIONS = [
    ((:dnorm, :pnorm, :qnorm), (:dnorm4, :pnorm5, :qnorm5), 2),    # mean, sd
    ((:dt, :pt, :qt), (:dt, :pt, :qt), 1),                         # df
    ((:dbeta, :pbeta, :qbeta), (:dbeta, :pbeta, :qbeta), 2),       # shape1, shape2
    ((:dgamma, :pgamma, :qgamma), (:dgamma, :pgamma, :qgamma), 2), # shape, scale
    ((:dexp, :pexp, :qexp), (:dexp, :pexp, :qexp), 1),             # scale
    ((:dlnorm, :plnorm, :qlnorm), (:dlnorm, :plnorm, :qlnorm), 2), # meanlog, sdlog
    ((:dunif, :punif, :qunif), (:dunif, :punif, :qunif), 2),       # min, max
    ((:dweibull, :pweibull, :qweibull), (:dweibull, :pweibull, :qweibull), 2),  # shape, scale
    ((:dlogis, :plogis, :qlogis), (:dlogis, :plogis, :qlogis), 2), # location, scale
    ((:dcauchy, :pcauchy, :qcauchy), (:dcauchy, :pcauchy, :qcauchy), 2),        # location, scale
    ((:dchisq, :pchisq, :qchisq), (:dchisq, :pchisq, :qchisq), 1), # df
    ((:dnchisq, :pnchisq, :qnchisq), (:dnchisq, :pnchisq, :qnchisq), 2),        # df, ncp
    ((:df, :pf, :qf), (:df, :pf, :qf), 2),                         # df1, df2
    ((:dpois, :ppois, :qpois), (:dpois, :ppois, :qpois), 1),       # lambda
    ((:dbinom, :pbinom, :qbinom), (:dbinom, :pbinom, :qbinom), 2), # size, prob
    ((:dnbinom, :pnbinom, :qnbinom), (:dnbinom, :pnbinom, :qnbinom), 2),        # size, prob
]

# (name, argument types): the special functions, under their C names
const RMATH_SPECIAL = [
    (:gammafn, (Float64,)), (:lgammafn, (Float64,)), (:digamma, (Float64,)), (:trigamma, (Float64,)),
    (:psigamma, (Float64, Float64)), (:beta, (Float64, Float64)), (:lbeta, (Float64, Float64)),
    (:choose, (Float64, Float64)), (:lchoose, (Float64, Float64)),
    (:bessel_i, (Float64, Float64, Float64)), (:bessel_k, (Float64, Float64, Float64)),
    (:bessel_j, (Float64, Float64)), (:bessel_y, (Float64, Float64)),
    (:log1pmx, (Float64,)), (:lgamma1p, (Float64,)), (:logspace_add, (Float64, Float64)),
    (:logspace_sub, (Float64, Float64)), (:R_pow, (Float64, Float64)),
]

const RMATH_SYMBOLS = vcat([collect(c) for (_, c, _) in RMATH_DISTRIBUTIONS]..., [s for (s, _) in RMATH_SPECIAL],
                           [:R_pow_di])

# The definitions of the functions, each looking its entry point up with
# `lookup(:symbol)`.
function rmath_definitions(lookup::Symbol)
    defs = Expr[]
    for ((d, p, q), (cd, cp, cq), nparams) in RMATH_DISTRIBUTIONS
        θ = [Symbol(:θ, i) for i in 1:nparams]
        T = fill(:Float64, nparams + 1)
        push!(defs, :($d(x::Real, $(θ...), give_log::Bool) =
                          ccall($lookup($(QuoteNode(cd))), Float64, ($(T...), Cint), x, $(θ...), give_log)))
        push!(defs, :($p(x::Real, $(θ...), lower_tail::Bool, log_p::Bool) =
                          ccall($lookup($(QuoteNode(cp))), Float64, ($(T...), Cint, Cint), x, $(θ...), lower_tail, log_p)))
        push!(defs, :($q(prob::Real, $(θ...), lower_tail::Bool, log_p::Bool) =
                          ccall($lookup($(QuoteNode(cq))), Float64, ($(T...), Cint, Cint), prob, $(θ...), lower_tail, log_p)))
    end
    for (name, types) in RMATH_SPECIAL
        args = [Symbol(:x, i) for i in eachindex(types)]
        push!(defs, :($name($(args...)) = ccall($lookup($(QuoteNode(name))), Float64, ($(types...),), $(args...))))
    end
    push!(defs, :(R_pow_di(x::Real, n::Integer) = ccall($lookup(:R_pow_di), Float64, (Float64, Cint), x, n)))
    # R's function `name` with R's arguments, as the core's hooks pass them
    push!(defs, :(call(name::Symbol, args...) = getfield(@__MODULE__, name)(args...)))
    return Expr(:block, defs...)
end

"""
    INLACompatGPL.Rmath

R's mathematical library (nmath, R 4.5.3, `MATHLIB_STANDALONE`) as R-INLA's
inla program computes it, from `libinlacompatgpl`, with R's C signatures:
`Rmath.pnorm(x, mean, sd, lower_tail, log_p)`, `Rmath.qgamma(p, shape, scale,
lower_tail, log_p)`, `Rmath.bessel_k(x, nu, expo)`, `Rmath.R_pow_di(x, n)`,
... (the table in `rmath.jl`); `Rmath.call(:qbeta, args...)` calls one by
name.
"""
module Rmath
import ..INLACompatGPL: sym, rmath_definitions
eval(rmath_definitions(:sym))
end # module Rmath

"""
    INLACompatGPL.RSession

R's mathematical library as an R session computes it (Rmath_jll), for the
computations R-INLA and inlabru do in R; the same functions and signatures
as [`INLACompatGPL.Rmath`](@ref).
"""
module RSession
import ..INLACompatGPL: rsym, rmath_definitions
eval(rmath_definitions(:rsym))
end # module RSession
