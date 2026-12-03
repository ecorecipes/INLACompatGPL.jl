# R's arithmetic of inlabru's predictors and of its marginal mapper (from the
# core's src/bru/r_arithmetic.jl). inlabru computes in R: its `^` is R_pow
# (R's arithmetic.c), its exp, log, ... are the C library's (Apple's libm on
# macOS), and its distribution functions are R's nmath (RSession: Rmath_jll,
# bit for bit R 4.6.2's on macOS arm64 for those used here; checked by the
# core's test/reference/build_inla/diagnosis/bru_stack/rmath_cmp.jl and
# pow_cmp.jl).

"""
    Inlabru.r_pow(x, y)

R's `x^y` (`R_pow`, R 4.6): `x²` is `x·x`; for `|x| ≤ 11`, `x³` and `x⁴`
are the products `x·x·x` and `x·x·x·x`; otherwise the C library's `pow`,
with R's values at zeros, infinities and `NaN`.
"""
function r_pow(x::Float64, y::Float64)
    y == 2.0 && return x * x
    (x == 1.0 || y == 0.0) && return 1.0
    if x == 0.0
        y > 0.0 && return 0.0
        y < 0.0 && return Inf
        return y
    end
    if -11.0 <= x <= 11.0
        y == 4.0 && return x * x * x * x
        y == 3.0 && return x * x * x
    end
    isfinite(x) && isfinite(y) && return libm_pow(x, y)
    (isnan(x) || isnan(y)) && return x + y
    if !isfinite(x)
        x > 0 && return y < 0.0 ? 0.0 : Inf
        isfinite(y) && y == floor(y) && return y < 0.0 ? 0.0 : (rem(y, 2.0) != 0 ? x : -x)
    end
    if !isfinite(y) && x >= 0
        return y > 0 ? (x >= 1 ? Inf : 0.0) : (x < 1 ? Inf : 0.0)
    end
    return NaN
end
r_pow(x::Real, y::Real) = r_pow(Float64(x), Float64(y))

# R's elementary functions: the C library's.
r_exp(x::Real) = libm_exp(Float64(x))
r_log(x::Real) = libm_log(Float64(x))
r_log(b::Real, x::Real) = r_log(x) / r_log(b)
r_log1p(x::Real) = libm_log1p(Float64(x))
r_expm1(x::Real) = libm_expm1(Float64(x))
r_sin(x::Real) = libm_sin(Float64(x))
r_cos(x::Real) = libm_cos(Float64(x))
r_tan(x::Real) = libm_tan(Float64(x))
r_asin(x::Real) = libm_asin(Float64(x))
r_acos(x::Real) = libm_acos(Float64(x))
r_atan(x::Real) = libm_atan(Float64(x))

# R's sum(): sequential accumulation (long double is double on macOS arm64).
function r_sum(x)
    s = 0.0
    for xi in x
        s += xi
    end
    return s
end

"""
    Inlabru.R_OPS

The functions inlabru's predictors compute with in R, under the names a
predictor formula binds (`exp`, `log`, `log1p`, `expm1`, `sin`, `cos`,
`tan`, `asin`, `acos`, `atan`, and `pow` for `^`): the C library's, and R's
`^` ([`Inlabru.r_pow`](@ref)).
"""
const R_OPS = (exp = r_exp, log = r_log, log1p = r_log1p, expm1 = r_expm1, sin = r_sin, cos = r_cos, tan = r_tan,
               asin = r_asin, acos = r_acos, atan = r_atan, pow = r_pow)

"""
    Inlabru.marginal_transform(family, θ, z)

inlabru's marginal mapper in R's arithmetic (`normal_to_marginal`,
`bm_marginal` with `qfun`, `pfun` and `dfun`) for the distribution with R's
name `family` (`:exp`, `:gamma`, `:beta`, `:norm`, `:lnorm`, `:unif`,
`:weibull`) and R's parameters `θ`: `q<family>(pnorm(z, lower.tail = FALSE,
log.p = TRUE), θ..., lower.tail = FALSE, log.p = TRUE)` for `z ≥ 0`, the
lower tails otherwise, with R's nmath.
"""
function marginal_transform(family::Symbol, θ::Tuple, z::Float64)
    lower = !(z >= 0)
    p = RSession.pnorm(z, 0.0, 1.0, lower, true)
    return RSession.call(Symbol(:q, family), p, θ..., lower, true)
end

"""
    Inlabru.marginal_derivative(family, θ, z, v)

The derivative of inlabru's marginal mapper at `z` (`v` its value) in R's
arithmetic (`ibm_jacobian.bm_marginal` with `dfun`):
`exp(dnorm(z, log = TRUE) - d<family>(v, θ..., log = TRUE))`, with R's nmath
and the C library's `exp`.
"""
marginal_derivative(family::Symbol, θ::Tuple, z::Float64, v::Float64) =
    libm_exp(RSession.dnorm(z, 0.0, 1.0, true) - RSession.call(Symbol(:d, family), v, θ..., true))
