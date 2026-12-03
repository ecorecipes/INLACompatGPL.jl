# R's numerical building blocks behind R-INLA's marginal utilities, the PC
# priors' tables R-INLA computes in R, and inlabru's line search, ported from
# R 4.5's sources (GPL-2.0-or-later) step for step: the cubic interpolating
# splines of stats::splinefun (src/library/stats/src/splines.c: fmm_spline,
# natural_spline, spline_eval; R/splinefun.R: hyman_filter, spl_coef_conv), optimize()'s
# Brent_fmin (src/library/stats/src/optimize.c) and the significant digits
# of as.character() (src/main/format.c: scientific). Moved from the core's
# src/numerics/r_numerics.jl in phase 1b (notes/PLAN.md); the core's hooks
# (`r_spline_coefficients`, `r_spline_eval`, `brent_minimize`,
# `r_character_value`) call them through its extension INLAGPLExt.
#
# R's compiled C (R 4.6 built with clang) fuses a*b + c into one rounding
# wherever an expression allows it; the fma calls below reproduce that, so the
# results match R bit for bit. R-level vector arithmetic is not fused.

"""
    r_fmm_spline(x, y) -> (b, c, d)

The coefficients of R's interpolating cubic spline with Forsythe, Malcolm
and Moler's end conditions (`splinefun(method = "fmm")`, `fmm_spline` in
splines.c), for sorted, distinct `x`: on `[xᵢ, xᵢ₊₁]` the spline is
`yᵢ + t(bᵢ + t(cᵢ + t dᵢ))`, `t = u - xᵢ`. Two points give a straight line.
"""
function r_fmm_spline(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    n = length(x)
    b, c, d = zeros(n), zeros(n), zeros(n)
    if n < 3
        b[1] = b[2] = (y[2] - y[1]) / (x[2] - x[1])
        return b, c, d
    end
    # The tridiagonal system: b diagonal, d off-diagonal, c right-hand side.
    d[1] = x[2] - x[1]
    c[2] = (y[2] - y[1]) / d[1]
    for i in 2:(n - 1)
        d[i] = x[i + 1] - x[i]
        b[i] = 2.0 * (d[i - 1] + d[i])
        c[i + 1] = (y[i + 1] - y[i]) / d[i]
        c[i] = c[i + 1] - c[i]
    end
    # End conditions: third derivatives from divided differences.
    b[1] = -d[1]
    b[n] = -d[n - 1]
    c[1] = c[n] = 0.0
    if n > 3
        c[1] = c[3] / (x[4] - x[2]) - c[2] / (x[3] - x[1])
        c[n] = c[n - 1] / (x[n] - x[n - 2]) - c[n - 2] / (x[n - 1] - x[n - 3])
        c[1] = c[1] * d[1] * d[1] / (x[4] - x[1])
        c[n] = -c[n] * d[n - 1] * d[n - 1] / (x[n] - x[n - 3])
    end
    for i in 2:n                                  # Gaussian elimination
        t = d[i - 1] / b[i - 1]
        b[i] = fma(-t, d[i - 1], b[i])
        c[i] = fma(-t, c[i - 1], c[i])
    end
    c[n] = c[n] / b[n]                            # back substitution
    for i in (n - 1):-1:1
        c[i] = fma(-d[i], c[i + 1], c[i]) / b[i]
    end
    b[n] = fma(d[n - 1], fma(2.0, c[n], c[n - 1]), (y[n] - y[n - 1]) / d[n - 1])
    for i in 1:(n - 1)
        b[i] = fma(-d[i], fma(2.0, c[i], c[i + 1]), (y[i + 1] - y[i]) / d[i])
        d[i] = (c[i + 1] - c[i]) / d[i]
        c[i] = 3.0 * c[i]
    end
    c[n] = 3.0 * c[n]
    d[n] = d[n - 1]
    return b, c, d
end

"""
    r_natural_spline(x, y) -> (b, c, d)

The coefficients of R's natural interpolating cubic spline
(`splinefun(method = "natural")`, `natural_spline` in splines.c), for
sorted, distinct `x`: the second derivative is zero at both ends, and on
`[xᵢ, xᵢ₊₁]` the spline is `yᵢ + t(bᵢ + t(cᵢ + t dᵢ))`, `t = u - xᵢ`; the
last knot's coefficients continue it as a straight line. Two points give a
straight line.
"""
function r_natural_spline(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    n = length(x)
    b, c, d = zeros(n), zeros(n), zeros(n)
    if n < 3
        b[1] = b[2] = (y[2] - y[1]) / (x[2] - x[1])
        return b, c, d
    end
    # The tridiagonal system: b diagonal, d off-diagonal, c right-hand side.
    d[1] = x[2] - x[1]
    c[2] = (y[2] - y[1]) / d[1]
    for i in 2:(n - 1)
        d[i] = x[i + 1] - x[i]
        b[i] = 2.0 * (d[i - 1] + d[i])
        c[i + 1] = (y[i + 1] - y[i]) / d[i]
        c[i] = c[i + 1] - c[i]
    end
    for i in 3:(n - 1)                            # Gaussian elimination
        t = d[i - 1] / b[i - 1]
        b[i] = fma(-t, d[i - 1], b[i])
        c[i] = fma(-t, c[i - 1], c[i])
    end
    c[n - 1] = c[n - 1] / b[n - 1]                # back substitution
    for i in (n - 2):-1:2
        c[i] = fma(-d[i], c[i + 1], c[i]) / b[i]
    end
    c[1] = c[n] = 0.0                             # the natural ends
    b[1] = fma(-d[1], c[2], (y[2] - y[1]) / d[1])
    d[1] = c[2] / d[1]
    b[n] = fma(d[n - 1], c[n - 1], (y[n] - y[n - 1]) / d[n - 1])
    for i in 2:(n - 1)
        b[i] = fma(-d[i], fma(2.0, c[i], c[i + 1]), (y[i + 1] - y[i]) / d[i])
        d[i] = (c[i + 1] - c[i]) / d[i]
        c[i] = 3.0 * c[i]
    end
    return b, c, d
end

"""
    r_hyman_spline(x, y) -> (b, c, d)

The coefficients of R's monotone interpolating spline
(`splinefun(method = "hyman")`), for sorted, distinct `x` and monotone `y`:
the fmm spline's slopes filtered as Hyman (1983) proposes, then the cubic
coefficients recomputed from them (R's `hyman_filter` and `spl_coef_conv`,
in R's vector arithmetic).
"""
function r_hyman_spline(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    b, c, d = r_fmm_spline(x, y)
    n = length(x)
    ss = diff(y) ./ diff(x)
    S0, S1 = vcat(ss[1], ss), vcat(ss, ss[n - 1])
    t1 = min.(abs.(S0), abs.(S1))
    sig = [S0[i] * S1[i] > 0 ? S1[i] : b[i] for i in 1:n]
    for i in 1:n
        b[i] = sig[i] >= 0 ? min(max(0.0, b[i]), 3 * t1[i]) : max(min(0.0, b[i]), -3 * t1[i])
    end
    h = diff(x)
    yd = -diff(y)
    b0, b1 = b[1:(n - 1)], b[2:n]
    cc = @. -(3 * yd + (2 * b0 + b1) * h) / h^2
    c1 = (3 * yd[n - 1] + (b0[n - 1] + 2 * b1[n - 1]) * h[n - 1]) / h[n - 1]^2
    dd = @. (2 * yd / h + b0 + b1) / h^2
    return b, vcat(cc, c1), vcat(dd, dd[n - 1])
end

"""
    r_spline_eval(x, y, b, c, d, u)

The spline with knots `x` and coefficients `(y, b, c, d)` at the points `u`,
as R's `spline_eval` evaluates them: the interval found for one point is kept
for the next while it still contains it, so a point on a knot can be
evaluated from the interval on its left, and the end pieces extend beyond
the knots.
"""
function r_spline_eval(x::AbstractVector{Float64}, y::AbstractVector{Float64}, b::AbstractVector{Float64},
                       c::AbstractVector{Float64}, d::AbstractVector{Float64}, u::AbstractVector{Float64})
    n = length(x)
    v = Vector{Float64}(undef, length(u))
    i = 1
    for (l, ul) in enumerate(u)
        if ul < x[i] || (i < n && x[i + 1] < ul)
            i, j = 1, n + 1                       # R's binary search, 1-based
            while true
                k = (i + j) ÷ 2
                ul < x[k] ? (j = k) : (i = k)
                j > i + 1 || break
            end
        end
        dx = ul - x[i]
        v[l] = fma(dx, fma(dx, fma(dx, d[i], c[i]), b[i]), y[i])
    end
    return v
end

"""
    r_brent_fmin(f, lower, upper, tol)

The minimiser of `f` on `[lower, upper]` by Brent's golden-section and
parabolic search: R's `optimize()` (`Brent_fmin`), step for step with the
fused multiply-adds of R's compiled code.
"""
function r_brent_fmin(f, lower::Float64, upper::Float64, tol::Float64)
    c = (3.0 - sqrt(5.0)) * 0.5
    sqrt_eps = sqrt(eps())
    a, b = lower, upper
    v = fma(c, b - a, a)
    w = x = v
    d = e = 0.0
    fx = f(x)
    fv = fw = fx
    tol3 = tol / 3.0
    while true
        xm = (a + b) * 0.5
        tol1 = fma(sqrt_eps, abs(x), tol3)
        t2 = tol1 * 2.0
        abs(x - xm) <= t2 - (b - a) * 0.5 && break
        p = q = r = 0.0
        if abs(e) > tol1                          # fit a parabola
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = fma(x - v, q, -((x - w) * r))
            q = (q - r) * 2.0
            q > 0.0 ? (p = -p) : (q = -q)
            r = e
            e = d
        end
        if abs(p) >= abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)
            e = x < xm ? b - x : a - x            # a golden-section step
            d = c * e
        else
            d = p / q                             # a parabolic step
            u = x + d
            if u - a < t2 || b - u < t2
                d = x >= xm ? -tol1 : tol1
            end
        end
        u = abs(d) >= tol1 ? x + d : (d > 0.0 ? x + tol1 : x - tol1)
        fu = f(u)
        if fu <= fx
            u < x ? (b = x) : (a = x)
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else
            u < x ? (a = u) : (b = u)
            if fu <= fw || w == x
                v, fv = w, fw
                w, fw = u, fu
            elseif fu <= fv || v == x || v == w
                v, fv = u, fu
            end
        end
    end
    return x
end

"""
    r_character_value(x)

The double that R's `as.numeric(as.character(x))` returns: `as.character`
writes at most 15 significant digits, as many as R's `scientific()`
(format.c) finds, in double arithmetic, that `x` has: `x` scaled to 15
digits by a power of ten and rounded to an integer, its trailing zeros
dropped. That rounding can carry into the last digit kept (so
-14.9513951395139486 is written -14.951395139514), and the digits written
are then `x` correctly rounded to that many.
"""
function r_character_value(x::Float64)
    (iszero(x) || !isfinite(x)) && return x
    R = 15
    r = abs(x)
    kp = floor(Int, log10(r)) - R + 1
    scaled = abs(kp) < 23 ? (kp > 0 ? r / 10.0^kp : kp < 0 ? r * 10.0^(-kp) : r) : r / exp10(Float64(kp))
    if scaled < 10.0^(R - 1)
        scaled *= 10.0
        kp -= 1
    end
    alpha = round(scaled)
    nsig = R
    for _ in 1:R
        alpha /= 10.0
        alpha == floor(alpha) || break
        nsig -= 1
    end
    return Float64(round(BigFloat(x; precision = 256); sigdigits = max(nsig, 1)))
end
