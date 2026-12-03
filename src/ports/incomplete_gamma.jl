# The Poisson distribution function as R-INLA's GSL evaluates it for PIT values
# and residual signs: GSL 2.8's `gsl_cdf_poisson_P(k, μ) = Q(k + 1, μ)`, the
# regularised upper incomplete gamma function, by the methods GSL chooses for
# integer a = k + 1 and μ ≤ 10⁴ (R-INLA switches to a normal approximation
# above), ported from GSL's specfunc/gamma_inc.c, gamma.c and log.c
# (GPL-3.0-or-later) in their order of operations and in the rounding of
# R-INLA's clang-built GSL (`-ffp-contract=on`: a·b + c fused within an
# expression). Moved from the core's src/numerics/incomplete_gamma.jl in phase
# 1b (notes/PLAN.md); the core's extension INLAGPLExt calls it where GSL's
# library would report an underflow.
#
# Methods: the series P(a, x) = D(a, x) Σₙ xⁿ/((a+1)⋯(a+n)), with the
# dominant part D(a, x) = xᵃe⁻ˣ/Γ(a+1) (Abramowitz & Stegun 6.5.29), and the
# continued fraction Q(a, x) = D(a, x)(a/x)F(a, x) (A&S 6.5.31) evaluated by
# the modified Lentz algorithm (Thompson & Barnett 1986, J. Comput. Phys. 64,
# 490). log Γ by Lanczos' approximation (Lanczos 1964, SIAM J. Numer. Anal.
# B 1, 86) with g = 7 and nine terms (Godfrey's coefficients); for a ≥ 10,
# D(a, x) by Temme's scaled form exp(a(log(x/a) - x/a + 1))/(√(2πa) Γ*(a)),
# with Γ*(a) = Γ(a)/(√(2π/a) (a/e)ᵃ) from Stirling's series and
# log(1 + μ) - μ from its Chebyshev expansion. Exponentials and logarithms are
# Julia's, which agree with the C library behind R-INLA's GSL (Apple's libm)
# except in the last bit of about 1% of exponentials, so the results agree
# with GSL's to about one unit in the last place.

# Lanczos' coefficients for g = 7, nine terms.
const LANCZOS_7 = (0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
                   -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
                   1.5056327351493116e-7)
const LOG_ROOT_TWO_PI = 0.9189385332046727418

# log Γ(x) for an integer x ≥ 2 (gsl_sf_lngamma_e): 0 at x = 2, otherwise
# Lanczos' approximation.
function gsl_lngamma_integer(x::Float64)
    x == 2.0 && return 0.0
    z = x - 1.0
    Ag = LANCZOS_7[1]
    for k in 1:8
        Ag += LANCZOS_7[k + 1] / (z + k)
    end
    term1 = (z + 0.5) * log((z + 7.5) / ℯ)
    term2 = LOG_ROOT_TWO_PI + log(Ag)
    return term1 + (term2 - 7.0)
end

# Chebyshev coefficients (c₀/2 + Σ cₖTₖ) of f(t) = (log(1 + x) - x)/x² with
# x = (4t - 1)/(2(4 - t)), |x| < 1/2: Gauss–Chebyshev quadrature with 400
# nodes in 512-bit arithmetic, rounded.
const LOG1P_MX_CHEBYSHEV = (-1.121002313237441, 0.19553462773379388, -0.01467470453808084, 0.0016667825047436548,
                            -0.0001854335614770037, 2.280154021771635e-5, -2.803125311663352e-6,
                            3.593656887252216e-7, -4.624185704106206e-8, 6.082263745940399e-9,
                            -8.033982442481579e-10, 1.0751718277499374e-10, -1.4445310914224613e-11,
                            1.9573912180610338e-12, -2.6614436796793063e-13, 3.6402634315269587e-14,
                            -4.9937495922755005e-15, 6.880289021884681e-16, -9.503412979480427e-17,
                            1.3170135013050997e-17)

# Clenshaw's recurrence on [-1, 1] (cheb_eval_e).
function chebyshev_series(c, x)
    y = (fma(2.0, x, 1.0) - 1.0) / 2.0
    y2 = 2.0 * y
    d = dd = 0.0
    for j in length(c):-1:2
        d, dd = fma(y2, d, -dd) + c[j], d
    end
    return fma(0.5, c[1], fma(y, d, -dd))
end

# log(1 + x) - x (gsl_sf_log_1plusx_mx_e).
function gsl_log1p_mx(x::Float64)
    if abs(x) < 7.4009597974140505e-4
        t = fma(x, fma(x, fma(x, fma(x, -1.0 / 10.0, 1.0 / 9.0), -1.0 / 8.0), 1.0 / 7.0), -1.0 / 6.0)
        return (x * x) * fma(x, fma(x, fma(x, fma(x, t, 1.0 / 5.0), -1.0 / 4.0), 1.0 / 3.0), -0.5)
    elseif abs(x) < 0.5
        return (x * x) * chebyshev_series(LOG1P_MX_CHEBYSHEV, (0.5 * fma(8.0, x, 1.0)) / (x + 2.0))
    end
    return log(1.0 + x) - x
end

# Γ*(x) for x ≥ 10 (gsl_sf_gammastar_e): Stirling's series for log Γ*.
function gsl_gammastar(x::Float64)
    if x < 8192.0
        y = 1.0 / (x * x)
        ser = fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, -3617.0 / 122400.0, 1.0 / 156.0), -691.0 / 360360.0),
                                                     1.0 / 1188.0), -1.0 / 1680.0), 1.0 / 1260.0), -1.0 / 360.0),
                  1.0 / 12.0)
        return exp(ser / x)
    elseif x < 1.0 / eps()
        xi = 1.0 / x
        return fma(xi / 12.0, fma(xi / 24.0, fma(-xi, fma(571.0 / 8640.0, xi, 139.0 / 180.0), 1.0), 1.0), 1.0)
    end
    return 1.0
end

# D(a, x) = xᵃe⁻ˣ/Γ(a + 1) (gamma_inc_D).
function gsl_gamma_inc_dominant(a::Float64, x::Float64)
    a < 10.0 && return exp(fma(a, log(x), -x) - gsl_lngamma_integer(a + 1.0))
    if x < 0.5 * a
        u = x / a
        ln_term = (log(u) - u) + 1.0
    else
        ln_term = gsl_log1p_mx((x - a) / a)
    end
    return exp(a * ln_term) / sqrt((2.0 * π) * a) / gsl_gammastar(a)
end

# P(a, x) by its series (gamma_inc_P_series), for x ≤ a + 10⁴.
function gsl_gamma_inc_P_series(a::Float64, x::Float64)
    D = gsl_gamma_inc_dominant(a, x)
    nlow = x > a ? unsafe_trunc(Int, x - a) : 0
    total = term = 1.0
    n = 1
    while n < nlow
        term *= x / (a + n)
        total += term
        n += 1
    end
    while n < 10000
        term *= x / (a + n)
        total += term
        abs(term / total) < eps() && break
        n += 1
    end
    return D * total
end

# Q(a, x) by the continued fraction (gamma_inc_Q_CF, gamma_inc_F_CF).
function gsl_gamma_inc_Q_CF(a::Float64, x::Float64)
    small = eps()^3
    hn, Cn, Dn = 1.0, 1.0 / small, 1.0
    for n in 2:4999
        an = isodd(n) ? 0.5 * (n - 1) / x : (0.5 * n - a) / x
        Dn = fma(an, Dn, 1.0)
        abs(Dn) < small && (Dn = small)
        Cn = 1.0 + an / Cn
        abs(Cn) < small && (Cn = small)
        Dn = 1.0 / Dn
        δ = Cn * Dn
        hn *= δ
        abs(δ - 1.0) < eps() && break
    end
    return gsl_gamma_inc_dominant(a, x) * (a / x) * hn
end

"""
    gsl_cdf_poisson_P(k, μ)

`P(Y ≤ k)` for `Y ~ Poisson(μ)`, `0 < μ ≤ 10⁴`, by GSL 2.8's methods in its
order of operations: `Q(k + 1, μ)` by the continued fraction for
`μ ≥ k + 1`, otherwise `1 - P(k + 1, μ)` by the series, or by the continued
fraction near `μ ≈ k + 1` for `μ ≥ 20`. It differs from GSL's library in the
last bits for about 0.2% of arguments (the exponentials), and returns what
GSL returns (0 or 1) where the library reports an underflow.
"""
function gsl_cdf_poisson_P(k::Integer, μ::Float64)
    a = Float64(k) + 1.0
    μ >= a && return gsl_gamma_inc_Q_CF(a, μ)
    (μ < 20.0 || μ < 0.5 * a || (μ - a) * (μ - a) >= a) && return 1.0 - gsl_gamma_inc_P_series(a, μ)
    return 1.0 - (1.0 - gsl_gamma_inc_Q_CF(a, μ))
end
