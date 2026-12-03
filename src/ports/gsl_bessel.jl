# log K₁(x), the modified Bessel function of the second kind of order one, as
# R-INLA's stochvol_nig likelihood evaluates it (GSL's gsl_sf_bessel_lnKnu with
# ν = 1), ported from GSL 2.8's specfunc/bessel_K.c and bessel_temme.c
# (GPL-3.0-or-later) in their order of operations and in the rounding of
# R-INLA's clang-built GSL (a·b + c fused within an expression). Moved from the
# core's src/numerics/gsl_bessel.jl in phase 1b (notes/PLAN.md); the core's
# extension INLAGPLExt calls it outside the library's domain.
#
# K₁ = K_{μ+1} with μ = 0, so it is the second value of the pair
# (e^x K_μ, e^x K_{μ+1}) that GSL computes for |μ| ≤ ½:
#
#  - for x < 2, by Temme's series (Temme 1975, J. Comput. Phys. 19, 324,
#    eqs. 2.7–2.12), with Temme's functions g₁(μ) = (1/Γ(1-μ) - 1/Γ(1+μ))/(2μ)
#    and g₂(μ) = (1/Γ(1-μ) + 1/Γ(1+μ))/2 from Chebyshev expansions in 4|μ| - 1;
#  - for x ≥ 2, by Steed's algorithm for the continued fraction CF2 in Temme's
#    form (Temme 1975, eqs. 3.1–3.5; Barnett et al. 1974, Comput. Phys.
#    Commun. 8, 377).
#
# Exponentials and logarithms are Julia's, which agree with the C library
# behind R-INLA's GSL (Apple's libm) except, rarely, in the last bit.

# Chebyshev coefficients (c₀/2 + Σ cₖTₖ(t), t = 4μ - 1, 0 ≤ μ ≤ ½) of g₁ and
# g₂, with 14 and 15 terms: Gauss–Chebyshev quadrature with 200 nodes in
# 512-bit arithmetic, rounded.
const TEMME_G1_CHEBYSHEV = (-1.145164083662683, 0.006360853113470843, 0.0018624519300720684, 0.0001528330858734535,
                            1.7017464011802038e-5, -6.459750292334725e-7, -5.181984843251938e-8,
                            4.518909289485818e-10, 3.243322737102087e-11, 6.830943402494752e-13,
                            2.8353502755172103e-14, -7.98839057693236e-16, -3.372667730077195e-17,
                            -3.658633480921052e-20)
const TEMME_G2_CHEBYSHEV = (1.8826455249496719, -0.07749065839616752, -0.01825671484732493, 0.0006338030209074896,
                            7.62290543508729e-5, -9.550164756172044e-7, -8.892726810788635e-8,
                            -1.9521334772319614e-9, -9.400305273588516e-11, 4.687513384953239e-12,
                            2.265853574692576e-13, -1.1725509698488015e-15, -7.044133820024522e-17,
                            -2.4377878310107696e-18, -7.52252432182539e-20)

# g₁(0) and g₂(0) as GSL evaluates them (gsl_sf_temme_gamma at μ = 0: the
# series above at t = -1 by `chebyshev_series`, incomplete_gamma.jl).
const TEMME_G1_0 = -0.5772156649015329
const TEMME_G2_0 = 1.0

# e^x K₁(x) for 0 < x < 2 (gsl_sf_bessel_K_scaled_temme with μ = 0): the
# series Σ cₖfₖ and Σ cₖhₖ, cₖ = (x²/4)ᵏ/k!, stopped when a term of the first
# falls below ε/2 of its sum, give e^{-x}K₀ and (x/2) e^{-x}K₁.
function gsl_bessel_K1_scaled_temme(x::Float64)
    half_x = x * 0.5
    ln_half_x = log(half_x)
    g_1pnu = 1.0 / TEMME_G2_0
    fk = TEMME_G1_0 + (-ln_half_x) * TEMME_G2_0
    pk = 0.5 * g_1pnu
    qk = 0.5 * g_1pnu
    ck = 1.0
    half_x2 = half_x * half_x
    sum0, sum1 = fk, pk
    for k in 1:15000
        kf = Float64(k)
        fk = (qk + fma(kf, fk, pk)) / Float64(k * k)
        ck *= half_x2 / kf
        pk /= kf
        qk /= kf
        hk = fma(-kf, fk, pk)
        del0 = ck * fk
        sum0 += del0
        sum1 += ck * hk
        abs(del0) < (abs(sum0) * 0.5) * eps() && break
    end
    return exp(x) * ((sum1 + sum1) / x)
end

# e^x K₁(x) for x ≥ 2 (gsl_sf_bessel_K_scaled_steed_temme_CF2 with μ = 0):
# Steed's evaluation of CF2 gives h = K₁/K₀ - (x + ½)/x terms and the sum s
# of Temme's series for e^x K₀ √(2x/π).
function gsl_bessel_K1_scaled_cf2(x::Float64)
    bi = (x + 1.0) + (x + 1.0)
    di = 1.0 / bi
    delhi = hi = di
    qi, qip1 = 0.0, 1.0
    ai = -0.25
    ci = Qi = 0.25
    s = fma(Qi, delhi, 1.0)
    for i in 2:10000
        ai = fma(Float64(i - 1), -2.0, ai)
        ci = -(ai * ci) / i
        qi, qip1 = qip1, fma(-bi, qip1, qi) / ai
        Qi = fma(ci, qip1, Qi)
        bi += 2.0
        di = 1.0 / fma(ai, di, bi)
        delhi *= fma(bi, di, -1.0)
        hi += delhi
        dels = Qi * delhi
        s += dels
        abs(dels / s) < eps() && break
    end
    hi *= 0.25
    K0 = sqrt(Float64(π) / (x + x)) / s
    return (K0 * ((x + 0.5) - hi)) / x
end

"""
    gsl_bessel_lnK1(x)

`log K₁(x)` for `x > 0` by GSL 2.8's methods in its order of operations,
`log(eˣK₁(x)) - x` with `eˣK₁` from Temme's series below 2 and Steed's
continued fraction above. It differs from GSL's library in the last bits for
about 0.2% of arguments (the exponentials and logarithms), and gives `NaN`
for `x ≤ 0`.
"""
function gsl_bessel_lnK1(x::Float64)
    x > 0 || return NaN
    K = x < 2.0 ? gsl_bessel_K1_scaled_temme(x) : gsl_bessel_K1_scaled_cf2(x)
    return log(abs(K)) - x
end
