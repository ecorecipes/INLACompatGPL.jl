# inlabru's credible bands of Matérn covariances in R's arithmetic (from the
# core's src/bru/spde_posterior.jl): materncov.bands (R/spde.R) evaluates the
# covariance at points of an ellipse of (log κ, log variance), and on a
# circle wraps the line's covariance round it.

"""
    Inlabru.matern_ellipse(ν, range_mean, range_sd, variance_mean, variance_sd, quantile, n)

The `n` parameter pairs `(κ, variance)` at which inlabru's
`materncov.bands` evaluates the Matérn covariance for its band, as it
computes them in R: `qq = qchisq(quantile, 2)^0.5`, `log κ` between
`log √(8ν) - (m ± s qq)` and the log variance between `m_v ∓ s_v qq`,
weighted by `(1 ∓ cos)/2` and `(1 ∓ sin)/2` of the angles `2πk/n`. R's
`qchisq` (RSession), `^` and the C library's `log`, `exp`, `cos` and `sin`.
"""
function matern_ellipse(ν::Float64, range_mean::Float64, range_sd::Float64, variance_mean::Float64,
                        variance_sd::Float64, quantile::Float64, n::Int)
    qq = r_pow(RSession.qchisq(quantile, 2.0, true, false), 0.5)
    base = r_log(sqrt(8 * ν))
    log_kappa = (base - (range_mean + range_sd * qq), base - (range_mean + range_sd * -qq))
    log_variance = (variance_mean + variance_sd * -qq, variance_mean + variance_sd * qq)
    κ, v = zeros(n), zeros(n)
    for k in 1:n
        angle = 2 * pi * k / n
        ca, sa = r_cos(angle), r_sin(angle)
        κ[k] = r_exp(log_kappa[1] * (1 - ca) / 2 + log_kappa[2] * (ca + 1) / 2)
        v[k] = r_exp(log_variance[1] * (1 - sa) / 2 + log_variance[2] * (sa + 1) / 2)
    end
    return κ, v
end

# R's `%%` of doubles (arithmetic.c's myfmod, R 4.6, built with clang, which
# fuses each product with its difference).
function r_mod(x1::Float64, x2::Float64)
    x2 == 0.0 && return NaN
    if abs(x2) * eps() > 1 && isfinite(x1) && abs(x1) <= abs(x2)
        abs(x1) == abs(x2) && return 0.0
        return (x1 < 0 && x2 > 0) || (x2 < 0 && x1 > 0) ? x1 + x2 : x1
    end
    tmp = fma(-floor(x1 / x2), x2, x1)
    return fma(-floor(tmp / x2), x2, tmp)
end

"""
    Inlabru.matern_s1(covariance, correlation, x, L)

The covariance on a circle of length `L` at distances `x` as inlabru's
`materncov.bands` computes it in R: from the line's `covariance(d)`, the
distances `x %% L` and `|x - L|`, then a turn more each way while the
line's `correlation` at the number of turns times `L` exceeds `1e-3`, at
most ten turns.
"""
function matern_s1(covariance, correlation, x::Vector{Float64}, L::Float64)
    y = [r_mod(xi, L) for xi in x]
    total = covariance(abs.(y)) .+ covariance(abs.(y .- L))
    c0 = only(correlation([0.0]))
    turns = 0
    while c0 > 1e-3 && turns < 10
        turns += 1
        total = total .+ covariance(abs.(y .+ L * turns)) .+ covariance(abs.(y .- L .- L * turns))
        c0 = only(correlation([L * turns]))
    end
    return total
end
