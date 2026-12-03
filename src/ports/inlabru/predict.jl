# summarise's Monte Carlo moments (from the core's src/bru/predict.jl;
# before phase 3 its compat_summary.jl).

"""
    Inlabru.summary_moments(X, m, s)

inlabru's skewness, excess kurtosis and Monte Carlo standard errors of each
row of samples `X` (`N` columns) with means `m` and standard deviations `s`,
as its `summarise` computes them: the third and fourth standardised
moments scaled by `(N/(N-1))³` and `(N/(N-1))⁴` (the scaling of the
variance, not of the standard deviation, so they exceed the moment
estimators by `(N/(N-1))^{3/2}` and `(N/(N-1))²`), the kurtosis at least
`skew² - 2`, the standard deviation's error with Rao's `2N/(N-1)` for 2,
and the mean's error including twice the standard deviation's. Returns
`(skew, ekurtosis, mean_err, sd_err)`.
"""
function summary_moments(X::AbstractMatrix, m::AbstractVector, s::AbstractVector)
    N = size(X, 2)
    rowmean(A) = vec(sum(A; dims = 2) ./ N)
    z = (X .- m) ./ s
    skew = rowmean(z .^ 3 .* (N / (N - 1))^3)
    ekurtosis = max.(skew .^ 2 .- 2, rowmean(z .^ 4 .* (N / (N - 1))^4 .- 3))
    sd_err = sqrt.(max.(0, ekurtosis .+ 2N / (N - 1))) .* s ./ sqrt(4N)
    return skew, ekurtosis, (s .+ sd_err .* 2) ./ sqrt(N), sd_err
end
