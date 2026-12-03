# The line search of R-INLA's θ optimiser: GSL 2.8's (Fletcher's bracketing
# and sectioning with cubic interpolation, GSL's linear_minimize.c and
# linear_wrapper.c), as R-INLA modified it in gmrflib/bfgs3.c and bfgs4.c
# (where sectioning stalls, the minimum of a robust quadratic fit to the
# values and slopes seen, which the caller supplies), and that robust fit
# (gsl_multifit_robust below), moved here from the core's
# src/inference/inla_linesearch.jl (notes/PLAN.md, phase 1c), in the arithmetic
# of R-INLA's GCC-built GMRFLib and GSL. Used by GSL's memoryless BFGS
# (inla_optimizer.jl); the core's hook `bisquare_regression` calls the robust
# fit through INLAGPLExt.
module GSLLineSearch

using ..GSLBLAS: ddot, daxpy!

# GSL's ε^{1/5} (gsl_machine.h).
const GSL_ROOT5_DBL_EPSILON = 7.4009597974140505e-04

"""
    LineFunction(value, gradient, value_and_gradient, x, f, g, p)

`φ(α) = f(x + αp)` and its slope `φ'(α) = ∇f(x + αp)⋅p` along a search line,
with GSL's caching: the last position, value, gradient and slope are each
remembered together with the `α` they belong to, so that no point is
evaluated twice. `value_and_gradient(x)` may return an estimate of `f`
(R-INLA's central differences do), which then becomes the cached value.

`x`, `g` and `p` are shared with the optimiser state and updated in place.
"""
mutable struct LineFunction{F, G, FG}
    value::F
    gradient::G
    value_and_gradient::FG
    x::Vector{Float64}
    g::Vector{Float64}
    p::Vector{Float64}
    x_alpha::Vector{Float64}
    g_alpha::Vector{Float64}
    f_alpha::Float64
    df_alpha::Float64
    x_key::Float64
    f_key::Float64
    g_key::Float64
    df_key::Float64
end

function LineFunction(value, gradient, value_and_gradient, x, f, g, p)
    φ = LineFunction(value, gradient, value_and_gradient, x, g, p, copy(x), copy(g), Float64(f), 0.0,
                     0.0, 0.0, 0.0, 0.0)
    φ.df_alpha = ddot(φ.g_alpha, φ.p)
    return φ
end

function move_to!(φ::LineFunction, α)
    α == φ.x_key && return
    φ.x_alpha .= φ.x
    daxpy!(Float64(α), φ.p, φ.x_alpha)
    φ.x_key = α
    return
end

function line_value!(φ::LineFunction, α)
    α == φ.f_key && return φ.f_alpha
    move_to!(φ, α)
    φ.f_alpha = φ.value(φ.x_alpha)
    φ.f_key = α
    return φ.f_alpha
end

function line_slope!(φ::LineFunction, α)
    α == φ.df_key && return φ.df_alpha
    move_to!(φ, α)
    if α != φ.g_key
        φ.g_alpha .= φ.gradient(φ.x_alpha)
        φ.g_key = α
    end
    φ.df_alpha = ddot(φ.g_alpha, φ.p)
    φ.df_key = α
    return φ.df_alpha
end

function line_value_and_slope!(φ::LineFunction, α)
    α == φ.f_key && α == φ.df_key && return (φ.f_alpha, φ.df_alpha)
    if α == φ.f_key || α == φ.df_key
        return (line_value!(φ, α), line_slope!(φ, α))
    end
    move_to!(φ, α)
    f, g = φ.value_and_gradient(φ.x_alpha)
    φ.f_alpha = f
    φ.g_alpha .= g
    φ.f_key = φ.g_key = α
    φ.df_alpha = ddot(φ.g_alpha, φ.p)
    φ.df_key = α
    return (φ.f_alpha, φ.df_alpha)
end

# After a step: the line now starts at the new position (`φ.x`, `φ.g` already
# updated) and points along the new `φ.p`; the value at α = 0 is the one cached.
function change_direction!(φ::LineFunction)
    φ.x_alpha .= φ.x
    φ.x_key = 0.0
    φ.f_key = 0.0
    φ.g_alpha .= φ.g
    φ.g_key = 0.0
    φ.df_alpha = ddot(φ.g_alpha, φ.p)
    φ.df_key = 0.0
    return φ
end

"""
    LineSearchConstants(; ρ = 0.01, σ = 0.1, τ1 = 9, τ2 = 0.05, τ3 = 0.5, order = 3)

Fletcher's constants: sufficient decrease `ρ`, curvature `σ`, extrapolation
`τ1`, and the sectioning margins `τ2` and `τ3`; `order = 3` interpolates with
cubics where slopes are known.
"""
Base.@kwdef struct LineSearchConstants
    ρ::Float64 = 0.01
    σ::Float64 = 0.1
    τ1::Float64 = 9.0
    τ2::Float64 = 0.05
    τ3::Float64 = 0.5
    order::Int = 3
end

"""
    fletcher_line_search(φ, constants, α1, fallback)

Fletcher's line search for `min φ(α)` from the trial step `α1`, returning the
accepted `α`. A point is accepted when `φ(α) ≤ φ(0) + ραφ'(0)` and
`|φ'(α)| ≤ -σφ'(0)`. Bracketing extrapolates until the minimum is bracketed;
sectioning then shrinks the bracket by interpolation. Bracketing and
sectioning share 50 iterations; if they run out, `α = 0` (no move).

R-INLA replaces GSL's round-off failure in sectioning (when
`(a - α)φ'(a) ≤ ε^{1/5}`) by `fallback(α, φ, αd, φd)`, the minimum of a
robust quadratic fit to the values `φ` (at `α`) and slopes `φd` (at `αd`)
seen.
"""
function fletcher_line_search(φ::LineFunction, c::LineSearchConstants, α1::Real, fallback)
    f0, fp0 = line_value_and_slope!(φ, 0.0)
    values_at, values = [0.0], [f0]
    slopes_at, slopes = [0.0], [fp0]
    α, α_prev = Float64(α1), 0.0
    f_prev, fp_prev = f0, fp0
    a, fa, fpa = 0.0, f0, fp0
    b, fb, fpb = α, 0.0, 0.0
    iterations_left = 50
    sectioning = false
    while iterations_left > 0
        iterations_left -= 1
        fα = line_value!(φ, α)
        push!(values_at, α)
        push!(values, fα)
        if fα > fma(α * c.ρ, fp0, f0) || fα >= f_prev
            a, fa, fpa = α_prev, f_prev, fp_prev
            b, fb, fpb = α, fα, NaN
            sectioning = true
            break
        end
        fpα = line_slope!(φ, α)
        push!(slopes_at, α)
        push!(slopes, fpα)
        abs(fpα) <= -c.σ * fp0 && return α
        if fpα >= 0
            a, fa, fpa = α, fα, fpα
            b, fb, fpb = α_prev, f_prev, fp_prev
            sectioning = true
            break
        end
        Δ = α - α_prev
        α_next = interpolate(α_prev, f_prev, fp_prev, α, fα, fpα, α + Δ, fma(c.τ1, Δ, α), c.order)
        α_prev, f_prev, fp_prev = α, fα, fpα
        α = α_next
    end
    sectioning || return 0.0
    while iterations_left > 0
        iterations_left -= 1
        Δ = b - a
        α = interpolate(a, fa, fpa, b, fb, fpb, fma(c.τ2, Δ, a), fma(-c.τ3, Δ, b), c.order)
        fα = line_value!(φ, α)
        push!(values_at, α)
        push!(values, fα)
        if (a - α) * fpa <= GSL_ROOT5_DBL_EPSILON
            return fallback(values_at, values, slopes_at, slopes)
        end
        if fα > fma(c.ρ * α, fp0, f0) || fα >= fa
            b, fb, fpb = α, fα, NaN
        else
            fpα = line_slope!(φ, α)
            push!(slopes_at, α)
            push!(slopes, fpα)
            abs(fpα) <= -c.σ * fp0 && return α
            if ((b - a) >= 0 && fpα >= 0) || ((b - a) <= 0 && fpα <= 0)
                b, fb, fpb = a, fa, fpa
            end
            a, fa, fpa = α, fα, fpα
        end
    end
    return 0.0
end

"""
    parallel_line_search(φ, constants, α1, sectioning)

The line search of R-INLA's bfgs4.c (`control.inla`'s `parallel.linesearch`)
for `min φ(α)` from the trial step `α1`: Fletcher's bracketing, as
[`fletcher_line_search`](@ref)'s, for at most 25 trial steps, accepting a
step that meets both conditions; otherwise the bracket `[a, b]` it has
found (`[0, α1]` if it ran out) goes to `sectioning(a, b, αd, φd, x, p)`,
with the slopes `φd` seen at `αd` and the line's origin `x` and direction
`p`, which returns the step (R-INLA's parallel sectioning, in the core).
"""
function parallel_line_search(φ::LineFunction, c::LineSearchConstants, α1::Real, sectioning)
    f0, fp0 = line_value_and_slope!(φ, 0.0)
    slopes_at, slopes = [0.0], [fp0]
    α, α_prev = Float64(α1), 0.0
    f_prev, fp_prev = f0, fp0
    a, b = 0.0, α
    for _ in 1:25
        fα = line_value!(φ, α)
        if fα > fma(α * c.ρ, fp0, f0) || fα >= f_prev
            a, b = α_prev, α
            break
        end
        fpα = line_slope!(φ, α)
        push!(slopes_at, α)
        push!(slopes, fpα)
        abs(fpα) <= -c.σ * fp0 && return α
        if fpα >= 0
            a, b = α, α_prev
            break
        end
        Δ = α - α_prev
        α_next = interpolate(α_prev, f_prev, fp_prev, α, fα, fpα, α + Δ, fma(c.τ1, Δ, α), c.order)
        α_prev, f_prev, fp_prev = α, fα, fpα
        α = α_next
    end
    return sectioning(a, b, slopes_at, slopes, φ.x, φ.p)
end

# The minimiser over α ∈ [xmin, xmax] of the cubic (slopes at both ends known)
# or quadratic interpolant of φ on [a, b], computed on z = (α - a)/(b - a).
function interpolate(a, fa, fpa, b, fb, fpb, xmin, xmax, order)
    Δ = b - a
    zmin, zmax = minmax((xmin - a) / Δ, (xmax - a) / Δ)
    z = if order > 2 && isfinite(fpb)
        interpolate_cubic(fa, fpa * Δ, fb, fpb, Δ, zmin, zmax)
    else
        interpolate_quadratic(fa, fpa * Δ, fb, zmin, zmax)
    end
    return fma(z, Δ, a)
end

# Minimum on [zl, zh] of q(z) = f0 + fp0 z + (f1 - f0 - fp0) z².
function interpolate_quadratic(f0, fp0, f1, zl, zh)
    q(z) = fma(z, fma(z, f1 - f0 - fp0, fp0), f0)
    zmin, qmin = zl, q(zl)
    q(zh) < qmin && ((zmin, qmin) = (zh, q(zh)))
    curvature = 2 * (f1 - f0 - fp0)
    if curvature > 0
        z = -fp0 / curvature
        zl < z < zh && q(z) < qmin && (zmin = z)
    end
    return zmin
end

# Minimum on [zl, zh] of the Hermite cubic with values f0, f1 and slopes fp0,
# fp1 = Δ fpb at z = 0 and 1, over the end points and interior stationary
# points. As in R-INLA's build, the product Δ fpb is fused into both
# coefficients rather than rounded first; near a double root of the cubic's
# derivative the minimiser is very sensitive to these last bits.
function interpolate_cubic(f0, fp0, f1, fpb, Δ, zl, zh)
    η = fma(-Δ, fpb, fma(3.0, f1 - f0, -(2 * fp0)))
    ξ = fma(-2.0, f1 - f0, fma(Δ, fpb, fp0))
    cubic(z) = fma(z, fma(z, fma(z, ξ, η), fp0), f0)
    zmin, cmin = zl, cubic(zl)
    candidates = [zh]
    nroots, z0, z1 = quadratic_roots(3ξ, 2η, fp0)
    nroots >= 1 && zl < z0 < zh && push!(candidates, z0)
    nroots == 2 && zl < z1 < zh && push!(candidates, z1)
    for z in candidates
        y = cubic(z)
        y < cmin && ((zmin, cmin) = (z, y))
    end
    return zmin
end

"""
    quadratic_roots(a, b, c)

Real roots of `a x² + b x + c = 0` as `(n, x0, x1)` with `x0 ≤ x1`, following
`gsl_poly_solve_quadratic` (a double root counts twice; with `a = 0` the
linear root is `x0`).
"""
function quadratic_roots(a, b, c)
    if a == 0
        b == 0 && return (0, NaN, NaN)
        return (1, -c / b, NaN)
    end
    disc = fma(b, b, -(4 * a * c))
    if disc > 0
        if b == 0
            r = sqrt(-c / a)
            return (2, -r, r)
        end
        temp = -0.5 * (b + sign(b) * sqrt(disc))
        r1, r2 = temp / a, c / temp
        return r1 < r2 ? (2, r1, r2) : (2, r2, r1)
    elseif disc == 0
        return (2, -0.5 * b / a, -0.5 * b / a)
    end
    return (0, NaN, NaN)
end

end # module GSLLineSearch

# GSL 2.8's robust linear regression (gsl_multifit_robust) with Tukey's
# bisquare weights, as the line search uses it when sectioning stalls:
# iteratively reweighted least squares (Street, Carroll & Ruppert, 1988;
# DuMouchel & O'Brien, 1989) on the truncated SVD of the column-balanced
# matrix, in the arithmetic of R-INLA's GCC-built GSL.
module GSLMultifit

using ..GSLBLAS: ddot
using ..GSLLinalg: SV_decomp_mod

"""
    robust_bisquare(X, y; tune = 4.685, maxiter = 100) -> (c, converged)

The coefficients `c` of `y ≈ X c` by robust regression with Tukey's
bisquare weights, as `gsl_multifit_robust` computes them: residuals adjusted
by their leverage `1/√(1 - h)`, scaled by a MAD estimate of σ (ignoring the
`p - 1` smallest) times `tune`; iteration stops when every coefficient
changes by at most `√ε` relative. Each least-squares fit is the truncated
SVD of the column-balanced (weighted) matrix. Also returns whether the
coefficients converged.
"""
function robust_bisquare(X::AbstractMatrix, y::AbstractVector; tune::Real = 4.685, maxiter::Integer = 100)
    n, p = size(X)
    σ_lower = 1e-6 * sample_sd(y)
    σ_lower == 0 && (σ_lower = 1.0)
    U, S, V, D = balanced_svd(X)
    c = svd_least_squares(U, S, V, D, y)
    resfac = [1.0 / sqrt(1.0 - min(ddot(view(U, i, :), view(U, i, :)), 0.9999)) for i in 1:n]
    r = linear_residuals(X, y, c)
    sqrt_eps = 1.4901161193847656e-08               # GSL_SQRT_DBL_EPSILON
    for _ in 1:maxiter
        r .*= resfac
        σ = mad_sigma(r, p)
        r .*= 1.0 / ((σ > σ_lower ? σ : σ_lower) * tune)
        w = [abs(ri) < 1 ? fma(-ri, ri, 1.0) * fma(-ri, ri, 1.0) : 0.0 for ri in r]
        c_prev = c
        sw = sqrt.(w)
        c = svd_least_squares(balanced_svd(X .* sw)..., y .* sw)
        r = linear_residuals(X, y, c)
        any(abs(c[i] - c_prev[i]) > sqrt_eps * max(abs(c_prev[i]), abs(c[i])) for i in 1:p) || return (c, true)
    end
    return (c, false)
end

# MAD estimate of σ from the residuals, ignoring the p - 1 smallest |r|.
function mad_sigma(r, p)
    a = sort(abs.(r))[p:end]
    m = length(a)
    med = isodd(m) ? a[(m + 1) ÷ 2] : (a[m ÷ 2] + a[m ÷ 2 + 1]) / 2.0
    return med / 0.6745
end

# The sample standard deviation by the running mean and variance updates.
function sample_sd(y::AbstractVector)
    mean, variance = 0.0, 0.0
    for (i, v) in enumerate(y)
        mean += (v - mean) / i
    end
    for (i, v) in enumerate(y)
        δ = v - mean
        variance += fma(δ, δ, -variance) / i
    end
    n = length(y)
    return sqrt(variance * (n / (n - 1)))
end

# The SVD of X with its columns scaled by powers of 2 to unit 1-norms;
# returns the factors and the scales D.
function balanced_svd(X::AbstractMatrix)
    A = Matrix{Float64}(X)
    D = ones(size(A, 2))
    for j in axes(A, 2)
        s = 0.0
        for x in view(A, :, j)
            s += abs(x)
        end
        (s == 0 || !isfinite(s)) && continue
        f = 1.0
        while s > 1.0
            s /= 2.0
            f *= 2.0
        end
        while s < 0.5
            s *= 2.0
            f /= 2.0
        end
        D[j] = f
        f != 1.0 && (view(A, :, j) .*= 1.0 / f)
    end
    U, S, V = SV_decomp_mod(A)
    return U, S, V, D
end

# The least-squares solution V S⁺ Uᵀ y of the balanced problem, unscaled,
# with singular values below ε times the largest discarded.
function svd_least_squares(U, S, V, D, y)
    n, p = size(U)
    Uty = zeros(p)
    for j in 1:n
        y[j] == 0 && continue
        for i in 1:p
            Uty[i] = fma(y[j], U[j, i], Uty[i])
        end
    end
    W = copy(V)
    for j in 1:p
        view(W, :, j) .*= S[j] <= eps() * S[1] ? 0.0 : 1.0 / S[j]
    end
    c = zeros(p)
    for i in 1:p
        t = 0.0
        for j in 1:p
            t = fma(Uty[j], W[i, j], t)
        end
        c[i] = fma(1.0, t, 0.0)
    end
    return c ./ D
end

# r = y - X c with each row's dot product accumulated in order.
function linear_residuals(X, y, c)
    r = Vector{Float64}(y)
    for i in axes(X, 1)
        t = 0.0
        for j in axes(X, 2)
            t = fma(c[j], X[i, j], t)
        end
        r[i] = fma(-1.0, t, r[i])
    end
    return r
end

end # module GSLMultifit
