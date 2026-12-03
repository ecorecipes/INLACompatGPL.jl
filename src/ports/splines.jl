# GSL 2.8's interpolating splines as R-INLA's density objects use them, moved
# here from the core's src/marginals/splines.jl (notes/PLAN.md, phase 1d): the
# natural cubic spline (gsl_interp_cspline: second derivative zero at both
# ends, the symmetric tridiagonal system of Engeln-Müllges & Uhlig solved by
# GSL's LDLᵀ) and Steffen's monotone spline (gsl_interp_steffen; Steffen 1990,
# Astron. Astrophys. 239), in the arithmetic of the GSL that R-INLA's
# reference build links (each product fused into the sum or difference it
# appears in, the left one first), with GSL's interval search. The core's
# hook `gsl_interpolant` (behind `GMRFLibSpline`) builds these through
# INLAGPLExt, which also gives the core's `evaluate`, `derivative` and
# `second_derivative` their methods.
module GSLInterp

"""
    Cspline(x, y)

GSL's natural cubic spline (`gsl_interp_cspline`) through sorted knots `x`
(at least 3): second derivative zero at both ends, coefficients from GSL's
LDLᵀ solve of the symmetric tridiagonal system.
"""
struct Cspline
    x::Vector{Float64}
    y::Vector{Float64}
    c::Vector{Float64}
end

function Cspline(x::AbstractVector, y::AbstractVector)
    n = length(x)
    n >= 3 || throw(ArgumentError("a natural cubic spline needs at least 3 knots"))
    m = n - 2
    diag, offdiag, g = zeros(m), zeros(m), zeros(m)
    for i in 1:m
        h_i, h_ip1 = x[i + 1] - x[i], x[i + 2] - x[i + 1]
        g_i = h_i != 0 ? 1 / h_i : 0.0
        g_ip1 = h_ip1 != 0 ? 1 / h_ip1 : 0.0
        offdiag[i] = h_ip1
        diag[i] = 2 * (h_ip1 + h_i)
        g[i] = 3 * fma(y[i + 2] - y[i + 1], g_ip1, -((y[i + 1] - y[i]) * g_i))
    end
    c = zeros(n)
    c[2:(n - 1)] = m == 1 ? [g[1] / diag[1]] : symmetric_tridiagonal_solve(diag, offdiag, g)
    return Cspline(Vector{Float64}(x), Vector{Float64}(y), c)
end

# GSL's solve_tridiag: A = L D Lᵀ, then forward and back substitution.
function symmetric_tridiagonal_solve(diag, offdiag, b)
    N = length(diag)
    α, γ = zeros(N), zeros(N)
    α[1] = diag[1]
    γ[1] = offdiag[1] / α[1]
    for i in 2:(N - 1)
        α[i] = fma(-offdiag[i - 1], γ[i - 1], diag[i])
        γ[i] = offdiag[i] / α[i]
    end
    N > 1 && (α[N] = fma(-offdiag[N - 1], γ[N - 1], diag[N]))
    z = zeros(N)
    z[1] = b[1]
    for i in 2:N
        z[i] = fma(-γ[i - 1], z[i - 1], b[i])
    end
    c = z ./ α
    x = zeros(N)
    x[N] = c[N]
    for i in (N - 1):-1:1
        x[i] = fma(-γ[i], x[i + 1], c[i])
    end
    return x
end

# GSL's interval search (gsl_interp_bsearch): the largest i with x[i] ≤ t,
# within 1:n-1.
knot_interval(x::Vector{Float64}, t::Real) = clamp(searchsortedlast(x, t), 1, length(x) - 1)

function coefficients(s::Cspline, i::Integer)
    dx = s.x[i + 1] - s.x[i]
    dy = s.y[i + 1] - s.y[i]
    b = dy / dx - (dx * fma(2.0, s.c[i], s.c[i + 1])) / 3.0
    d = (s.c[i + 1] - s.c[i]) / (3.0 * dx)
    return (s.y[i], b, s.c[i], d)
end

"""
    evaluate(s, t), derivative(s, t), second_derivative(s::Cspline, t)

The spline's value, first and second derivatives at `t`, as GSL's
`gsl_interp_eval`, `_eval_deriv` and `_eval_deriv2` compute them (the end
pieces continue beyond the knots).
"""
function evaluate(s::Cspline, t::Real)
    i = knot_interval(s.x, t)
    y, b, c, d = coefficients(s, i)
    δ = t - s.x[i]
    return fma(δ, fma(δ, fma(δ, d, c), b), y)
end

function derivative(s::Cspline, t::Real)
    i = knot_interval(s.x, t)
    _, b, c, d = coefficients(s, i)
    δ = t - s.x[i]
    return fma(δ, fma(2.0, c, (3.0 * d) * δ), b)
end

function second_derivative(s::Cspline, t::Real)
    i = knot_interval(s.x, t)
    _, _, c, d = coefficients(s, i)
    return fma(2.0, c, (6.0 * d) * (t - s.x[i]))
end

"""
    Steffen(x, y)

GSL's Steffen spline (`gsl_interp_steffen`): monotone between monotone data,
with one-sided end slopes.
"""
struct Steffen
    x::Vector{Float64}
    a::Vector{Float64}
    b::Vector{Float64}
    c::Vector{Float64}
    d::Vector{Float64}
end

# Steffen's copysign as GSL writes it: the sign of 1 is flipped only for y of
# the opposite sign, so that y = ±0 keeps 1.
steffen_copysign(x, y) = ((x < 0 && y > 0) || (x > 0 && y < 0)) ? -x : x

function Steffen(x::AbstractVector, y::AbstractVector)
    n = length(x)
    slope = zeros(n)
    slope[1] = (y[2] - y[1]) / (x[2] - x[1])
    for i in 2:(n - 1)
        h, h_prev = x[i + 1] - x[i], x[i] - x[i - 1]
        s, s_prev = (y[i + 1] - y[i]) / h, (y[i] - y[i - 1]) / h_prev
        p = fma(s_prev, h, s * h_prev) / (h_prev + h)
        slope[i] = (steffen_copysign(1.0, s_prev) + steffen_copysign(1.0, s)) * min(abs(s_prev), min(abs(s), 0.5 * abs(p)))
    end
    slope[n] = (y[n] - y[n - 1]) / (x[n] - x[n - 1])
    a, b, c, d = zeros(n - 1), zeros(n - 1), zeros(n - 1), zeros(n - 1)
    for i in 1:(n - 1)
        h = x[i + 1] - x[i]
        s = (y[i + 1] - y[i]) / h
        a[i] = (slope[i] + slope[i + 1] - 2 * s) / h / h
        b[i] = (fma(3.0, s, -(2.0 * slope[i])) - slope[i + 1]) / h
        c[i] = slope[i]
        d[i] = y[i]
    end
    return Steffen(Vector{Float64}(x), a, b, c, d)
end

function evaluate(s::Steffen, t::Real)
    i = knot_interval(s.x, t)
    δ = t - s.x[i]
    return fma(δ, fma(δ, fma(δ, s.a[i], s.b[i]), s.c[i]), s.d[i])
end

function derivative(s::Steffen, t::Real)
    i = knot_interval(s.x, t)
    δ = t - s.x[i]
    return fma(δ, fma(2.0, s.b[i], (δ * 3.0) * s.a[i]), s.c[i])
end

function second_derivative(s::Steffen, t::Real)
    i = knot_interval(s.x, t)
    δ = t - s.x[i]
    return fma(2.0, s.b[i], (6.0 * s.a[i]) * δ)
end

end # module GSLInterp
