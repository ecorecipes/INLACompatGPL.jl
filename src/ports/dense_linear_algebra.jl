# GSL 2.8's BLAS loops as R-INLA's reference build (GCC, macOS arm64)
# compiles gslcblas: each product fused into the sum it feeds, the left one
# first. Shared by the ports of GSL's linear algebra (below), robust
# regression (inla_linesearch.jl) and multimin (inla_linesearch.jl,
# inla_optimizer.jl).
module GSLBLAS

# The C library's hypot, which GSL calls (Apple's libm on macOS, glibc's on
# Linux, as R-INLA's build links them).
const SYSTEM_LIBM = Sys.isapple() ? "/usr/lib/libSystem.B.dylib" : Sys.islinux() ? "libm.so.6" : Base.libm_name
c_hypot(x::Float64, y::Float64) = ccall((:hypot, SYSTEM_LIBM), Float64, (Float64, Float64), x, y)

# Dot products accumulated in order.
function ddot(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    s = 0.0
    for i in eachindex(x, y)
        s = fma(x[i], y[i], s)
    end
    return s
end

# The scaled 2-norm.
function dnrm2(x::AbstractVector{Float64})
    length(x) == 1 && return abs(x[1])
    scale, ssq = 0.0, 1.0
    for v in x
        v == 0 && continue
        a = abs(v)
        if scale < a
            t = scale / a
            ssq = fma(ssq * t, t, 1.0)
            scale = a
        else
            t = a / scale
            ssq = fma(t, t, ssq)
        end
    end
    return sqrt(ssq) * scale
end

# y ← y + αx.
function daxpy!(α::Float64, x::AbstractVector{Float64}, y::AbstractVector{Float64})
    α == 0 && return y
    for i in eachindex(x, y)
        y[i] = fma(α, x[i], y[i])
    end
    return y
end

identity_matrix(n::Integer) = [i == j ? 1.0 : 0.0 for i in 1:n, j in 1:n]

end # module GSLBLAS

# GSL 2.8's dense linear algebra as R-INLA's reference build computes it, moved
# here from the core's src/numerics/dense_linear_algebra.jl (notes/PLAN.md, phase
# 1c): the Golub–Reinsch SVD (gsl_linalg_SV_decomp, and SV_decomp_mod with a
# QR decomposition first), the symmetric QR eigensolver (gsl_eigen_symmv), the
# Cholesky decomposition and solve (gsl_linalg_cholesky_decomp1, dtrsv) and
# the LU decomposition, solve and inverse (gsl_linalg_LU_*), in GSL's
# arrangement of the textbook algorithms (Golub & Van Loan, *Matrix
# Computations*), with each product fused into the sum or difference it
# appears in (the left one first) and the C library's hypot, so that results
# agree with R-INLA's bit for bit. The core's hooks (`golub_reinsch_svd`,
# `symmetric_eigen`, `gsl_cholesky!`, `gsl_cholesky_solve!`, `gsl_lu_decomp!`,
# `gsl_lu_solve`, `gsl_lu_invert`) call these through INLAGPLExt.
module GSLLinalg

using ..GSLBLAS: c_hypot, ddot, dnrm2, daxpy!, identity_matrix

"""
    householder!(x) -> τ

The Householder reflection `I - τ v vᵀ` (`v[1] = 1`) taking `x` to `β e₁`;
`x` is overwritten by `β` and `v[2:end]` (gsl_linalg_householder_transform).
"""
function householder!(x::AbstractVector{Float64})
    length(x) == 1 && return 0.0
    tail = view(x, 2:length(x))
    xnorm = dnrm2(tail)
    xnorm == 0 && return 0.0
    α = x[1]
    β = -(α >= 0 ? 1.0 : -1.0) * c_hypot(α, xnorm)
    τ = (β - α) / β
    s = α - β
    if abs(s) > floatmin(Float64)
        tail .*= 1 / s
    else
        tail .*= eps() / s
        tail .*= 1 / eps()
    end
    x[1] = β
    return τ
end

# A ← (I - τ v vᵀ) A, through w = Aᵀv (v[1] must be 1).
function reflect_left!(τ::Float64, v::AbstractVector{Float64}, A::AbstractMatrix{Float64})
    τ == 0 && return A
    w = zeros(size(A, 2))
    for k in axes(A, 1)
        v[k] == 0 && continue
        for j in axes(A, 2)
            w[j] = fma(v[k], A[k, j], w[j])
        end
    end
    for i in axes(A, 1)
        t = -τ * v[i]
        for j in axes(A, 2)
            A[i, j] = fma(w[j], t, A[i, j])
        end
    end
    return A
end

# A ← A (I - τ v vᵀ), through w = A v, taking v[1] as 1.
function reflect_right!(τ::Float64, v::AbstractVector{Float64}, A::AbstractMatrix{Float64})
    τ == 0 && return A
    v1, v[1] = v[1], 1.0
    w = zeros(size(A, 1))
    for i in axes(A, 1)
        t = 0.0
        for j in axes(A, 2)
            t = fma(v[j], A[i, j], t)
        end
        w[i] = fma(1.0, t, 0.0)
    end
    for i in axes(A, 1)
        t = -τ * w[i]
        for j in axes(A, 2)
            A[i, j] = fma(v[j], t, A[i, j])
        end
    end
    v[1] = v1
    return A
end

# A ← (I - τ v vᵀ) A with v[1] taken as 1, column by column.
function reflect_columns!(τ::Float64, v::AbstractVector{Float64}, A::AbstractMatrix{Float64})
    τ == 0 && return A
    for j in axes(A, 2)
        w = A[1, j]
        for i in 2:size(A, 1)
            w = fma(A[i, j], v[i], w)
        end
        A[1, j] = fma(-τ, w, A[1, j])
        for i in 2:size(A, 1)
            A[i, j] = fma(-(τ * v[i]), w, A[i, j])
        end
    end
    return A
end

# The reflection with v the first column of A, applied to the identity in A.
function accumulate_reflection!(τ::Float64, A::AbstractMatrix{Float64})
    M, N = size(A)
    if τ == 0
        A[1, :] .= 0.0
        A[:, 1] .= 0.0
        A[1, 1] = 1.0
        return A
    end
    for j in 2:N
        w = 0.0
        for i in 2:M
            w = fma(A[i, j], A[i, 1], w)
        end
        A[1, j] = -τ * w
        for i in 2:M
            A[i, j] = fma(-(τ * A[i, 1]), w, A[i, j])
        end
    end
    for i in 2:M
        A[i, 1] = -τ * A[i, 1]
    end
    A[1, 1] = 1.0 - τ
    return A
end

# The Givens rotation (c, s) taking (a, b) to (r, 0).
function givens_rotation(a::Float64, b::Float64)
    b == 0 && return 1.0, 0.0
    if abs(b) > abs(a)
        t = -a / b
        s = 1 / sqrt(fma(t, t, 1.0))
        return s * t, s
    end
    t = -b / a
    c = 1 / sqrt(fma(t, t, 1.0))
    return c, c * t
end

# Columns p and q of X ← X G, G = [c s; -s c].
function rotate_columns!(X::AbstractMatrix{Float64}, p::Integer, q::Integer, c::Float64, s::Float64)
    for i in axes(X, 1)
        xp, xq = X[i, p], X[i, q]
        X[i, p] = fma(c, xp, -(s * xq))
        X[i, q] = fma(s, xp, c * xq)
    end
    return X
end

function swap_columns!(X::AbstractMatrix, p::Integer, q::Integer)
    for i in axes(X, 1)
        X[i, p], X[i, q] = X[i, q], X[i, p]
    end
    return X
end

# Zero off-diagonal entries negligible next to their diagonal neighbours.
function chop_small_elements!(d::AbstractVector{Float64}, sd::AbstractVector{Float64})
    for i in eachindex(sd)
        abs(sd[i]) < eps() * (abs(d[i]) + abs(d[i + 1])) && (sd[i] = 0.0)
    end
    return sd
end

"""
    SV_decomp(A) -> (U, S, V)

The singular value decomposition `A = U Diagonal(S) Vᵀ` of an `M × N`
matrix, `M ≥ N`, as `gsl_linalg_SV_decomp` computes it (Golub & Van Loan,
Algorithm 8.6.2): Householder bidiagonalisation, then implicit QR steps with
the Wilkinson shift on the bidiagonal blocks, a 2 × 2 block at a time solved
directly, with the singular values made positive and sorted in decreasing
order.
"""
function SV_decomp(A0::AbstractMatrix{<:Real})
    U = Matrix{Float64}(A0)
    M, N = size(U)
    M >= N || throw(ArgumentError("SV_decomp needs M ≥ N"))
    if N == 1
        norm = dnrm2(view(U, :, 1))
        norm != 0 && (view(U, :, 1) .*= 1 / norm)
        return U, [norm], ones(1, 1)
    end
    d, f = bidiagonalise!(U)
    V = unpack_bidiagonal!(U, d, f)
    chop_small_elements!(d, f)
    b = N
    iterations = 0
    while b > 1
        if f[b - 1] == 0 || isnan(f[b - 1])
            b -= 1
            continue
        end
        a = b - 1
        while a > 1 && !(f[a - 1] == 0 || isnan(f[a - 1]))
            a -= 1
        end
        iterations += 1
        iterations > 100N && error("the SVD did not converge")
        db, fb = view(d, a:b), view(f, a:(b - 1))
        norm = max(maximum(abs, db), maximum(abs, fb))
        scale = norm > sqrt(floatmax()) ? norm / sqrt(floatmax()) :
                0 < norm < sqrt(floatmin()) ? norm / sqrt(floatmin()) : 1.0
        if scale != 1
            db .*= 1 / scale
            fb .*= 1 / scale
        end
        svd_qr_step!(db, fb, view(U, :, a:b), view(V, :, a:b))
        chop_small_elements!(db, fb)
        if scale != 1
            db .*= scale
            fb .*= scale
        end
    end
    for j in 1:N
        if d[j] < 0
            V[:, j] .= .-V[:, j]
            d[j] = -d[j]
        end
    end
    for i in 1:N
        k = i
        for j in (i + 1):N
            d[j] > d[k] && (k = j)
        end
        if k != i
            d[i], d[k] = d[k], d[i]
            swap_columns!(U, i, k)
            swap_columns!(V, i, k)
        end
    end
    return U, d, V
end

"""
    SV_decomp_mod(A) -> (U, S, V)

[`SV_decomp`](@ref) for tall matrices, as `gsl_linalg_SV_decomp_mod`
computes it (Golub & Van Loan, §5.4.5): a Householder QR decomposition
`A = Q R` first, then the SVD of `R`, and `U = Q U_R`.
"""
function SV_decomp_mod(A0::AbstractMatrix{<:Real})
    A = Matrix{Float64}(A0)
    M, N = size(A)
    N == 1 && return SV_decomp(A)
    τ = zeros(N)
    for i in 1:N
        v = view(A, i:M, i)
        τ[i] = householder!(v)
        i < N && reflect_columns!(τ[i], v, view(A, i:M, (i + 1):N))
    end
    R = [j >= i ? A[i, j] : 0.0 for i in 1:N, j in 1:N]
    for j in N:-1:1
        accumulate_reflection!(τ[j], view(A, j:M, j:N))
    end
    UR, S, V = SV_decomp(R)
    U = zeros(M, N)
    for i in 1:M
        u = view(U, i, :)
        for j in 1:N
            daxpy!(A[i, j], view(UR, j, :), u)
        end
    end
    return U, S, V
end

# Householder bidiagonalisation of U in place; returns the reflections' τ.
function bidiagonalise!(U::Matrix{Float64})
    M, N = size(U)
    τU, τV = zeros(N), zeros(N - 1)
    for j in 1:N
        v = view(U, j:M, j)
        τU[j] = householder!(v)
        if j < N
            β, v[1] = v[1], 1.0
            reflect_left!(τU[j], v, view(U, j:M, (j + 1):N))
            v[1] = β
            v = view(U, j, (j + 1):N)
            τV[j] = householder!(v)
            j < M && reflect_right!(τV[j], v, view(U, (j + 1):M, (j + 1):N))
        end
    end
    return τU, τV
end

# U, V and the bidiagonal (d, f) from the packed reflections; d and f come in
# holding the reflections' τ.
function unpack_bidiagonal!(U::Matrix{Float64}, d::Vector{Float64}, f::Vector{Float64})
    M, N = size(U)
    V = identity_matrix(N)
    for i in (N - 1):-1:1
        reflect_columns!(f[i], view(U, i, (i + 1):N), view(V, (i + 1):N, (i + 1):N))
    end
    for i in 1:(N - 1)
        f[i] = U[i, i + 1]
    end
    for j in N:-1:1
        τ, d[j] = d[j], U[j, j]
        accumulate_reflection!(τ, view(U, j:M, j:N))
    end
    return V
end

# The eigenvalue of the trailing 2 × 2 block of BᵀB nearer its last entry.
function svd_shift(d, f)
    n = length(d)
    da, db = d[n - 1], d[n]
    fa = n > 2 ? f[n - 2] : 0.0
    fb = f[n - 1]
    ta, tb = fma(da, da, fa * fa), fma(db, db, fb * fb)
    tab = da * fb
    dt = (ta - tb) / 2.0
    da2, db2, fa2, fb2 = da * da, db * db, fa * fa, fb * fb
    P = fma(fa2, fb2, fma(da2, db2, fa2 * db2))
    r1 = (ta + tb) / 2 + c_hypot(dt, tab)
    return dt >= 0 ? (r1 > 0 ? P / r1 : 0.0) : r1
end

# The rotation that makes the columns of [d0 f0; 0 d1] orthogonal.
function schur_rotation(d0, f0, d1)
    apq = 2.0 * d0 * f0
    (d0 == 0 || f0 == 0) && return 1.0, 0.0
    lo, hi = sqrt(floatmin()), sqrt(floatmax())
    if !(lo <= abs(d0) <= hi && lo <= abs(f0) <= hi && lo <= abs(d1) <= hi)
        scale = ldexp(1.0, -(exponent(d0) + exponent(f0) + 2) ÷ 4)
        d0, f0, d1 = d0 * scale, f0 * scale, d1 * scale
        apq = 2.0 * d0 * f0
    end
    apq == 0 && return 1.0, 0.0
    τ = fma(f0, f0, (d1 + d0) * (d1 - d0)) / apq
    t = τ >= 0 ? 1.0 / (τ + c_hypot(1.0, τ)) : -1.0 / (-τ + c_hypot(1.0, τ))
    c = 1.0 / c_hypot(1.0, t)
    return c, t * c
end

# The SVD of a 2 × 2 bidiagonal block, directly.
function svd_2x2!(d, f, U, V)
    d0, f0, d1 = d[1], f[1], d[2]
    if d0 == 0
        c, s = givens_rotation(f0, d1)
        d[1], f[1], d[2] = fma(c, f0, -(s * d1)), fma(s, f0, c * d1), 0.0
        rotate_columns!(U, 1, 2, c, s)
        swap_columns!(V, 1, 2)
    elseif d1 == 0
        c, s = givens_rotation(d0, f0)
        d[1], f[1] = fma(d0, c, -(f0 * s)), 0.0
        rotate_columns!(V, 1, 2, c, s)
    else
        c, s = schur_rotation(d0, f0, d1)
        a11, a21 = fma(c, d0, -(s * f0)), -s * d1
        a12, a22 = fma(s, d0, c * f0), c * d1
        rotate_columns!(V, 1, 2, c, s)
        if c_hypot(a11, a21) < c_hypot(a12, a22)
            a11, a12, a21, a22 = a12, a11, a22, a21
            swap_columns!(V, 1, 2)
        end
        c, s = givens_rotation(a11, a21)
        d[1], f[1], d[2] = fma(c, a11, -(s * a21)), fma(c, a12, -(s * a22)), fma(s, a12, c * a22)
        rotate_columns!(U, 1, 2, c, s)
    end
end

# A zero on the diagonal before the end: rotate it out of its row.
function chase_out_intermediate_zero!(d, f, U, k0)
    n = length(d)
    x, y = f[k0], d[k0 + 1]
    for k in k0:(n - 1)
        c, s = givens_rotation(y, -x)
        rotate_columns!(U, k0, k + 1, c, s)
        d[k + 1] = fma(s, x, c * y)
        k == k0 && (f[k] = fma(c, x, -(s * y)))
        if k < n - 1
            z = f[k + 1]
            f[k + 1] = c * z
            x, y = -s * z, d[k + 2]
        end
    end
end

# A zero at the end of the diagonal: rotate it out of its column.
function chase_out_trailing_zero!(d, f, V)
    n = length(d)
    x, y = d[n - 1], f[n - 1]
    for k in (n - 1):-1:1
        c, s = givens_rotation(x, y)
        rotate_columns!(V, k, n, c, s)
        d[k] = fma(c, x, -(s * y))
        k == n - 1 && (f[k] = fma(s, x, c * y))
        if k > 1
            z = f[k - 1]
            f[k - 1] = c * z
            x, y = d[k - 1], s * z
        end
    end
end

# One implicit QR step on an unreduced bidiagonal block (Golub & Van Loan,
# Algorithm 8.6.1), accumulating the rotations in U and V.
function svd_qr_step!(d, f, U, V)
    n = length(d)
    n == 2 && return svd_2x2!(d, f, U, V)
    for i in 1:(n - 1)
        d[i] == 0 && return chase_out_intermediate_zero!(d, f, U, i)
    end
    d[n] == 0 && return chase_out_trailing_zero!(d, f, V)
    μ = svd_shift(d, f)
    y, z = fma(d[1], d[1], -μ), d[1] * f[1]
    ak = bk = zk = 0.0
    ap, bp, aq = d[1], f[1], d[2]
    for k in 1:(n - 1)
        c, s = givens_rotation(y, z)
        rotate_columns!(V, k, k + 1, c, s)
        bk1 = fma(c, bk, -(s * z))
        ak, bk, zk, ap = fma(c, ap, -(s * bp)), fma(s, ap, c * bp), -s * aq, c * aq
        k > 1 && (f[k - 1] = bk1)
        bp = k < n - 1 ? f[k + 1] : 0.0
        c, s = givens_rotation(ak, zk)
        rotate_columns!(U, k, k + 1, c, s)
        ak, bk, zk, ap, bp = fma(c, ak, -(s * zk)), fma(c, bk, -(s * ap)), -s * bp, fma(s, bk, c * ap), c * bp
        d[k] = ak
        aq = k < n - 1 ? d[k + 2] : 0.0
        y, z = bk, zk
    end
    f[n - 1], d[n] = bk, ap
end

"""
    eigen_symmv(A) -> (λ, V)

Eigenvalues `λ` and eigenvectors (columns of `V`) of the symmetric matrix
`A`, as `gsl_eigen_symmv` computes them (Golub & Van Loan, §8.3):
Householder reduction to tridiagonal form `A = Q T Qᵀ` from the lower
triangle, then implicit QR steps with the Wilkinson shift on the unreduced
blocks, applying the Givens rotations to `Q`, with deflation of negligible
off-diagonal entries. The eigenvalues come out unsorted, and the
eigenvectors carry the algorithm's signs.
"""
function eigen_symmv(A::AbstractMatrix{<:Real})
    N = size(A, 1)
    N == size(A, 2) || throw(DimensionMismatch("matrix is not square: dimensions are $(size(A))"))
    N == 1 && return [Float64(A[1, 1])], ones(1, 1)
    M = Matrix{Float64}(A)
    Q = tridiagonalise!(M)
    d = [M[i, i] for i in 1:N]
    sd = [M[i + 1, i] for i in 1:(N - 1)]
    chop_small_elements!(d, sd)
    b = N
    while b > 1
        if sd[b - 1] == 0 || isnan(sd[b - 1])
            b -= 1
            continue
        end
        a = b - 1
        while a > 1 && sd[a - 1] != 0
            a -= 1
        end
        rotations = qr_step!(view(d, a:b), view(sd, a:(b - 1)))
        for (i, (c, s)) in enumerate(rotations)
            for r in 1:N
                qj, qk = Q[r, a + i - 1], Q[r, a + i]
                Q[r, a + i - 1] = fma(qj, c, -(qk * s))
                Q[r, a + i] = fma(qj, s, qk * c)
            end
        end
        chop_small_elements!(d, sd)
    end
    return d, Q
end

# Householder tridiagonalisation of the lower triangle of M, in place; returns Q.
function tridiagonalise!(M::Matrix{Float64})
    N = size(M, 1)
    τ = zeros(N - 1)
    for i in 1:(N - 2)
        v = view(M, (i + 1):N, i)
        τ[i] = householder!(v)
        τ[i] == 0 && continue
        S = view(M, (i + 1):N, (i + 1):N)
        e, v[1] = v[1], 1.0
        x = lower_symmetric_product(τ[i], S, v)          # x = τ S v
        α = -0.5 * τ[i] * ddot(x, v)                     # w = x - (τ/2)(xᵀv) v
        for k in eachindex(x)
            x[k] = fma(α, v[k], x[k])
        end
        for r in axes(S, 1), c in 1:r                    # S ← S - v wᵀ - w vᵀ (lower)
            S[r, c] += fma(-v[r], x[c], -x[r] * v[c])
        end
        v[1] = e
    end
    Q = identity_matrix(N)
    for i in (N - 2):-1:1
        h = view(M, (i + 1):N, i)
        e, h[1] = h[1], 1.0
        reflect_left!(τ[i], h, view(Q, (i + 1):N, (i + 1):N))
        h[1] = e
    end
    return Q
end

# α S v from the lower triangle of the symmetric S, as GSL's dsymv sums it.
function lower_symmetric_product(α::Float64, S::AbstractMatrix{Float64}, v::AbstractVector{Float64})
    y = zeros(length(v))
    for r in length(v):-1:1
        t1, t2 = α * v[r], 0.0
        y[r] = fma(t1, S[r, r], y[r])
        for c in 1:(r - 1)
            y[c] = fma(t1, S[r, c], y[c])
            t2 = fma(v[c], S[r, c], t2)
        end
        y[r] = fma(α, t2, y[r])
    end
    return y
end

# The eigenvalue of the trailing 2 × 2 block nearer its last diagonal entry.
function wilkinson_shift(d, sd)
    n = length(d)
    ta, tb, tab = d[n - 1], d[n], sd[n - 1]
    dt = (ta - tb) / 2
    dt > 0 && return fma(-tab, tab / (dt + c_hypot(dt, tab)), tb)
    dt == 0 && return tb - abs(tab)
    return fma(tab, tab / ((-dt) + c_hypot(dt, tab)), tb)
end

# One implicit symmetric QR step with the Wilkinson shift on the unreduced
# tridiagonal block with diagonal `d` and off-diagonal `sd` (Golub & Van
# Loan, Algorithm 8.3.2), in place. Returns the Givens rotations `(c, s)`.
function qr_step!(d::AbstractVector{Float64}, sd::AbstractVector{Float64})
    n = length(d)
    μ = wilkinson_shift(d, sd)
    # A shift too large to change d₁ would stall; R-INLA's GSL then uses 0.
    eps() * abs(μ) > abs(d[1]) + abs(sd[1]) && (μ = 0.0)
    x, z = d[1] - μ, sd[1]
    ap, bp, aq = d[1], sd[1], d[2]
    # G'TG on the rows and columns of the rotation (c, s)
    rotate(c, s, ap, bp, aq) = (fma(c, fma(c, ap, -(s * bp)), s * fma(s, aq, -(c * bp))),
                                fma(c, fma(s, ap, c * bp), -(s * fma(s, bp, c * aq))),
                                fma(s, fma(s, ap, c * bp), c * fma(s, bp, c * aq)))
    if n == 2
        c, s = givens_rotation(x, z)
        d[1], sd[1], d[2] = rotate(c, s, ap, bp, aq)
        return [(c, s)]
    end
    rotations = Vector{NTuple{2, Float64}}(undef, n - 1)
    bk = zk = 0.0
    bq = sd[2]
    for k in 1:(n - 1)
        c, s = givens_rotation(x, z)
        rotations[k] = (c, s)
        bk1 = fma(c, bk, -(s * zk))
        ap1, bp1, aq1 = rotate(c, s, ap, bp, aq)
        bk, zk, ap, bp = bp1, -s * bq, aq1, c * bq
        k < n - 1 && (aq = d[k + 2])
        k < n - 2 && (bq = sd[k + 2])
        d[k] = ap1
        k > 1 && (sd[k - 1] = bk1)
        k < n - 1 && (sd[k + 1] = bp)
        x, z = bk, zk
    end
    d[n] = ap
    sd[n - 1] = bk
    return rotations
end

"""
    cholesky_decomp1!(A) -> Bool

The lower Cholesky factor of the symmetric positive definite `A` (from its
lower triangle), in place, as `gsl_linalg_cholesky_decomp1` computes it:
recursive blocking (ReLAPACK's; a triangular solve and a symmetric rank-k
update between the blocks) down to 24 columns, then the gaxpy Cholesky
(Golub & Van Loan, Algorithm 4.2.1), each column scaled by `1/√aⱼⱼ`, its
diagonal entry included. False if `A` is not positive definite.
"""
function cholesky_decomp1!(A::AbstractMatrix{Float64})
    N = size(A, 1)
    if N <= 24
        for j in 1:N
            for i in j:N
                t = 0.0
                for k in 1:(j - 1)
                    t = fma(A[j, k], A[i, k], t)
                end
                A[i, j] = fma(-1.0, t, A[i, j])
            end
            A[j, j] <= 0 && return false
            s = 1.0 / sqrt(A[j, j])
            for i in j:N
                A[i, j] *= s
            end
        end
        return true
    end
    N1 = N >= 16 ? ((N + 8) ÷ 16) * 8 : N ÷ 2
    L11 = view(A, 1:N1, 1:N1)
    A21 = view(A, (N1 + 1):N, 1:N1)
    A22 = view(A, (N1 + 1):N, (N1 + 1):N)
    cholesky_decomp1!(L11) || return false
    for i in axes(A21, 1), j in 1:N1                     # A21 ← A21 L11⁻ᵀ
        A21[i, j] /= L11[j, j]
        b = A21[i, j]
        for k in (j + 1):N1
            A21[i, k] = fma(-L11[k, j], b, A21[i, k])
        end
    end
    for i in axes(A22, 1), j in 1:i                      # A22 ← A22 - A21 A21ᵀ
        t = 0.0
        for k in 1:N1
            t = fma(A21[i, k], A21[j, k], t)
        end
        A22[i, j] = fma(-1.0, t, A22[i, j])
    end
    return cholesky_decomp1!(A22)
end

"""
    cholesky_solve!(x, L)

`L Lᵀ x = b` in place (`x` holds `b`) for the Cholesky factor `L` of
[`cholesky_decomp1!`](@ref), by its two triangular solves (dtrsv).
"""
function cholesky_solve!(x::AbstractVector{Float64}, L::AbstractMatrix{Float64})
    N = length(x)
    x[1] /= L[1, 1]
    for i in 2:N
        t = x[i]
        for j in 1:(i - 1)
            t = fma(-L[i, j], x[j], t)
        end
        x[i] = t / L[i, i]
    end
    x[N] /= L[N, N]
    for i in (N - 1):-1:1
        t = x[i]
        for j in (i + 1):N
            t = fma(-L[j, i], x[j], t)
        end
        x[i] = t / L[i, i]
    end
    return x
end

"""
    LU_decomp!(A) -> (LU, p)

`gsl_linalg_LU_decomp` with partial pivoting (LAPACK's dgetf2, which GSL uses
below 24 columns), in place: for each column the first entry of largest
modulus is the pivot, its row is swapped in, the column below is scaled by
the reciprocal of the pivot and the rest updated by a rank-one `dger`, each
product fused. `p` is GSL's permutation (`P A = L U`, `(P b)ᵢ = b[p[i]]`).
"""
function LU_decomp!(A::AbstractMatrix{Float64})
    M, N = size(A)
    K = min(M, N)
    ipiv = zeros(Int, K)
    for j in 1:K
        jp, amax = j, 0.0
        for i in j:M
            abs(A[i, j]) > amax && (amax = abs(A[i, j]); jp = i)
        end
        ipiv[j] = jp
        if A[jp, j] != 0
            if jp != j
                for k in 1:N
                    A[j, k], A[jp, k] = A[jp, k], A[j, k]
                end
            end
            if j < M
                Ajj = A[j, j]
                if abs(Ajj) >= floatmin(Float64)
                    r = 1.0 / Ajj
                    for i in (j + 1):M
                        A[i, j] *= r
                    end
                else
                    for i in (j + 1):M
                        A[i, j] /= Ajj
                    end
                end
            end
        end
        j < K || continue
        for i in (j + 1):M
            t = -A[i, j]
            for k in (j + 1):N
                A[i, k] = fma(A[j, k], t, A[i, k])
            end
        end
    end
    p = collect(1:K)
    for i in 1:K
        q = ipiv[i]
        p[q] != p[i] && ((p[q], p[i]) = (p[i], p[q]))
    end
    return A, p
end

"""
    LU_solve(LU, p, b)

`gsl_linalg_LU_solve`: `b` permuted, then forward substitution with the unit
lower factor and back substitution with the upper one (gslcblas's dtrsv:
fused products in order, division by the diagonal).
"""
function LU_solve(LU::AbstractMatrix{Float64}, p::AbstractVector{Int}, b::AbstractVector{Float64})
    N = length(b)
    x = Vector{Float64}(b[p])
    for i in 2:N
        t = x[i]
        for j in 1:(i - 1)
            t = fma(-LU[i, j], x[j], t)
        end
        x[i] = t
    end
    x[N] /= LU[N, N]
    for i in (N - 1):-1:1
        t = x[i]
        for j in (i + 1):N
            t = fma(-LU[i, j], x[j], t)
        end
        x[i] = t / LU[i, i]
    end
    return x
end

"""
    LU_invert(LU, p)

`gsl_linalg_LU_invert` (below 24 columns): `U⁻¹` and then `L⁻¹` in place by
LAPACK's dtrti2 (gslcblas's dtrmv and dscal), their product `U⁻¹L⁻¹` in
place, and the columns permuted back.
"""
function LU_invert(LU::AbstractMatrix{Float64}, p::AbstractVector{Int})
    T = Matrix{Float64}(LU)
    N = size(T, 1)
    for i in 1:N                                       # U⁻¹, column by column
        T[i, i] = 1.0 / T[i, i]
        a = -T[i, i]
        i == 1 && continue
        v = T[1:(i - 1), i]
        for r in 1:(i - 1)                             # v := U v (dtrmv, upper, non-unit)
            t = 0.0
            for c in (r + 1):(i - 1)
                t = fma(v[c], T[r, c], t)
            end
            v[r] = fma(v[r], T[r, r], t)
        end
        T[1:(i - 1), i] .= v .* a
    end
    for j in (N - 1):-1:1                              # L⁻¹ (unit), from the last column
        v = T[(j + 1):N, j]
        for r in length(v):-1:1                        # v := L v (dtrmv, lower, unit)
            t = 0.0
            for c in 1:(r - 1)
                t = fma(v[c], T[j + r, j + c], t)
            end
            v[r] += t
        end
        T[(j + 1):N, j] .= v .* -1.0
    end
    for i in 1:N                                       # U⁻¹ L⁻¹ in place
        u = T[i, i]
        if i == N
            T[N, 1:(N - 1)] .*= u
            continue
        end
        lb, ur = T[(i + 1):N, i], T[i, (i + 1):N]
        T[i, i] += ddot(lb, ur)
        i == 1 && continue
        ll = T[i, 1:(i - 1)] .* u                      # dgemv('T', 1, L₂₁, ur, u, ll)
        for r in eachindex(ur)
            t = ur[r]
            t == 0 && continue
            for c in 1:(i - 1)
                ll[c] = fma(t, T[i + r, c], ll[c])
            end
        end
        T[i, 1:(i - 1)] .= ll
        for r in 1:(i - 1)                             # dgemv('N', 1, U₁₂, lb, 1, ut)
            t = 0.0
            for c in eachindex(lb)
                t = fma(lb[c], T[r, i + c], t)
            end
            T[r, i] = fma(1.0, t, T[r, i])
        end
    end
    inverse = similar(T)
    for i in 1:N, k in 1:N
        inverse[i, p[k]] = T[i, k]
    end
    return inverse
end

end # module GSLLinalg
