# R's contr.poly() (stats, contr.poly.R) as an R session computes it, for the
# core's hook `r_contr_poly` (src/frontend/contrasts.jl): the monomials of the
# centred scores orthonormalised by R's LINPACK QR (dqrdc2 and dqrsl in
# src/appl, R 4.5.3) on R's reference BLAS (LAPACK 3.12.1's ddot, daxpy and
# dscal, and the Fortran 90 dnrm2), with the fused multiply-adds of R's macOS
# arm64 build, and R's arithmetic for the rest:
#
#     R : A Computer Language for Statistical Data Analysis
#     Copyright (C) 1995--2025  The R Core Team. GPL-2-or-later.
#     dqrdc2 is Ross Ihaka's modification (1995) of LINPACK's dqrdc.
#     Reference BLAS: LAPACK 3.12.1 (netlib), modified BSD licence.

# The C library's pow, which R's `^` calls for exponents other than 2.
const R_SESSION_LIBM = Sys.isapple() ? "/usr/lib/libSystem.B.dylib" : Sys.islinux() ? "libm.so.6" : Base.libm_name
r_session_pow(x::Float64, y::Float64) = ccall((:pow, R_SESSION_LIBM), Float64, (Float64, Float64), x, y)

# R's `^` for doubles (arithmetic.c, R_POW and R_pow) at finite arguments.
function r_session_power(x::Float64, y::Float64)
    y == 2.0 && return x * x
    (x == 1.0 || y == 0.0) && return 1.0
    x == 0.0 && return y > 0.0 ? 0.0 : y < 0.0 ? Inf : y
    return r_session_pow(x, y)
end

# ddot: the products summed in order, each fused into the running sum.
function rblas_ddot(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    s = 0.0
    for i in eachindex(x, y)
        s = fma(x[i], y[i], s)
    end
    return s
end

# daxpy: y + a x, fused; nothing for a = 0.
function rblas_daxpy!(a::Float64, x::AbstractVector{Float64}, y::AbstractVector{Float64})
    a == 0.0 && return y
    for i in eachindex(x, y)
        y[i] = fma(a, x[i], y[i])
    end
    return y
end

# dscal: a x; nothing for a = 1.
function rblas_dscal!(a::Float64, x::AbstractVector{Float64})
    a == 1.0 && return x
    x .= a .* x
    return x
end

# dnrm2 (the Fortran 90 version, since LAPACK 3.10, with Blue's scaling): sums
# of squares of the small, medium and big entries, the squares fused into the sums.
const DNRM2_TSML = 2.0^-511
const DNRM2_TBIG = 2.0^486
const DNRM2_SSML = 2.0^537
const DNRM2_SBIG = 2.0^-538

function rblas_dnrm2(x::AbstractVector{Float64})
    isempty(x) && return 0.0
    notbig = true
    asml = amed = abig = 0.0
    for v in x
        ax = abs(v)
        if ax > DNRM2_TBIG
            t = ax * DNRM2_SBIG
            abig = fma(t, t, abig)
            notbig = false
        elseif ax < DNRM2_TSML
            if notbig
                t = ax * DNRM2_SSML
                asml = fma(t, t, asml)
            end
        else
            amed = fma(ax, ax, amed)
        end
    end
    if abig > 0.0
        if amed > 0.0 || amed > floatmax(Float64) || isnan(amed)
            abig = fma(amed * DNRM2_SBIG, DNRM2_SBIG, abig)
        end
        scl, sumsq = 1.0 / DNRM2_SBIG, abig
    elseif asml > 0.0
        if amed > 0.0 || amed > floatmax(Float64) || isnan(amed)
            amed = sqrt(amed)
            asml = sqrt(asml) / DNRM2_SSML
            ymin, ymax = asml > amed ? (amed, asml) : (asml, amed)
            q = ymin / ymax
            scl, sumsq = 1.0, (ymax * ymax) * fma(q, q, 1.0)
        else
            scl, sumsq = 1.0 / DNRM2_SSML, asml
        end
    else
        scl, sumsq = 1.0, amed
    end
    return scl * sqrt(sumsq)
end

"""
    r_dqrdc2!(x, tol) -> (x, rank, qraux, pivot)

R's `qr(x, tol)` (LINPACK, `dqrdc2`): the Householder QR factorisation of
`x` in place, with R's limited pivoting (columns whose norm falls below
`tol` times their original norm moved to the end), in R's arithmetic.
"""
function r_dqrdc2!(x::Matrix{Float64}, tol::Float64)
    n, p = size(x)
    qraux = zeros(p)
    work = zeros(p, 2)
    jpvt = collect(1:p)
    if n > 0
        for j in 1:p
            qraux[j] = rblas_dnrm2(view(x, :, j))
            work[j, 1] = work[j, 2] = qraux[j]
            work[j, 2] == 0.0 && (work[j, 2] = 1.0)
        end
    end
    k = p + 1
    for l in 1:min(n, p)
        # move columns with a negligible norm to the end
        while !(l >= k || qraux[l] >= work[l, 2] * tol)
            for i in 1:n
                t = x[i, l]
                for j in (l + 1):p
                    x[i, j - 1] = x[i, j]
                end
                x[i, p] = t
            end
            i, t, tt, ttt = jpvt[l], qraux[l], work[l, 1], work[l, 2]
            for j in (l + 1):p
                jpvt[j - 1], qraux[j - 1], work[j - 1, 1], work[j - 1, 2] = jpvt[j], qraux[j], work[j, 1], work[j, 2]
            end
            jpvt[p], qraux[p], work[p, 1], work[p, 2] = i, t, tt, ttt
            k -= 1
        end
        l == n && continue
        xl = view(x, l:n, l)
        nrmxl = rblas_dnrm2(xl)
        nrmxl == 0.0 && continue
        x[l, l] != 0.0 && (nrmxl = copysign(nrmxl, x[l, l]))
        rblas_dscal!(1.0 / nrmxl, xl)
        x[l, l] = 1.0 + x[l, l]
        for j in (l + 1):p
            xj = view(x, l:n, j)
            t = -(rblas_ddot(xl, xj) / x[l, l])
            rblas_daxpy!(t, xl, xj)
            if qraux[j] != 0.0
                q = abs(x[l, j]) / qraux[j]
                t = max(fma(-q, q, 1.0), 0.0)
                if abs(t) >= 1e-6
                    qraux[j] = qraux[j] * sqrt(t)
                else
                    qraux[j] = rblas_dnrm2(view(x, (l + 1):n, j))
                    work[j, 1] = qraux[j]
                end
            end
        end
        qraux[l] = x[l, l]
        x[l, l] = -nrmxl
    end
    return x, min(k - 1, n), qraux, jpvt
end

"""
    r_qr_qy(qr, rank, qraux, y) -> Q y

R's `qr.qy` (LINPACK, `dqrsl` with job 10000, column by column): the
product of the orthogonal factor of a [`r_dqrdc2!`](@ref) factorisation with
the columns of `y`, in R's arithmetic.
"""
function r_qr_qy(x::Matrix{Float64}, k::Integer, qraux::Vector{Float64}, y::AbstractMatrix{Float64})
    n = size(x, 1)
    qy = Matrix{Float64}(y)
    ju = min(k, n - 1)
    ju == 0 && return qy
    for c in axes(qy, 2), j in ju:-1:1
        qraux[j] == 0.0 && continue
        xj = view(x, j:n, j)
        temp = x[j, j]
        x[j, j] = qraux[j]
        qyj = view(qy, j:n, c)
        t = -(rblas_ddot(xj, qyj) / x[j, j])
        rblas_daxpy!(t, xj, qyj)
        x[j, j] = temp
    end
    return qy
end

"""
    r_contr_poly(n)

R's `contr.poly(n)`: the orthonormal polynomial contrasts of `n` levels,
`n × (n - 1)`, as an R session computes them (R's `make.poly`: the powers of
the centred scores `1:n`, their LINPACK QR factorisation, `qr.qy` of its
diagonal and the columns normalised by `sqrt(sum(x^2))`). From 23 levels on,
that QR finds the monomials of the highest degrees collinear, which R
ignores, and R's columns of those degrees are wrong (the core calls this
below 23 levels only).
"""
function r_contr_poly(n::Integer)
    n >= 2 || throw(ArgumentError("contrasts not defined for $(n - 1) degrees of freedom"))
    n > 95 && throw(ArgumentError("orthogonal polynomials cannot be represented accurately enough for $(n - 1) " *
                                  "degrees of freedom"))
    y = [i - (n + 1) / 2 for i in 1:n]
    X = [r_session_power(y[i], Float64(j - 1)) for i in 1:n, j in 1:n]
    qr, k, qraux, _ = r_dqrdc2!(X, 1e-7)
    z = [i == j ? qr[i, j] : qr[i, j] * 0.0 for i in 1:n, j in 1:n]
    raw = r_qr_qy(qr, k, qraux, z)
    norms = [sqrt(r_sum_squares(view(raw, :, j))) for j in 1:n]
    return (raw ./ norms')[:, 2:n]
end

# R's sum(x^2): the squares summed in order.
function r_sum_squares(x)
    s = 0.0
    for v in x
        s += v * v
    end
    return s
end
