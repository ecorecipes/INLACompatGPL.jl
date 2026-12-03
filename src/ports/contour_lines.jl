# R's contourLines() (grDevices; the C function GEcontourLines with
# contour-common.h, src/main/plot3d.c in R 4.6.2), ported in the source's
# arrangement for fmesher's non-convex hulls under INLACompat (the core's hook
# `contour_lines`, src/spde/contour_lines.jl):
#
#     R : A Computer Language for Statistical Data Analysis
#     Copyright (C) 1995, 1996  Robert Gentleman and Ross Ihaka
#     Copyright (C) 1997--2013  The R Core Team
#     (contour-common.h: originally written by Nicholas Hildreth, adapted by
#     Paul Murrell). GPL-2-or-later.
#
# Each cell's segments are found as R finds them (corner values equal to the
# level raised by `atom`, the crossing points by R's compiled arithmetic, which
# fuses the multiply-adds), and chained into polylines in R's order: cells by
# column, each polyline grown from its cell's first segment, first at its tail,
# then at its head, matching endpoints exactly.

mutable struct ContourSegment
    x0::Float64
    y0::Float64
    x1::Float64
    y1::Float64
end

swap!(s::ContourSegment) = ((s.x0, s.y0, s.x1, s.y1) = (s.x1, s.y1, s.x0, s.y0); s)

# R's options("max.contour.segments") default.
const MAX_CONTOUR_SEGMENTS = 25000

function contour_intersect(z0, z1, zc)
    ((z0 < zc) != (z1 < zc) && z0 != zc && z1 != zc) || return nothing
    return (zc - z0) / (z1 - z0)
end

# The segments of each cell at level zc (contourLines in contour-common.h),
# as lists in R's order (the head first); indices are 0-based as in R.
function contour_segment_db(x, y, z, zc, atom)
    nx, ny = length(x), length(y)
    db = [ContourSegment[] for _ in 1:(nx * ny)]
    xx, yy = zeros(4), zeros(4)
    for i in 0:(nx - 2)
        xl, xh = x[i + 1], x[i + 2]
        for j in 0:(ny - 2)
            yl, yh = y[j + 1], y[j + 2]
            k = i + j * nx
            zll, zhl, zlh, zhh = z[k + 1], z[k + 2], z[k + nx + 1], z[k + nx + 2]
            zll == zc && (zll += atom)
            zhl == zc && (zhl += atom)
            zlh == zc && (zlh += atom)
            zhh == zc && (zhh += atom)
            nacode = isfinite(zll) + 2isfinite(zhl) + 4isfinite(zlh) + 8isfinite(zhh)
            n = 0
            add!(px, py) = (n += 1; xx[n] = px; yy[n] = py)
            onx(f) = fma(f, xh - xl, xl)
            ony(f) = fma(f, yh - yl, yl)
            if nacode == 15
                (f = contour_intersect(zll, zhl, zc)) === nothing || add!(onx(f), yl)
                (f = contour_intersect(zll, zlh, zc)) === nothing || add!(xl, ony(f))
                (f = contour_intersect(zhl, zhh, zc)) === nothing || add!(xh, ony(f))
                (f = contour_intersect(zlh, zhh, zc)) === nothing || add!(onx(f), yh)
            elseif nacode == 14
                (f = contour_intersect(zhl, zhh, zc)) === nothing || add!(xh, ony(f))
                (f = contour_intersect(zlh, zhh, zc)) === nothing || add!(onx(f), yh)
                (f = contour_intersect(zlh, zhl, zc)) === nothing || add!(onx(f), fma(f, yl - yh, yh))
            elseif nacode == 13
                (f = contour_intersect(zll, zlh, zc)) === nothing || add!(xl, ony(f))
                (f = contour_intersect(zlh, zhh, zc)) === nothing || add!(onx(f), yh)
                (f = contour_intersect(zll, zhh, zc)) === nothing || add!(onx(f), ony(f))
            elseif nacode == 11
                (f = contour_intersect(zhl, zhh, zc)) === nothing || add!(xh, ony(f))
                (f = contour_intersect(zll, zhl, zc)) === nothing || add!(onx(f), yl)
                (f = contour_intersect(zll, zhh, zc)) === nothing || add!(onx(f), ony(f))
            elseif nacode == 7
                (f = contour_intersect(zll, zlh, zc)) === nothing || add!(xl, ony(f))
                (f = contour_intersect(zll, zhl, zc)) === nothing || add!(onx(f), yl)
                (f = contour_intersect(zlh, zhl, zc)) === nothing || add!(onx(f), fma(f, yl - yh, yh))
            end
            cell = db[k + 1]
            if n == 2
                pushfirst!(cell, ContourSegment(xx[1], yy[1], xx[2], yy[2]))
            elseif n == 4
                # Sort the points by x (R's selection, which reuses xl and
                # yl), then join the two leftmost and the two rightmost.
                for kk in 3:-1:1
                    m = kk
                    xl = xx[kk + 1]
                    for l in 0:(kk - 1)
                        if xx[l + 1] > xl
                            xl = xx[l + 1]
                            m = l
                        end
                    end
                    if m != kk
                        xl, yl = xx[kk + 1], yy[kk + 1]
                        xx[kk + 1], yy[kk + 1] = xx[m + 1], yy[m + 1]
                        xx[m + 1], yy[m + 1] = xl, yl
                    end
                end
                pushfirst!(cell, ContourSegment(xx[1], yy[1], xx[2], yy[2]))
                pushfirst!(cell, ContourSegment(xx[3], yy[3], xx[4], yy[4]))
            elseif n != 0
                error("k = $n, should be 2 or 4")
            end
        end
    end
    return db
end

# ctr_segdir: the side of cell (i, j) on which the end (xend, yend) lies, and
# the neighbouring cell across it (0 at the grid's boundary).
function contour_segdir(xend, yend, x, y, i, j, nx, ny)
    if yend == y[j + 1]
        j == 0 && return (0, i, j)
        return (3, i, j - 1)
    end
    if xend == x[i + 1]
        i == 0 && return (0, i, j)
        return (4, i - 1, j)
    end
    if yend == y[j + 2]
        j >= ny - 1 && return (0, i, j)
        return (1, i, j + 1)
    end
    if xend == x[i + 2]
        i >= nx - 1 && return (0, i, j)
        return (2, i + 1, j)
    end
    return (0, i, j)
end

# ctr_segupdate: remove from a cell's list the first segment with an end at
# (xend, yend) (matching y across a horizontal side, x across a vertical one),
# turned so that it continues the tail (or precedes the head) of the line.
function contour_segupdate!(cell::Vector{ContourSegment}, xend, yend, dir, tail::Bool)
    for (k, s) in enumerate(cell)
        if dir == 1 || dir == 3
            if yend == s.y0
                tail || swap!(s)
            elseif yend == s.y1
                tail && swap!(s)
            else
                continue
            end
        else
            if xend == s.x0
                tail || swap!(s)
            elseif xend == s.x1
                tail && swap!(s)
            else
                continue
            end
        end
        deleteat!(cell, k)
        return s
    end
    return nothing
end

"""
    contour_lines(x, y, z, levels)

R's `contourLines(x, y, z, levels = levels)`: a vector of the contour lines
`(; level, x, y)` in R's order, each with its points in R's order; closed
lines end at their first point. `z[i, j]` is the value at `(x[i], y[j])`.
"""
function contour_lines(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, z::AbstractMatrix{<:Real}, levels)
    x, y, z = Float64.(collect(x)), Float64.(collect(y)), Float64.(collect(z))
    nx, ny = length(x), length(y)
    lines = @NamedTuple{level::Float64, x::Vector{Float64}, y::Vector{Float64}}[]
    # The tie-breaker (R starts the maximum at DBL_MIN, the smallest positive double).
    zmin, zmax = floatmax(Float64), floatmin(Float64)
    for v in z
        isfinite(v) || continue
        zmax < v && (zmax = v)
        zmin > v && (zmin = v)
    end
    zmin >= zmax && return lines
    atom = 1e-3 * (zmax - zmin)
    for zc in Float64.(levels)
        db = contour_segment_db(x, y, z, zc, atom)
        for i in 0:(nx - 2), j in 0:(ny - 2)
            cell = db[i + j * nx + 1]
            while !isempty(cell)
                first_segment = popfirst!(cell)
                line = [first_segment]
                ii, jj = i, j
                xend, yend = first_segment.x1, first_segment.y1
                while true
                    dir, ii, jj = contour_segdir(xend, yend, x, y, ii, jj, nx, ny)
                    dir == 0 && break
                    s = contour_segupdate!(db[ii + jj * nx + 1], xend, yend, dir, true)
                    s === nothing && break
                    push!(line, s)
                    xend, yend = s.x1, s.y1
                end
                ii, jj = i, j
                xend, yend = first_segment.x0, first_segment.y0
                while true
                    dir, ii, jj = contour_segdir(xend, yend, x, y, ii, jj, nx, ny)
                    dir == 0 && break
                    s = contour_segupdate!(db[ii + jj * nx + 1], xend, yend, dir, false)
                    s === nothing && break
                    pushfirst!(line, s)
                    xend, yend = s.x0, s.y0
                end
                ns = min(length(line), MAX_CONTOUR_SEGMENTS)
                length(line) > MAX_CONTOUR_SEGMENTS &&
                    @warn "contour(): circular/long seglist -- set options(\"max.contour.segments\") > $MAX_CONTOUR_SEGMENTS?"
                xs = [s.x0 for s in view(line, 1:ns)]
                ys = [s.y0 for s in view(line, 1:ns)]
                push!(xs, line[ns].x1)
                push!(ys, line[ns].y1)
                push!(lines, (level = zc, x = xs, y = ys))
            end
        end
    end
    return lines
end
