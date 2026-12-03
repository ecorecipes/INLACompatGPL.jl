# R's chull() (grDevices: the C routine chull with in_chull and split,
# src/library/grDevices/src/chull.c in R 4.5.3, unchanged in 4.6), ported in
# the source's arrangement for fmesher's fm_delaunay_2d under INLACompat (the
# core's hook `chull_vertices`, src/spde/delaunay.jl; the core applies the R
# wrapper's reordering):
#
#     chull finds the convex hull of a set of points in the plane.
#     It is based on a C translation (by f2c) of ACM TOMS algorithm 523 by
#     W. F. Eddy, vol 3 (1977), 398-403, 411-2, converted to double
#     precision, output order altered by B.D. Ripley, March 1999.
#     R : A Computer Language for Statistical Data Analysis, the R Core Team.
#     GPL-2-or-later.
#
# The line tests are R's compiled arithmetic, which fuses the multiply-adds;
# arrays are indexed from 1 as in the C code after its parameter adjustments,
# and the subsets' arrays share their storage as the C pointers do.

"""
    chull_vertices(points::AbstractMatrix) -> Vector{Int}

The indices of the rows of `points` (`n × 2`) that are the vertices of their
convex hull, as R's C routine `chull` returns them (before the R function's
reordering): clockwise, ending at the rightmost point.
"""
function chull_vertices(points::AbstractMatrix{<:Real})
    n = size(points, 1)
    n == 0 && return Int[]
    x = vcat(Float64.(points[:, 1]), Float64.(points[:, 2]))   # R's column-major matrix
    in_ = collect(1:n)
    ia, ib, ih, il = zeros(Int, n), zeros(Int, n), zeros(Int, n), zeros(Int, n)
    nh = in_chull!(n, x, n, in_, ia, ib, ih, il)
    return [ih[nh + 1 - i] for i in 1:nh]
end

# A view of `v` from index `k`: the C code's pointer `&v[k]`.
from(v::AbstractVector, k::Integer) = view(v, k:length(v))

# split(): the m points of `x` whose subscripts are in `in_`, partitioned by
# the line from point ii to point jj; returns (na, maxa, nb, maxb).
function chull_split(n, x, m, in_, ii, jj, s, iabv, ibel)
    a = b = 0.0
    neg_dir = false
    xt = x[ii]
    vert = x[jj] == xt
    d1 = x[jj + n] - x[ii + n]
    if vert
        neg_dir = (s > 0 && d1 < 0.0) || (s < 0 && d1 > 0.0)
    else
        a = d1 / (x[jj] - xt)
        b = fma(-a, xt, x[ii + n])
    end
    up, na, maxa = 0.0, 0, 0
    down, nb, maxb = 0.0, 0, 0
    for i in 1:m
        is = in_[i]
        z = vert ? (neg_dir ? xt - x[is] : x[is] - xt) : fma(-a, x[is], x[is + n]) - b
        if z > 0.0                      # the point is above the line
            s == -2 && continue
            na += 1
            iabv[na] = is
            if z >= up
                up = z
                maxa = na
            end
        elseif s != 2 && z < 0.0        # the point is below the line
            nb += 1
            ibel[nb] = is
            if z <= down
                down = z
                maxb = nb
            end
        end
    end
    return na, maxa, nb, maxb
end

# in_chull(): the hull's vertices in ih (the number returned), in order, as
# Eddy's preorder traversal of the binary tree of subsets finds them, with il
# its linked list counter-clockwise.
function in_chull!(n, x, m, in_, ia, ib, ih, il)
    y(k) = x[k + n]
    kn = kx = mx = min = ma = mb = mbb = mxa = mxb = mxbb = nia = nib = inh = ilinh = mm = mp1 = 0
    nh = 0
    m == 1 && @goto one_point
    il[1] = 2
    il[2] = 1
    kn = in_[1]
    kx = in_[2]
    m == 2 && @goto two_points
    mp1 = m + 1
    min = 1
    mx = 1
    kx = in_[1]
    maxe = false
    mine = false
    # find two vertices of the convex hull for the initial partition
    for i in 2:m
        j = in_[i]
        d1 = x[j] - x[kx]
        if d1 < 0.0
        elseif d1 == 0
            maxe = true
        else
            maxe = false
            mx = i
            kx = j
        end
        d1 = x[j] - x[kn]
        if d1 < 0.0
            mine = false
            min = i
            kn = j
        elseif d1 == 0
            mine = true
        end
    end
    kx == kn && @goto vertical          # all the points lie on a vertical line
    if maxe                             # several points with the largest x
        for i in 1:m
            j = in_[i]
            (x[j] != x[kx] || y(j) <= y(kx)) && continue
            mx = i
            kx = j
        end
    end
    if mine                             # several points with the smallest x
        for i in 1:m
            j = in_[i]
            (x[j] != x[kn] || y(j) >= y(kn)) && continue
            min = i
            kn = j
        end
    end
    ih[1] = kx
    ih[2] = kn
    nh = 3
    inh = 1
    nib = 1
    ma = m
    in_[mx] = in_[m]
    in_[m] = kx
    mm = m - 2
    min == m && (min = mx)
    in_[min] = in_[m - 1]
    in_[m - 1] = kn
    # begin by partitioning the root of the tree
    mb, mxa, ia[ma], mxbb = chull_split(n, x, mm, in_, ih[1], ih[2], 0, ia, ib)

    # first traverse the left half of the tree, starting with the left son
    @label left_son
    nib += ia[ma]
    ma -= 1
    while true
        if mxa != 0
            il[nh] = il[inh]
            il[inh] = nh
            ih[nh] = ia[mxa]
            ia[mxa] = ia[mb]
            mb -= 1
            nh += 1
            if mb != 0
                ilinh = il[inh]
                mbb, mxa, nb, mxb = chull_split(n, x, mb, ia, ih[inh], ih[ilinh], 1, ia, from(ib, nib))
                ia[ma] = nb
                mb = mbb
                @goto left_son
            end
            # then the right son
            inh = il[inh]
        end
        while true
            inh = il[inh]
            ma += 1
            nib -= ia[ma]
            ma >= m && @goto right_half
            ia[ma] == 0 || break
        end
        ilinh = il[inh]
        # on the left side of the tree, the right son of a right son
        # represents a subset inside a triangle of hull vertices
        mb, mxa, mbb, mxb = chull_split(n, x, ia[ma], from(ib, nib), ih[inh], ih[ilinh], 2, ia, from(ib, nib))
        ia[ma] = mbb
    end

    # now traverse the right half of the tree, starting with the right son
    @label right_half
    mxb = mxbb
    ma = m
    mb = ia[ma]
    nia = 1
    ia[ma] = 0
    @label right_son
    nia += ia[ma]
    ma -= 1
    while true
        if mxb != 0
            il[nh] = il[inh]
            il[inh] = nh
            ih[nh] = ib[mxb]
            ib[mxb] = ib[mb]
            mb -= 1
            nh += 1
            if mb != 0
                ilinh = il[inh]
                na, mxa, mbb, mxb = chull_split(n, x, mb, from(ib, nib), ih[inh], ih[ilinh], -1, from(ia, nia),
                                                from(ib, nib))
                ia[ma] = na
                mb = mbb
                @goto right_son
            end
            # then the left son
            inh = il[inh]
        end
        while true
            inh = il[inh]
            ma += 1
            ma == mp1 && @goto finis
            nia -= ia[ma]
            ia[ma] == 0 || break
        end
        ilinh = il[inh]
        # on the right side of the tree, the left son of a left son
        # represents a subset inside a triangle of hull vertices
        mbb, mxa, mb, mxb = chull_split(n, x, ia[ma], from(ia, nia), ih[inh], ih[ilinh], -2, from(ia, nia),
                                        from(ib, nib))
    end

    @label vertical                     # all the points lie on a vertical line
    kx = in_[1]
    kn = in_[1]
    for i in 1:m
        j = in_[i]
        if y(j) > y(kx)
            mx = i
            kx = j
        end
        if y(j) < y(kn)
            min = i
            kn = j
        end
    end
    kx == kn && @goto one_point
    @label two_points
    ih[1] = kx
    ih[2] = kn
    nh = x[kn] == x[kx] && y(kn) == y(kx) ? 2 : 3
    @goto finis
    @label one_point
    nh = 2
    ih[1] = in_[1]
    il[1] = 1
    @label finis
    nh -= 1
    # put the results in order, as given by il
    for i in 1:nh
        ia[i] = ih[i]
    end
    j = il[1]
    for i in 2:nh
        ih[i] = ia[j]
        j = il[j]
    end
    return nh
end
