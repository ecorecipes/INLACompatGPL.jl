# Steven G. Johnson's adaptive cubature as R-INLA bundles it
# (gmrflib/integrator.c: Copyright (c) 2005 Steven G. Johnson, with portions
# from HIntLib, (c) 2002-2005 Rudolf Schuerer, and GSL, (c) 1996-2000 Brian
# Gough; GPL-2-or-later), which integrates R-INLA's interpolated posterior of
# the hyperparameters over all but one of them (control.inla's interpolators
# "ccdintegrate", "nearest", "linear", "quadratic" and "weighted.distance";
# GMRFLib_ai_marginal_one_hyperparamter). In the official macOS arm64 binary's
# order of operations, with the fused multiply-adds GCC 16.2 makes there
# (-O3 -mcpu=apple-m1; see the comments). The core's hook `adapt_integrate`
# (src/inference/theta_interpolators.jl) calls it through INLAGPLExt.
module Cubature

# A region: a box (centre, half-widths and the volume as computed), the
# rule's estimate of the integral over it and of its error, and the
# dimension to split it along.
struct Region
    centre::Vector{Float64}
    halfwidth::Vector{Float64}
    vol::Float64
    val::Float64
    err::Float64
    split::Int
end

# compute_vol: the product of the widths, in order.
function box_volume(halfwidth::Vector{Float64})
    vol = 1.0
    for h in halfwidth
        vol *= 2 * h
    end
    return vol
end

# rule15gauss_evalError: the 15-point Gauss–Kronrod rule (GSL's qk15) with
# QUADPACK's error estimate.
const XGK = (0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
             0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
             0.586087235467691130294144838258730, 0.405845151377397166906606412076961,
             0.207784955007898467600689403773245, 0.000000000000000000000000000000000)
const WG = (0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
            0.381830050505118944950369775488975, 0.417959183673469387755102040816327)
const WGK = (0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
             0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
             0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
             0.204432940075298892414161999234649, 0.209482141084727828012999174891714)

function gauss_kronrod(f::F, centre::Float64, halfwidth::Float64, x::Vector{Float64}, pow::P) where {F, P}
    fv1 = zeros(7)
    fv2 = zeros(7)
    x[1] = centre
    f_centre = f(x)
    result_gauss = f_centre * WG[4]
    result_kronrod = f_centre * WGK[8]
    result_abs = abs(result_kronrod)
    # x = centre ∓ w with w = halfwidth·xgk fused into each; the sums fused
    for j in 0:2
        j2 = 2j + 1
        x[1] = fma(-XGK[j2 + 1], halfwidth, centre)
        f1 = fv1[j2 + 1] = f(x)
        x[1] = fma(XGK[j2 + 1], halfwidth, centre)
        f2 = fv2[j2 + 1] = f(x)
        fsum = f1 + f2
        result_gauss = fma(WG[j + 1], fsum, result_gauss)
        result_kronrod = fma(WGK[j2 + 1], fsum, result_kronrod)
        result_abs = fma(WGK[j2 + 1], abs(f1) + abs(f2), result_abs)
    end
    for j in 0:3
        j2 = 2j
        x[1] = fma(-XGK[j2 + 1], halfwidth, centre)
        f1 = fv1[j2 + 1] = f(x)
        x[1] = fma(XGK[j2 + 1], halfwidth, centre)
        f2 = fv2[j2 + 1] = f(x)
        result_kronrod = fma(WGK[j2 + 1], f1 + f2, result_kronrod)
        result_abs = fma(WGK[j2 + 1], abs(f1) + abs(f2), result_abs)
    end
    val = result_kronrod * halfwidth
    mean = result_kronrod * 0.5
    # GCC vectorises this sum: the centre's term fused with the first, the
    # middle five plain, the last fused.
    t(j) = abs(fv1[j + 1] - mean) + abs(fv2[j + 1] - mean)
    result_asc = fma(abs(f_centre - mean), WGK[8], t(0) * WGK[1])
    for j in 1:5
        result_asc += t(j) * WGK[j + 1]
    end
    result_asc = fma(t(6), WGK[7], result_asc)
    err = abs(result_kronrod - result_gauss) * halfwidth
    result_abs *= halfwidth
    result_asc *= halfwidth
    if result_asc != 0 && err != 0
        scale = pow(200 * err / result_asc, 1.5)
        err = scale < 1 ? result_asc * scale : result_asc
    end
    if result_abs > floatmin(Float64) / (50 * eps(Float64))
        min_err = 50 * eps(Float64) * result_abs
        min_err > err && (err = min_err)
    end
    return val, err, 1
end

# rule75genzmalik_evalError: Genz and Malik's embedded rule of degree 7 (and
# 5), from HIntLib's rule75genzmalik.cpp.
const LAMBDA2 = 0.3585685828003180919906451539079374954541
const LAMBDA4 = 0.9486832980505137995996680633298155601160
const LAMBDA5 = 0.6882472016116852977216287342936235251269
const WEIGHT2 = 980.0 / 6561.0
const WEIGHT4 = 200.0 / 19683.0
const WEIGHTE2 = 245.0 / 486.0
const WEIGHTE4 = 25.0 / 729.0

struct GenzMalik
    weight1::Float64
    weight3::Float64
    weight5::Float64
    weightE1::Float64
    weightE3::Float64
end

function GenzMalik(dim::Integer)
    d = Int32(dim)
    return GenzMalik(Float64(Int32(12824) - Int32(9120) * d + Int32(400) * d * d) / 19683.0,
                     Float64(Int32(1820) - Int32(400) * d) / 19683.0,
                     6859.0 / 19683.0 / Float64(UInt32(1) << dim),
                     Float64(Int32(729) - Int32(950) * d + Int32(50) * d * d) / 729.0,
                     Float64(Int32(265) - Int32(100) * d) / 1458.0)
end

genz_malik_points(dim::Integer) = 1 + 2 * 2dim + 2dim * (dim - 1) + (1 << dim)

# ls0: the least significant zero bit of n.
ls0(n::UInt32) = trailing_ones(n)

function genz_malik(f::F, rule::GenzMalik, centre::Vector{Float64}, halfwidth::Vector{Float64}, vol::Float64,
                    p::Vector{Float64}) where {F}
    dim = length(centre)
    copyto!(p, centre)
    r1 = halfwidth .* LAMBDA2
    r2 = halfwidth .* LAMBDA4
    # evalR0_0fs4d: the centre and the points on the axes at λ2 and λ4, and
    # the dimension whose fourth difference is largest.
    ratio = r1[1] / r2[1]
    ratio *= ratio
    sum0 = f(p)
    s1 = 0.0
    s2 = 0.0
    maxdiff = 0.0
    split = 1
    for i in 1:dim
        p[i] = centre[i] - r1[i]
        f1a = f(p)
        s1 += f1a
        p[i] = centre[i] + r1[i]
        f1b = f(p)
        s1 += f1b
        p[i] = centre[i] - r2[i]
        f2a = f(p)
        s2 += f2a
        p[i] = centre[i] + r2[i]
        f2b = f(p)
        s2 += f2b
        p[i] = centre[i]
        diff = abs(fma(-ratio, fma(-2.0, sum0, f2a + f2b), fma(-2.0, sum0, f1a + f1b)))
        if diff > maxdiff
            maxdiff = diff
            split = i
        end
    end
    sum1 = 0.0 + sum0
    sum2 = 0.0 + s1
    sum3 = 0.0 + s2
    # evalRR0_0fs: the points (±λ4, ±λ4) on each pair of axes
    sum4 = 0.0
    for i in 1:(dim - 1)
        p[i] = centre[i] - r2[i]
        for j in (i + 1):dim
            p[j] = centre[j] - r2[j]
            sum4 += f(p)
            p[i] = centre[i] + r2[i]
            sum4 += f(p)
            p[j] = centre[j] + r2[j]
            sum4 += f(p)
            p[i] = centre[i] - r2[i]
            sum4 += f(p)
            p[j] = centre[j]
        end
        p[i] = centre[i]
    end
    # evalR_Rfs: the corners at λ5, in Gray-code order
    r5 = halfwidth .* LAMBDA5
    for i in 1:dim
        p[i] = r5[i] + centre[i]
    end
    signs = UInt32(0)
    sum5 = 0.0
    i = UInt32(0)
    while true
        sum5 += f(p)
        d = ls0(i)
        d >= dim && break
        mask = UInt32(1) << d
        signs ⊻= mask
        p[d + 1] = signs & mask != 0 ? centre[d + 1] - r5[d + 1] : centre[d + 1] + r5[d + 1]
        i += UInt32(1)
    end
    copyto!(p, centre)
    # the fifth- and seventh-degree results, fused as GCC fuses them; the
    # error |vol·res5 - result| with the product fused
    inner7 = fma(rule.weight5, sum5,
                 fma(WEIGHT4, sum4, fma(rule.weight3, sum3, fma(rule.weight1, sum1, WEIGHT2 * sum2))))
    inner5 = fma(WEIGHTE4, sum4, fma(rule.weightE3, sum3, fma(rule.weightE1, sum1, WEIGHTE2 * sum2)))
    result = inner7 * vol
    return result, abs(fma(vol, inner5, -result)), split
end

# The binary heap of regions keyed by their error estimates (heap_push and
# heap_pop), with the running sums of their estimates.
mutable struct Heap
    items::Vector{Region}
    val::Float64
    err::Float64
end

function heap_push!(h::Heap, r::Region)
    h.val += r.val
    h.err += r.err
    push!(h.items, r)
    insert = length(h.items) - 1
    while insert > 0
        parent = (insert - 1) ÷ 2
        r.err <= h.items[parent + 1].err && break
        h.items[insert + 1] = h.items[parent + 1]
        insert = parent
    end
    h.items[insert + 1] = r
    return h
end

function heap_pop!(h::Heap)
    items = h.items
    ret = items[1]
    n = length(items) - 1
    items[1] = items[n + 1]
    pop!(items)
    i = 0
    while (child = 2i + 1) < n
        largest = items[child + 1].err <= items[i + 1].err ? i : child
        child += 1
        child < n && items[largest + 1].err < items[child + 1].err && (largest = child)
        largest == i && break
        items[i + 1], items[largest + 1] = items[largest + 1], items[i + 1]
        i = largest
    end
    h.val -= ret.val
    h.err -= ret.err
    return ret
end

"""
    adapt_integrate(f, xmin, xmax, maxeval, abserr, relerr; pow = ^) -> (val, err, status)

R-INLA's `adapt_integrate` (gmrflib/integrator.c): the integral of `f` (a
function of a vector it must not keep) over the box from `xmin` to `xmax`,
by the 15-point Gauss–Kronrod rule in one dimension and Genz and Malik's
rule in more, splitting the region with the largest error estimate in two
until the total error estimate is at most `abserr` or `relerr` relative to
the integral, or the next subdivision could exceed `maxeval` evaluations (0
for no limit). `status` is 0 on convergence, -1 otherwise (or with more
points in the rule than `maxeval`, which leaves the integral 0), -2 in 32 or
more dimensions; in none, the integral is `f(xmin)`. `pow` is the power
function of the error estimate in one dimension (libamath's in R-INLA's
binary).
"""
function adapt_integrate(f::F, xmin::AbstractVector{<:Real}, xmax::AbstractVector{<:Real}, maxeval::Integer,
                         abserr::Real, relerr::Real; pow::P = ^) where {F, P}
    dim = length(xmin)
    dim == 0 && return (Float64(f(Float64[])), 0.0, 0)
    dim >= 32 && return (0.0, Inf, -2)
    lo, hi = Float64.(xmin), Float64.(xmax)
    centre = [0.5 * (lo[i] + hi[i]) for i in 1:dim]
    halfwidth = [0.5 * (hi[i] - lo[i]) for i in 1:dim]
    p = zeros(dim)
    rule = dim == 1 ? nothing : GenzMalik(dim)
    num_points = dim == 1 ? 15 : genz_malik_points(dim)
    evaluate(c, h, vol) = dim == 1 ? gauss_kronrod(f, c[1], h[1], p, pow) : genz_malik(f, rule, c, h, vol, p)
    region(c, h, vol) = Region(c, h, vol, evaluate(c, h, vol)...)
    maxevals = maxeval % UInt32
    max_iter = if maxevals == 0
        typemax(UInt32)
    else
        num_points > maxevals && return (0.0, 0.0, -1)
        (maxevals - UInt32(num_points)) ÷ UInt32(2 * num_points)
    end
    heap = Heap(Region[], 0.0, 0.0)
    heap_push!(heap, region(centre, halfwidth, box_volume(halfwidth)))
    status = -1
    relative(val, err) = val == 0.0 ? Inf : abs(err / val)
    iter = UInt32(0)
    while iter < max_iter
        if heap.err <= abserr || relative(heap.val, heap.err) <= relerr
            status = 0
            break
        end
        r = heap_pop!(heap)
        # cut_region: the halves of the region along its split dimension
        d = r.split
        h = copy(r.halfwidth)
        h[d] *= 0.5
        c1 = copy(r.centre)
        c2 = copy(r.centre)
        c1[d] -= h[d]
        c2[d] += h[d]
        heap_push!(heap, region(c1, h, r.vol * 0.5))
        heap_push!(heap, region(c2, copy(h), box_volume(h)))
        iter += UInt32(1)
    end
    val = 0.0
    err = 0.0
    for r in heap.items
        val += r.val
        err += r.err
    end
    return val, err, status
end

end # module Cubature
