# GNU C Library's quicksort (stdlib/qsort.c, by Douglas C. Schmidt; Copyright
# Free Software Foundation; LGPL-2.1-or-later, used here under
# GPL-3.0-or-later as LGPL-2.1 §3 allows) as GKlib adopts it (gk_mksort.h's
# GK_MKQSORT) and METIS 5.2.1 expands it for `ikvsorti` (libmetis/gklib.c;
# GKlib and METIS are Copyright 1995-2018 Regents of the University of
# Minnesota, Apache-2.0), moved here from the core's src/gmrf/metis/gklib.jl
# (notes/PLAN.md, decision 4, phase 1d). Its partitioning decides the order of equal keys, and so METIS's
# orderings, which R-INLA's TAUCS factorisations follow. The core's hook
# `sort_by_key!` calls it through INLAGPLExt.
module GKlibSort

"""
    ikvsorti!(keys, vals, n)

GKlib's `ikvsorti`: sort the pairs `(keys[i], vals[i])`, `i ≤ n`, by key with
glibc's quicksort (median of three, partitions of at most 8 left to a final
insertion sort), which decides the order of equal keys.
"""
function ikvsorti!(keys::AbstractVector{Int}, vals::AbstractVector{Int}, n::Integer)
    n < 1 && return
    less(a, b) = keys[a] < keys[b]
    function swap!(a, b)
        keys[a], keys[b] = keys[b], keys[a]
        vals[a], vals[b] = vals[b], vals[a]
    end
    thresh = 8
    if n > thresh
        lo, hi = 1, n
        stack = [(0, 0)]
        while !isempty(stack)
            mid = lo + ((hi - lo) >> 1)
            less(mid, lo) && swap!(mid, lo)
            if less(hi, mid)
                swap!(mid, hi)
                less(mid, lo) && swap!(mid, lo)
            end
            left, right = lo + 1, hi - 1
            while true
                while less(left, mid)
                    left += 1
                end
                while less(mid, right)
                    right -= 1
                end
                if left < right
                    swap!(left, right)
                    if mid == left
                        mid = right
                    elseif mid == right
                        mid = left
                    end
                    left += 1
                    right -= 1
                elseif left == right
                    left += 1
                    right -= 1
                    break
                end
                left <= right || break
            end
            if right - lo <= thresh
                if hi - left <= thresh
                    lo, hi = pop!(stack)
                else
                    lo = left
                end
            elseif hi - left <= thresh
                hi = right
            elseif right - lo > hi - left
                push!(stack, (lo, right))
                lo = left
            else
                push!(stack, (left, hi))
                hi = right
            end
        end
    end
    smallest = 1
    for run in 2:min(1 + thresh, n)
        less(run, smallest) && (smallest = run)
    end
    smallest != 1 && swap!(smallest, 1)
    for run in 3:n
        t = run - 1
        while less(run, t)
            t -= 1
        end
        t += 1
        if t != run
            k, v = keys[run], vals[run]
            for s in run:-1:(t + 1)
                keys[s], vals[s] = keys[s - 1], vals[s - 1]
            end
            keys[t], vals[t] = k, v
        end
    end
    return
end

end # module GKlibSort
