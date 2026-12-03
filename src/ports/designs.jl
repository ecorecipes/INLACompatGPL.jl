# GSL 2.8's indirect heapsort (gsl_sort_index, sort/sortind_source.c), moved
# here from the core's src/inference/designs.jl (notes/PLAN.md, phase 1d):
# R-INLA's pruning of the weights of mixtures (GMRFLib_density_prune_weights)
# takes the largest in this order, whose ties are the heapsort's. The core's
# hook `gsl_sort_index` calls it through INLAGPLExt. And GSL's index of the
# smallest values (gsl_sort_smallest_index, sort/subsetind_source.c), with
# which R-INLA's linear and quadratic interpolators of the hyperparameters'
# marginals take the nearest configurations (the core's hook
# `gsl_sort_smallest_index`, src/inference/theta_interpolators.jl).
module GSLSort

"""
    sort_index(x)

GSL's `gsl_sort_index`: the ascending order of `x` by heapsort, which decides
the order of equal values.
"""
function sort_index(x::AbstractVector)
    n = length(x)
    p = collect(1:n)
    function downheap!(N, k)
        pk = p[k + 1]
        while k <= N ÷ 2
            j = 2k
            j < N && x[p[j + 1]] < x[p[j + 2]] && (j += 1)
            x[pk] < x[p[j + 1]] || break
            p[k + 1] = p[j + 1]
            k = j
        end
        p[k + 1] = pk
    end
    n == 0 && return p
    N = n - 1
    for k in (N ÷ 2):-1:0
        downheap!(N, k)
    end
    while N > 0
        p[1], p[N + 1] = p[N + 1], p[1]
        N -= 1
        downheap!(N, 0)
    end
    return p
end

"""
    smallest_index(x, k)

GSL's `gsl_sort_smallest_index` (sort/subsetind_source.c): the indices of the
`k` smallest values of `x` in ascending order of the values, by insertion
into a list of the smallest so far, which decides the order of equal values
(a later one before an earlier; one equal to the largest of a full list is
not taken).
"""
function smallest_index(x::AbstractVector, k::Integer)
    n = length(x)
    k > n && throw(ArgumentError("subset length k exceeds vector length n"))
    p = zeros(Int, k)
    (k == 0 || n == 0) && return p
    j = 1
    xbound = x[1]
    p[1] = 1
    for i in 2:n
        xi = x[i]
        if j < k
            j += 1
        elseif xi >= xbound
            continue
        end
        i1 = j
        while i1 > 1
            xi > x[p[i1 - 1]] && break
            p[i1] = p[i1 - 1]
            i1 -= 1
        end
        p[i1] = i
        xbound = x[p[j]]
    end
    return p
end

end # module GSLSort
