# inlabru's aggregation mappers in R's arithmetic (from the core's
# src/bru/r_aggregation.jl): bm_aggregate, bm_logsumexp, bm_logitaverage and
# bm_logitsum on fmesher's fm_block functions (R 4.6, fmesher 0.8.0.9005),
# with R's exp and log (the C library's), R's plogis, and block sums
# accumulated in row order (R's sum, and the duplicates of Matrix's
# sparseMatrix); and inlabru's compressed Poisson process (bru_compress_cp).

# The sum over each block of `x`, in row order (fmesher's sparseMatrix sums and
# stats::aggregate's sum).
function r_block_sum(block::AbstractVector{<:Integer}, x::AbstractVector, nblock::Integer)
    s = zeros(nblock)
    for (i, b) in enumerate(block)
        s[b] += x[i]
    end
    return s
end

# The largest value of each block, as R's max (fm_block_log_shift); 0 for
# blocks without rows.
function r_block_max(block::AbstractVector{<:Integer}, v::AbstractVector, nblock::Integer)
    shift = zeros(nblock)
    seen = falses(nblock)
    for (i, b) in enumerate(block)
        x = v[i]
        if !seen[b]
            shift[b], seen[b] = x, true
        elseif isnan(x) || x > shift[b]
            isnan(shift[b]) || (shift[b] = x)
        end
    end
    return shift
end

# fmesher's fm_block_log_weights: log(w), less each block's log-sum-exp if
# `rescale`.
function r_block_log_weights(block::AbstractVector{<:Integer}, weights::AbstractVector, nblock::Integer, rescale::Bool)
    lw = [r_log(w) for w in weights]
    rescale || return lw
    shift = r_block_max(block, lw, nblock)
    s = r_block_sum(block, [r_exp(lw[i] - shift[block[i]]) for i in eachindex(lw)], nblock)
    log_rescale = [r_log(s[b]) + shift[b] for b in 1:nblock]
    return [lw[i] - log_rescale[block[i]] for i in eachindex(lw)]
end

# fmesher's fm_block_logsumexp_eval (log = TRUE): log Σ exp(vᵢ + log wᵢ) of
# each block, shifted by its largest term.
function r_block_logsumexp(block::AbstractVector{<:Integer}, values::AbstractVector, log_weights::AbstractVector,
                           nblock::Integer)
    wv = values .+ log_weights
    shift = r_block_max(block, wv, nblock)
    s = r_block_sum(block, [r_exp(wv[i] - shift[block[i]]) for i in eachindex(wv)], nblock)
    return [r_log(s[b]) + shift[b] for b in 1:nblock]
end

r_plogis_log(x::Real) = RSession.plogis(Float64(x), 0.0, 1.0, true, true)

# Whether an aggregation type rescales its weights (bm_aggregate(type);
# bm_logitsum(rescale = TRUE) for the logit averages), and the link of the
# logit types (bm_logitsum's `link`).
r_rescaled(type::Symbol) = type in (:average, :logaverageexp, :logitaverage, :logitaverage_log, :logitaverage_identity)
r_logit_link(type::Symbol) =
    type in (:logitsum_log, :logitaverage_log) ? :log :
    type in (:logitsum_identity, :logitaverage_identity) ? :identity : :logit

"""
    Inlabru.aggregate(type, block, weights, raw_weights, nblock, cp_points, η)

inlabru's aggregation of the predictor `η` of the data rows into `nblock`
blocks (`ibm_eval` of its aggregation mappers), with fmesher's block
functions in R's arithmetic. Row `i` goes to block `block[i]`; `raw_weights`
are the weights as given, `weights` those of sums and averages (rescaled to
sum to 1 in each block for averages). `type` is `:sum`, `:average`,
`:logsumexp`, `:logaverageexp`, `:logitaverage`, `:logitsum_log`,
`:logitsum_identity`, `:logitaverage_log` or `:logitaverage_identity`
(bm_logitsum with `rescale = TRUE` and the log or identity link). With
`cp_points > 0`, inlabru's compressed Poisson process (`bru_compress_cp`):
each block's average of `ηᵢ wᵢ` over the first `cp_points` rows (the
points), then the predictors of the other rows (the integration points).
"""
function aggregate(type::Symbol, block::AbstractVector{<:Integer}, weights::AbstractVector, raw_weights::AbstractVector,
                   nblock::Integer, cp_points::Integer, η::AbstractVector)
    b, w, n = block, raw_weights, nblock
    if cp_points > 0
        np = cp_points
        count = r_block_sum(view(b, 1:np), ones(np), n)
        out = zeros(n)
        for i in 1:np
            out[b[i]] += (η[i] * w[i]) * (1.0 / count[b[i]])
        end
        for i in (np + 1):length(b)
            out[b[i]] = η[i]
        end
        return out
    end
    type in (:sum, :average) && return r_block_sum(b, η .* weights, n)
    lw = r_block_log_weights(b, w, n, r_rescaled(type))
    type in (:logsumexp, :logaverageexp) && return r_block_logsumexp(b, η, lw, n)
    v1 = r_block_logsumexp(b, r_plogis_log.(η), lw, n)
    link = r_logit_link(type)
    link === :log && return v1
    link === :identity && return r_exp.(v1)
    return v1 .- r_block_logsumexp(b, r_plogis_log.(.-η), lw, n)
end

"""
    Inlabru.aggregation_jacobian(type, block, weights, raw_weights, nblock, η)

The Jacobian of [`Inlabru.aggregate`](@ref) (without a compressed Poisson
process) with respect to `η`, as inlabru computes it in R (`ibm_jacobian`
of its aggregation mappers), as triplets `(I, J, V)`: block `I[k]`, data row
`J[k]`, value `V[k]`. Sums and averages leave out the rows of zero weight
(fm_block's nonzero weights).
"""
function aggregation_jacobian(type::Symbol, block::AbstractVector{<:Integer}, weights::AbstractVector,
                              raw_weights::AbstractVector, nblock::Integer, η::AbstractVector{<:Real})
    b, w, n, m = block, raw_weights, nblock, length(block)
    if type in (:sum, :average)
        keep = findall(!iszero, weights)
        return b[keep], keep, weights[keep]
    end
    lw = r_block_log_weights(b, w, n, r_rescaled(type))
    if type in (:logsumexp, :logaverageexp)
        ws = η .+ lw
        shift = r_block_max(b, ws, n)
        e = [r_exp(ws[i] - shift[b[i]]) for i in 1:m]
        total = r_block_sum(b, e, n)
        return b, 1:m, [e[i] / total[b[i]] for i in 1:m]
    end
    s1, s2 = r_plogis_log.(η), r_plogis_log.(.-η)
    w1 = s1 .+ lw
    link = r_logit_link(type)
    link === :identity && return b, 1:m, [r_exp(w1[i] + s2[i]) for i in 1:m]
    shift1 = r_block_max(b, w1, n)
    e1 = [r_exp(w1[i] - shift1[b[i]]) for i in 1:m]
    total1 = r_block_sum(b, e1, n)
    scale1 = [r_exp(s2[i]) / total1[b[i]] for i in 1:m]
    link === :log && return b, 1:m, e1 .* scale1
    w2 = s2 .+ lw
    shift2 = r_block_max(b, w2, n)
    e2 = [r_exp(w2[i] - shift2[b[i]]) for i in 1:m]
    total2 = r_block_sum(b, e2, n)
    scale2 = [-r_exp(s1[i]) / total2[b[i]] for i in 1:m]
    return b, 1:m, e1 .* scale1 .- e2 .* scale2
end
