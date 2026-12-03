# inlabru's line search between linearisation points (from the core's
# src/bru/line_search.jl): inlabru's bru_line_search in R's arithmetic, with
# R's optimize() (Brent's fmin, INLACompatGPL.r_brent_fmin).

"""
    Inlabru.line_search(nonlinear, linear, u0, u1, weights; finite = true, contract = true,
                        expand = true, optimise = true, factor = (1 + √5)/2, max_step = 2.0,
                        full = false)

inlabru's `bru_line_search` in R's arithmetic: the step of its iterated
INLA from the linearisation point `u0` towards the INLA run's mode `u1`.
`nonlinear(u)` and `linear(u)` are the non-linear and the linearised
predictors at a state `u` as inlabru evaluates them, `weights` the inverse
posterior variances of the predictor (inlabru's `sd^-2`); `finite`,
`contract`, `expand` and `optimise` are the steps of `search = "all"`,
`factor` the contraction and expansion factor, `max_step` the cap on the
step, and `full` minimises the exact target rather than the quartic model
(`line_opt_method = "full"`). The norms' square roots are R's `^0.5` and
the quartic's `x⁴` R's `^` ([`Inlabru.r_pow`](@ref)), the sums R's sum()
(sequential), and the minimisations R's `optimize()`.

Returns `(state, step, active, scaled)`: `active` flags a search that
changed the step, and `scaled` a state rescaled from `u0` (inlabru's
`scale_state`, whose components keep the previous state's order) rather
than `u1` itself.
"""
function line_search(nonlinear, linear, u0::AbstractVector, u1::AbstractVector, weights::AbstractVector;
                     finite::Bool = true, contract::Bool = true, expand::Bool = true, optimise::Bool = true,
                     factor::Float64 = (1 + sqrt(5)) / 2, max_step::Float64 = 2.0, full::Bool = false)
    scalprod(a, b) = all(isfinite, a) && all(isfinite, b) ? r_sum((a .* b) .* weights) : Inf
    norm(a) = r_pow(scalprod(a, a), 0.5)
    scale(s) = u0 .+ (u1 .- u0) .* s
    fact = factor
    lin0, lin1 = linear(u0), linear(u1)
    nonlin = nonlinear(u1)
    state, step = u1, 1.0
    scaled = false
    norm01 = norm(lin1 .- lin0)
    norm1 = norm(nonlin .- lin1)
    finite_active = contract_active = expand_active = 0
    if finite || contract
        nonfinite = !all(isfinite, nonlin)
        norm0, norm1 = norm(nonlin .- lin0), norm(nonlin .- lin1)
        while (finite && nonfinite) || (contract && (norm0 > norm01 * fact || norm1 > norm01 * fact))
            finite && nonfinite ? (finite_active -= 1) : (contract_active -= 1)
            step /= fact
            state, scaled = scale(step), true
            nonlin = nonlinear(state)
            nonfinite = !all(isfinite, nonlin)
            norm0, norm1 = norm(nonlin .- lin0), norm(nonlin .- lin1)
            step < 2.0^-10 && break
        end
    end
    if expand && finite_active == 0 && contract_active == 0
        overstep = false
        norm0, norm1 = norm(nonlin .- lin0), norm(nonlin .- lin1)
        while !overstep && norm0 < norm01
            expand_active += 1
            step *= fact
            state, scaled = scale(step), true
            nonlin = nonlinear(state)
            previous = norm1
            norm0, norm1 = norm(nonlin .- lin0), norm(nonlin .- lin1)
            overstep = norm1 > previous || !isfinite(norm1)
            step > 2.0^10 && break
        end
        if (step > 1 && overstep) || !isfinite(norm1)
            expand_active -= 1
            step /= fact
            state, scaled = scale(step), true
            nonlin = nonlinear(state)
            norm0, norm1 = norm(nonlin .- lin0), norm(nonlin .- lin1)
        end
    end
    if optimise
        δlin = lin1 .- lin0
        δnonlin = (nonlin .- linear(state)) ./ (step * step)
        p = (scalprod(δlin, δlin), scalprod(δlin, δnonlin), scalprod(δnonlin, δnonlin))
        quartic(x) = ((x - 1) * (x - 1) * p[1] + 2 * (x - 1) * (x * x) * p[2]) + r_pow(x, 4.0) * p[3]
        step_opt = r_optimize(quartic, step * (1 / (fact * fact)), step * fact)
        nonlin_opt = nonlinear(scale(step_opt))
        norm1_opt = norm(nonlin_opt .- lin1)
        if norm1_opt > norm01 || full
            exact(x) = (r = nonlinear(scale(x)) .- lin1; r_sum((r .* r) .* weights))
            step_opt = r_optimize(exact, 0.0, step * fact)
            nonlin_opt = nonlinear(scale(step_opt))
            norm1_opt = norm(nonlin_opt .- lin1)
        end
        if norm1_opt < norm1
            step, state, nonlin, scaled = step_opt, scale(step_opt), nonlin_opt, true
            norm1 = norm1_opt
        end
    end
    if step > max_step
        step = max_step
        state, scaled = scale(step), true
    end
    active = finite_active + contract_active + expand_active != 0 || abs(step - 1) > 0.001
    return (state = state, step = step, active = active, scaled = scaled)
end

# R's optimize(f, c(lower, upper)) with its default tolerance.
r_optimize(f, lower::Real, upper::Real) = INLACompatGPL.r_brent_fmin(f, Float64(lower), Float64(upper), eps()^0.25)
