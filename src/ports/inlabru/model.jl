# inlabru's linearisation and stack (from the core's src/bru/model.jl): the
# order in which it sums a Taylor expansion's terms (ibm_eval.bm_taylor,
# ibm_as_taylor), its forward differences (ibm_jacobian of bm_expr), the
# layout of the stack it passes to R-INLA (bru_make_stack, inla.stack.join)
# and the order of the components in its state.

"""
    Inlabru.taylor_predictor(offset, A, u, blocks)

inlabru's evaluation of a linearised predictor (`ibm_eval.bm_taylor`):
`offset + A[:, b] u[b]`, added block by block in the order of `blocks`, the
latent blocks of the components in the order of inlabru's state.
"""
function taylor_predictor(offset::AbstractVector, A::AbstractMatrix, u::AbstractVector, blocks)
    v = copy(offset)
    for block in blocks
        isempty(block) || (v = v .+ A[:, block] * u[block])
    end
    return v
end

"""
    Inlabru.taylor_offset(η0, A, u, blocks)

inlabru's offset of a linearisation (`ibm_as_taylor.bru_obs`): the
predictor `η0` at the state `u` less `A[:, b] u[b]`, block by block in the
order of `blocks`.
"""
function taylor_offset(η0::AbstractVector, A::AbstractMatrix, u::AbstractVector, blocks)
    offset = copy(η0)
    for block in blocks
        isempty(block) || (offset = offset .- A[:, block] * u[block])
    end
    return offset
end

"""
    Inlabru.effect_derivative(f, η0)

inlabru's row-wise derivative of a predictor with respect to an effect: the
forward difference `(f(10⁻⁶) - η0)/10⁻⁶`, where `f(t)` is the predictor
with the effect moved by `t` and `η0 = f(0)`.
"""
effect_derivative(f, η0::AbstractVector) = (f(1.0e-6) .- η0) ./ 1.0e-6

"""
    Inlabru.latent_jacobian(f, base, J, η0)

inlabru's Jacobian of a predictor that is not row-wise with respect to a
component's latent values (`ibm_jacobian` of `bm_expr`): for each column `k`
of the component's Jacobian `J`, the predictor `f(base + J[:, k]·10⁻⁶)`
with the component's effect `base` so moved, as a forward difference from
`η0`; non-finite predictors and zero differences are left out. Returns the
triplets `(I, J, V)` (row, latent value, derivative).
"""
function latent_jacobian(f, base::AbstractVector, Jc::AbstractMatrix, η0::AbstractVector)
    ε = 1.0e-6
    I, J, V = Int[], Int[], Float64[]
    for k in axes(Jc, 2)
        moved = base .+ Vector(Jc[:, k]) .* ε
        η = f(moved)
        for i in eachindex(η)
            d = (η[i] - η0[i]) / ε
            isfinite(η[i]) && d != 0.0 && (push!(I, i); push!(J, k); push!(V, d))
        end
    end
    return I, J, V
end

"""
    Inlabru.state_jacobian(f, base, J, state, η0)

inlabru's Jacobian of a predictor that uses a component's latent vector or
evaluator (root variables of `bm_expr`'s `ibm_jacobian`): for each latent
value `k`, the predictor `f(base + J[:, k]·10⁻⁶, state + 10⁻⁶ eₖ)`, with the
component's effect `base` moved along the column of its Jacobian `J` and
the latent value moved, as a forward difference from `η0`; non-finite
predictors and zero differences are left out. Returns the triplets
`(I, J, V)` (row, latent value, derivative).
"""
function state_jacobian(f, base::AbstractVector, Jc::AbstractMatrix, state::AbstractVector, η0::AbstractVector)
    ε = 1.0e-6
    I, J, V = Int[], Int[], Float64[]
    for k in axes(Jc, 2)
        moved = base .+ Vector(Jc[:, k]) .* ε
        moved_state = copy(state)
        moved_state[k] = moved_state[k] + ε
        η = f(moved, moved_state)
        for i in eachindex(η)
            d = (η[i] - η0[i]) / ε
            isfinite(η[i]) && d != 0.0 && (push!(I, i); push!(J, k); push!(V, d))
        end
    end
    return I, J, V
end

"""
    Inlabru.stack_nodes(used, order, blocks, visible)

The latent node of each of R-INLA's Predictor rows in the stack inlabru
passes to R-INLA (`bru_make_stack`): for each observation model in turn
(`used[o]`, the components it uses), its components in the order of the
state (`order`), each with all its latent values (`remove.unused = FALSE`)
that data can reach (`blocks[c][visible[c]]`: not the hidden nodes of
models such as `bym2`), components already in the stack left out
(`inla.stack.join` with `compress = TRUE`).
"""
function stack_nodes(used, order::AbstractVector{<:Integer}, blocks, visible)
    nodes = Int[]
    seen = falses(length(blocks))
    for u in used, c in filter(in(u), order)
        (seen[c] || isempty(blocks[c])) && continue
        seen[c] = true
        append!(nodes, blocks[c][visible[c]])
    end
    return nodes
end

"""
    Inlabru.state_order(scaled, previous, fixed)

The order of the components in inlabru's next linearisation state, in which
it sums the expansion and lays out the stack: the previous state's
(`previous`) if the line search rescaled the step (`scaled`: its
`scale_state` keeps the state's names), else that of the INLA run's joint
mode (`extract_property(result, "joint_mode")`): R-INLA's fixed effects
(summary.fixed), then its random effects (summary.random), each in the
model's order (`fixed[c]`: whether component `c` is a fixed effect).
"""
state_order(scaled::Bool, previous::AbstractVector{<:Integer}, fixed::AbstractVector{Bool}) =
    scaled ? collect(Int, previous) : [findall(fixed); findall(!, fixed)]
