# The iteration of R-INLA's θ optimiser: GSL 2.8's `vector_bfgs2` (a memoryless
# BFGS) as R-INLA modified it in gmrflib/bfgs3.c and bfgs4.c, with its line
# search (inla_linesearch.jl), moved here from the core's
# src/inference/inla_optimizer.jl (notes/PLAN.md, phase 1c), in the arithmetic
# of R-INLA's GCC-built GMRFLib and GSL. R-INLA's driver (the smart
# directions, the schedule of runs, the Hessian) stays in the core, whose
# hooks `bfgs_start` and `bfgs_step!` call these through INLAGPLExt.
module GSLMultimin

using ..GSLBLAS: ddot, dnrm2, daxpy!
using ..GSLLineSearch: LineFunction, LineSearchConstants, fletcher_line_search, parallel_line_search,
    line_value_and_slope!, change_direction!

"""
    MemorylessBFGS

State of GSL's `vector_bfgs2` as modified in R-INLA (`bfgs3`): the current
point `x0` with gradient `g0`, the unit search direction `p` with slope
`fp0 = p⋅g0`, the last decrease `delta_f`, the [`LineFunction`](@ref) along
`p`, the line search's fallback, and its parallel sectioning (`bfgs4`,
`nothing` for `bfgs3`). The direction is the BFGS update of the
identity by the last step only: `p ∝ g - A Δx - B Δg`,
`B = Δx⋅g/Δx⋅Δg`, `A = -(1 + ‖Δg‖²/Δx⋅Δg) B + Δg⋅g/Δx⋅Δg`, pointing downhill.
"""
mutable struct MemorylessBFGS{L <: LineFunction, R, S}
    x0::Vector{Float64}
    g0::Vector{Float64}
    p::Vector{Float64}
    g0norm::Float64
    pnorm::Float64
    fp0::Float64
    delta_f::Float64
    step::Float64
    constants::LineSearchConstants
    line::L
    fallback::R
    sectioning::S
end

"""
    MemorylessBFGS(value, gradient, value_and_gradient, x, constants, fallback; step = 1.0, sectioning = nothing)
        -> (state, f, g)

Start at `x` along steepest descent; returns the state, `f(x)` and `∇f(x)`.
With `sectioning`, the line searches are bfgs4's ([`parallel_line_search`](@ref)).
"""
function MemorylessBFGS(value, gradient, value_and_gradient, x::AbstractVector, constants::LineSearchConstants,
                        fallback; step::Real = 1.0, sectioning = nothing)
    f, g = value_and_gradient(x)
    x0, g0 = Vector{Float64}(x), Vector{Float64}(g)
    g0norm = dnrm2(g0)
    p = g0 .* (-1 / g0norm)
    line = LineFunction(value, gradient, value_and_gradient, x0, f, g0, p)
    state = MemorylessBFGS(x0, g0, p, g0norm, dnrm2(p), -g0norm, 0.0, Float64(step), constants, line, fallback,
                           sectioning)
    return (state, f, copy(g0))
end

"""
    bfgs_iterate!(state, x, f0) -> (status, f, g)

One step: a line search along `p` from the trial step `min(1, 2Δf/(-fp0))`
(1 after a non-decrease), then the direction update. `f0` is the reference
value for `Δf` (R-INLA passes the best value so far). Writes the new point
into `x` and returns `(status, f, g)`; the status is `:no_progress` (and
nothing moves) when the direction or gradient vanishes.
"""
function bfgs_iterate!(s::MemorylessBFGS, x::Vector{Float64}, f0::Float64)
    (s.pnorm == 0 || s.g0norm == 0 || s.fp0 == 0) && return (:no_progress, f0, nothing)
    α1 = if s.delta_f < 0
        min(1.0, 2.0 * max(-s.delta_f, 10 * eps() * abs(f0)) / (-s.fp0))
    else
        abs(s.step)
    end
    α = s.sectioning === nothing ? fletcher_line_search(s.line, s.constants, α1, s.fallback) :
        parallel_line_search(s.line, s.constants, α1, s.sectioning)
    line_value_and_slope!(s.line, α)
    x .= s.line.x_alpha
    f, g = s.line.f_alpha, copy(s.line.g_alpha)
    s.delta_f = f - f0
    Δx, Δg = x .- s.x0, g .- s.g0
    Δxg, Δgg, ΔxΔg = ddot(Δx, g), ddot(Δg, g), ddot(Δx, Δg)
    Δgnorm = dnrm2(Δg)
    A, B = 0.0, 0.0
    if ΔxΔg != 0
        B = Δxg / ΔxΔg
        A = fma(-(1.0 + Δgnorm * Δgnorm / ΔxΔg), B, Δgg / ΔxΔg)
    end
    s.p .= g
    daxpy!(-A, Δx, s.p)
    daxpy!(-B, Δg, s.p)
    s.g0 .= g
    s.x0 .= x
    s.g0norm = dnrm2(s.g0)
    s.pnorm = dnrm2(s.p)
    s.p .*= (ddot(s.p, g) >= 0 ? -1.0 : 1.0) / s.pnorm
    s.pnorm = dnrm2(s.p)
    s.fp0 = ddot(s.p, s.g0)
    change_direction!(s.line)
    return (:success, f, g)
end

end # module GSLMultimin
