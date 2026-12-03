# The settings and rules of inlabru's iterated INLA (from the core's
# src/bru/iinla.jl): inlabru's iinla, with the settings of inla.rerun.

"""
    Inlabru.control_inla(k)

inlabru's settings of R-INLA for INLA run `k` of its iterated INLA, or
`nothing` for the first run, which takes R-INLA's defaults. From the second
run on, `h` and `tolerance` shrink from R-INLA's defaults (0.005): `h` to a
fifth of the default, then to three quarters of the previous run's but at
least a tenth of the default; `tolerance` to a hundredth of the default,
then to a tenth of the previous run's but at least the default's square.
The optimiser runs once, from the previous run's final basis (`plain`:
`optimise.strategy = "plain"`; `use_directions`: `use.directions`), and
R-INLA's Newton iterations take full steps from the start (`step_factor`,
`step.factor = 1`) to `tolerance_step` (`tolerance.step = 1e-10`).
inlabru's `stencil = 9` is left out: R-INLA resets stencils other than 5
and 7 to 5.
"""
function control_inla(k::Integer)
    k == 1 && return nothing
    h, tolerance = 0.005, 0.005
    for _ in 2:k
        h = h == 0.005 ? 0.2 * h : max(0.1 * 0.005, 0.75 * h)
        tolerance = tolerance == 0.005 ? 0.01 * tolerance : max(0.005^2, 0.1 * tolerance)
    end
    return (h = h, tolerance = tolerance, plain = true, use_directions = true, step_factor = 1.0,
            tolerance_step = 1.0e-10)
end

"""
    Inlabru.RULES

How inlabru's iterated INLA reads R-INLA's results and treats its models:

* `joint_mode = :latent_mode`: the INLA run's joint mode is R-INLA's
  `mode\$x`, the latent mode at the optimiser's best evaluation;
* `theta_sd = :marginal`: the convergence check divides by the posterior
  sds of R-INLA's `internal.summary.hyperpar`;
* `hold_theta = true`: once converged, the final INLA run keeps θ at the
  last run's mode (`control.mode = list(restart = FALSE)`);
* `compressed_cp_rowwise = false`: the predictor of a compressed Poisson
  process (`bru_compress_cp`) is not row-wise, so the model is iterated even
  when it is linear, and differentiated by latent value.
"""
const RULES = (joint_mode = :latent_mode, theta_sd = :marginal, hold_theta = true, compressed_cp_rowwise = false)

"""
    Inlabru.line_weights(sd)

The weights of inlabru's line search from the posterior sds of the
predictor's rows: `sd^-2`, with R's `^`.
"""
line_weights(sd::AbstractVector) = r_pow.(sd, -2.0)
