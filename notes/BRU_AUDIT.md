# Audit of `src/bru` against inlabru and R, and the moves (phase 3)

The generic code of `src/bru`, the path that ExactNumerics takes and that
stays in the MIT core, was checked function by function against inlabru
2.15.0.9007 ([inlabru-org/inlabru](https://github.com/inlabru-org/inlabru), GPL-2+) and the R packages whose behaviour it
reproduces (terra and sf for spatial covariates, GPL-3 and GPL-2/MIT;
fmesher, MPL-2.0, deferred by the owner). The question for each function
(INVENTORY.md, "How the classification was made") is whether it is a
line-by-line translation of GPL code, or an implementation of documented
behaviour or of a published algorithm in its own expression. The
INLACompat code, which reproduces inlabru's operations on purpose, moves to
`INLACompatGPL.Inlabru` once phase 1b has merged; it is listed at the end.

Branch `bru-phase3` (from `bru-hidden-scopy` at `eed379b`, main `031cbea`).

## Findings and changes

| function | file | finding | change |
|---|---|---|---|
| `summarise` | `predict.jl` | the moment and Monte Carlo error formulas were inlabru's statement sequence: `skew` and `ekurtosis` from the standardised samples times `(N/(N-1))³` and `(N/(N-1))⁴`, the floor `skew² - 2`, the standard deviation's error with Rao's `2N/(N-1)`, and the mean's error `(s + 2 sd_err)/√N`. inlabru documents only the columns and the moments' definitions | **rewritten** from the definitions: the moment estimators `m₃/m₂^{3/2}` and `m₄/m₂² - 3`, the standard errors `s/√N` (mean) and `s √((κ - 1)/(4N))` (the delta method; sd). inlabru's formulas moved with the INLACompat code (`INLACompatGPL.Inlabru.summary_moments`, through the hook `inlabru_summary_moments`); `predict` passes the fit's numerics |
| `spatial_input` message | `spatial_covariates.jl` | the warning reused inlabru's sentence "To avoid this basic covariate imputation, supply complete data." | reworded |
| `point_layers` message | `spatial_covariates.jl` | the warning was inlabru's "Both layer and selector specified. Ignoring selector" | reworded; the selection rule itself is eval_spatial's documented semantics (`layer`, else `selector`, else the first layer) |
| `bru_standardise_name` | `predict.jl` | the regular expression and the collapsing loop followed inlabru's `bru_standardise_names` (de minimis) | written as two replacements (characters, then runs of underscores); the names are the same |

The changes to ExactNumerics: `predict`'s `mean.mc_std_err`,
`sd.mc_std_err`, and with `max_moment` 3 or 4 `skew` and `ekurtosis`
(the means, standard deviations and quantiles are unchanged).
INLACompat's predictions keep inlabru's definitions. The ExactNumerics
snapshot of the bru tests and the inlabru vignette fits (49 entries,
1,838,929 values, against the snapshot after the hidden-node fix) differs
in 298 values, all of them these two columns of the three predictions it
records: `prediction_rstyle` (40 rows), vignette 06's detection
function (81) and vignette 19's expected counts (28). The mean's error
is now `s/√N` without inlabru's `2 sd_err/√N` (smaller by 4–43% here,
depending on the kurtosis), the standard deviation's error is 0.1–0.6%
smaller (`2` for Rao's `2N/(N-1)` and the moment estimator of the
kurtosis), and a row without spread (vignette 06 at distance 0) has
errors 0 instead of `NaN`. Every fit, mean, standard deviation and
quantile is identical. Of the rendered vignettes, only 09's `predict`
table shows these columns; it changes on the next re-render.

inlabru's own code has a slip here, inlabru bug 009 (fixed on the fork's
[`fix/009-bru-summarise-moment-scaling`](https://github.com/ecorecipes/inlabru/tree/fix/009-bru-summarise-moment-scaling)): its comment says "Use 1/N normalisation of the sample sd", but it
multiplies the third and fourth standardised moments by `(N/(N-1))³` and
`(N/(N-1))⁴`, the scaling of the variance, so its `skew` exceeds the
moment estimator by `(N/(N-1))^{3/2}` and its `ekurtosis + 3` by
`(N/(N-1))²` (3% and 4% for `N = 50`).

## Function by function

"Own" means the package's own design and expression of documented
behaviour (inlabru's or R-INLA's API and manuals) or of a published
algorithm. "INLACompat" marks code that reproduces inlabru's operations, which
moves.

### `components.jl`

| function | path | finding |
|---|---|---|
| `Component`, `COMPONENT_KINDS` | generic | own (inlabru's documented component arguments) |
| `marginal_transform`, `marginal_derivative` | generic | the documented method of `bm_marginal`/`bru_forward_transformation`: `F⁻¹(Φ(z))` from the upper tail for `z ≥ 0` and the lower one otherwise, on the log scale; two lines with Distributions.jl, and the chain rule |
| `component_map`, `component_effect` (generic branch), `component_input`, `mapper_input`, `component_kind`, `evaluate_input` | generic | own |
| `component_effect` (INLACompat branch: `r_marginal_transform`) | INLACompat | moves (with `r_arithmetic.jl`) |
| `distinct_inputs` | generic | own (sorted distinct values; inlabru's `make_unique_inputs` handles more input types) |
| `default_mapper`, `latent_block`, `with_hidden_nodes`, `hidden_like` | generic | own; hidden nodes from R-INLA's model definitions (MIT) |
| `is_grouped`, `copied_component` | generic | own |

### `mappers.jl`

| function | path | finding |
|---|---|---|
| `AbstractMapper` interface, `LinearMapper`, `IndexMapper`, `FactorMapper`, `ConstMapper`, `MatrixMapper` | generic | own: the documented mappings, one natural sparse construction each |
| `Mesh1DMapper` | generic | own: linear interpolation between knots, constant beyond them |
| `MeshMapper` | generic | own; its bases are fmesher's (MPL-2.0, deferred) |
| `KroneckerMapper`, `HiddenNodesMapper`, `visible_columns`, `index_mapper`, `model_mapper`, `sparse_rows` | generic | own (R-INLA's index layout) |

### `observations.jl`

| function | path | finding |
|---|---|---|
| `BruObservation`, `observation`, `with_remake`, `for_numerics`, `ndata`, `nrows`, `response_table`, `observation_response`, `observation_block` | generic | own |
| `Aggregation`, `aggregate`, `block_logsumexp`, `aggregation_jacobian` | generic | own: the aggregations' formulas and their derivatives, derived in the docstrings, with a shifted log-sum-exp; inlabru's `ibm_eval`/`ibm_jacobian` are structured differently (fmesher's block functions, sparse sums) |

### `model.jl`

| function | path | finding |
|---|---|---|
| `BruModel`, `used_components`, `IterationHistory`, `nlatent`, `component_labels`, `is_linear` (generic), `component_effects`, `row_predictor`, `evaluate_predictor` (generic), `nonlinear_predictor`, `Linearisation`, `linear_predictor` (generic), `shift_effect`, `effect_derivative` (generic: dual numbers), `latent_jacobian` (generic), `linearise` (generic), `compiled_model` (generic) | generic | own: the Taylor expansion with exact derivatives |
| `is_linear(::INLACompat)`, `component_order`, `joint_mode_order`, `linear_predictor(…, ::INLACompat)`, INLACompat branches of `effect_derivative`, `latent_jacobian`, `linearise`; `compat_marginal_jacobian`, `compat_component_jacobian`, `compat_latent_jacobian`, `compat_offset`, `compiled_model(…, ::INLACompat)`, `rinla_term_ids`, `stack_predictor_nodes`, `stack_links`, `stack_aux_data` | INLACompat | move (INVENTORY.md, `model.jl`) |

### `iinla.jl`

| function | path | finding |
|---|---|---|
| `bru` (the driver), `bru_theta_stage`, `initial_state`, `bru_max_iter`, `bru_fixed_point_tol` (generic methods) | generic | own: inlabru's documented method (linearise, an INLA run, a line search, the convergence rule of `bru_options`); the warm start `x̂ₖ₋₁ + step (x̂ₖ - x̂ₖ₋₁)` is one formula (de minimis) |
| INLACompat methods of `bru_optimizer`, `bru_newton`, `bru_newton_start`, `bru_state_order`, `bru_joint_mode`, `bru_theta_sd`, `bru_line_weights`, `bru_max_iter`, `bru_fixed_point_tol` | INLACompat | move |

### `line_search.jl`, `exact_line_search.jl`

| function | path | finding |
|---|---|---|
| `LineSearch` | generic | own (inlabru's option names) |
| `bru_line_search(…, ::INLACompat)` | INLACompat | moves |
| `bru_line_search(…, ::Numerics)` → `bru_exact_line_search` | generic | MIT, written in phase 1a from inlabru's published description |

### `predict.jl`

| function | path | finding |
|---|---|---|
| `bru_standardise_name` | generic | reworded (above) |
| `PredictionEffect`, `prediction_data`, `prediction_effects`, `fixed_term_name`, `fixed_columns`, `generate`, `prediction_function`, `predict` | generic | own (inlabru's documented `generate`/`predict`) |
| `summarise`, `summary_moments` | generic | rewritten (above) |
| `summary_moments(…, ::INLACompat)` | INLACompat | inlabru's formulas; moved (the hook `inlabru_summary_moments`) |

### `lgcp.jl`

| function | path | finding |
|---|---|---|
| `observation`, `lgcp`, `column_or_nothing`, `domain_names`, `stack_column` | generic | own: inlabru's documented representation of the Poisson process (points with response `wᵢ` and exposure 0, integration points with response 0 and exposure `E·weight`), and its documented compression |
| `lgcp_sample` (1-D) | generic | thinning (Lewis and Shedler 1979) from the largest log-intensity; own code (inlabru's `sample.lgcp` is vectorised and returns the points unsorted) |
| `lgcp_sample` (2-D) | generic | per-triangle thinning from the vertices' largest log-intensity with uniform points in a triangle by reflection (inlabru's documented `"triangulated"` strategy); own code: a loop over triangles with barycentric interpolation, another reflection (`(1 - u₁, 1 - u₂)`, inlabru `(1 - u₂, 1 - u₁)`) |

### `spatial_covariates.jl`

| function | path | finding |
|---|---|---|
| `SpatialRaster`, `PolygonCovariate`, `layer_names`, `layer_index`, `cell_spacing`, `layer_names_or_default`, `covariate_value`, `spatial_coordinates`, `evaluate_spatial`, `spatial_input` | generic | own |
| `raster_cell` | generic | terra's cell rule (`cellFromXY`): `⌊(y_max - y)·n_row/(y_max - y_min)⌋` and the column likewise, a point on the bottom or right edge in the last row or column; one formula and the two edge cases that define terra's behaviour (de minimis); the order of the operations matches terra's, so that points on cell boundaries fall in the same cells |
| `point_layers` | generic | eval_spatial's documented layer rule; message reworded |
| `fill_missing`, `nonmissing_cells` | generic | own: the nearest centre of a non-missing cell by exhaustive search, ties to the first in terra's cell order (inlabru calls `sf::st_nearest_feature`) |

### `integration.jl`

fmesher's integration rules (MPL-2.0: the file keeps fmesher's licence, as the
core's NOTICE records). The package's own geometry types (`Polygon`, `Polyline`, `MultiPoint`,
`polygon_location`) are in `geometry.jl` (MIT) since the release preparation.
No inlabru code: its multi-sampler handling is fmesher's `fm_int`.

### `r_arithmetic.jl`, `r_aggregation.jl`

R's arithmetic (`r_pow`, `r_exp`, …), inlabru's marginal transform in R's
arithmetic, and inlabru's aggregation mappers in R's arithmetic, with
CHOLMOD's product order: INLACompat; they move (INVENTORY.md), apart from
the mechanism (`JULIA_OPS`, `predictor_ops`, `PREDICTOR_OPS`, `call_predictor`,
`rmath_call` as a hook).

## What moved in phase 3

Branch `bru-phase3` after merging main `b038c27` (phase 1b with
`brent_minimize` and the R hooks). The INLACompat code of `src/bru` moved to
`INLACompatGPL.Inlabru` (`src/ports/inlabru.jl` and
`ports/inlabru/<file>.jl`, one file per core file), as kernels on numbers,
vectors, matrices and closures, with the core's types adapted by
`ext/INLAGPLExt/inlabru.jl`. The core calls them through hooks defined next
to their callers (DESIGN.md, "Where hooks go"); each hook's `MITBackend`
method is the generic path, so INLACompat without the companion fits
inlabru models as ExactNumerics does (exact derivatives, Julia's
arithmetic, the package's aggregation and line search, R-INLA's default
settings, no stack), with R-INLA's INLACompat engine and inlabru's stopping
rule (`bru_max_iter` 10, `rel_tol`: inlabru's documented defaults).

| hook (core) | file | companion kernel | MIT method |
|---|---|---|---|
| `inlabru_predictor_ops` | `r_arithmetic.jl` | `Inlabru.R_OPS` (`r_pow`, the C library's `exp`, `log`, …) | `JULIA_OPS` |
| `inlabru_marginal_transform`, `inlabru_marginal_derivative` | `r_arithmetic.jl` | `Inlabru.marginal_transform`, `marginal_derivative` (R's nmath, `RSession`) | `marginal_transform`, `marginal_derivative` |
| `inlabru_aggregate`, `inlabru_aggregation_jacobian` | `r_aggregation.jl` | `Inlabru.aggregate`, `aggregation_jacobian` (fmesher's block functions in R's arithmetic, `bru_compress_cp`) | `aggregate`, `aggregation_jacobian` |
| `inlabru_taylor_predictor`, `inlabru_taylor_offset` | `model.jl` | `Inlabru.taylor_predictor`, `taylor_offset` (`ibm_eval.bm_taylor`, `ibm_as_taylor`: block by block in the state's order) | `offset + A u`, `η₀ - A u` |
| `inlabru_effect_derivative`, `inlabru_latent_jacobian` | `model.jl` | `Inlabru.effect_derivative`, `latent_jacobian` (forward differences, step 10⁻⁶) | dual numbers |
| `inlabru_stack_nodes` | `model.jl` | `Inlabru.stack_nodes` (`bru_make_stack`, `inla.stack.join`) | `nothing`: the linearisation's model |
| `inlabru_line_search` | `line_search.jl` | `Inlabru.line_search` (`bru_line_search` in R's arithmetic, R's `optimize()`: `r_brent_fmin`) | `exact_line_search` (`bru_exact_line_search`'s, on closures) |
| `inlabru_control_inla` | `iinla.jl` | `Inlabru.control_inla` (h and tolerance schedule, plain optimiser from the previous basis, full Newton steps to 10⁻¹⁰) | `nothing`: R-INLA's defaults |
| `inlabru_state_order` | `iinla.jl` | `Inlabru.state_order` (`scale_state`'s order, else fixed effects then random) | `Int[]`: the model's order |
| `inlabru_rules` | `iinla.jl` | `Inlabru.RULES` (`mode$x`, `internal.summary.hyperpar`'s sds, `restart = FALSE` once converged, compressed Poisson process not row-wise) | the package's (Laplace mode at θ̂, Gaussian sds, θ re-optimised, compressed process as any aggregation) |
| `inlabru_line_weights` | `iinla.jl` | `Inlabru.line_weights` (`sd^-2`, R's `^`) | `1/sd²` |
| `inlabru_summary_moments` | `predict.jl` | `Inlabru.summary_moments` (`summarise`'s formulas) | the moment estimators (`summary_moments`) |

Deleted from the core: `r_pow`, `r_exp` … `r_atan`, `R_OPS`,
`r_marginal_transform`, `r_marginal_derivative`, the `r_block_*` functions,
`r_aggregate`, `r_aggregation_jacobian`, the INLACompat `bru_line_search`
body, `joint_mode_order`, `stack_predictor_nodes`, the INLACompat branch of
`latent_jacobian` (unreachable since stage 2: `linearise` calls
`compat_latent_jacobian` under INLACompat), and `compat_summary.jl`.

Kept in the core, and why:

* the predictor mechanism: `JULIA_OPS`, `predictor_ops`, `PREDICTOR_OPS`,
  `call_predictor`, `@inlafunction`; `rmath_call` (a hook) with
  `rmath_dist` and `rmath_family` (INVENTORY.md);
* `r_spmatmul`, the sparse product in CHOLMOD's order (decision 2), which
  INLACompat takes with or without the companion;
* the stack model given its nodes (`compiled_model(…, ::INLACompat)`:
  R-INLA's `control.predictor` A representation, APredictor and Predictor
  rows), with `stack_links` (each row's observation model), `stack_aux_data`
  (E, Ntrials and scale of every row) and `rinla_term_ids` (R-INLA's IDs, an
  SPDE field's `0, …, n - 1`): the package's own construction and R-INLA's
  conventions (MIT), not inlabru's operations; INVENTORY.md listed them with
  the rest of `model.jl`'s INLACompat code;
* the chain rule through a pipe of mappers in the pipe's order
  (`compat_component_jacobian`, `compat_marginal_jacobian`: two products,
  de minimis), whose R arithmetic goes through the marginal hooks;
* the warm start `x̂ₖ₋₁ + step (x̂ₖ - x̂ₖ₋₁)` (de minimis), and
  `bru_max_iter(::INLACompat) = 10` and `bru_fixed_point_tol(::INLACompat) =
  nothing`, inlabru's documented defaults of user options;
* `raster_cell`: terra's `cellFromXY` rule (one formula and two edge cases,
  in terra's order of operations for boundary parity), kept as de minimis
  with a provenance comment.

Checks (Julia 1.12.7, macOS arm64): the INLACompat snapshot of the inlabru
path with the companion (49 entries, 1,981,543 values: the bru and LGCP
goldens' fits, linearisations, predictions, and vignettes 06, 07 and 19)
and the ExactNumerics snapshot (49 entries, 1,838,929 values) are identical
before and after the moves, bit for bit. The companion's tests: 116 (26
new). Full suite (main `f28b2cf` merged): 13,290/13,290 with the
companion; standalone 12,830 pass, 407 broken, 0 failures (on `b038c27`:
398 broken against main's 352, all in the inlabru test sets).

Without the companion, INLACompat's inlabru fits take the generic path and
land within inlabru's stopping tolerance (`rel_tol`, 0.1 posterior sds):
the largest difference of the summaries' means and sds from inlabru's, in
its posterior sds, is 0 for the linear and aggregated goldens (bru_aggregate,
lgcp_1d), 1.3e-8 to 7.3e-4 for bru_logsumexp, bru_two_likelihoods,
bru_linear, bru_nonlinear, bru_weights_marginal and bru_marginal, 7.4e-3 for
bru_nonlinear_m3 and 5.5e-2 for bru_nonlinear_m2, where inlabru stops after
four runs. test_bru.jl checks that path in a plain test set (the
standalone run would excuse its failures): the linearisations and line
searches equal ExactNumerics', and bru_nonlinear within 0.1 sds.

## Additions since phase 3

The owner's bru gaps (branch `bru-gaps`, from main `d8c2be7`), with the
provenance of their code:

| addition | file | path | provenance |
|---|---|---|---|
| `refit`, `bru(…; initial = fit)`: `continuation`, the `IterationHistory` fields `order`, `basis`, `options` | `iinla.jl`, `model.jl` | generic | own: inlabru's documented `bru_rerun` (continue from the last state) and R-INLA's documented `mode$theta`, `mode$x` and `control.mode`; inlabru's settings of later runs go through the existing hooks (`inlabru_control_inla(before + k)`) |
| `response_block`, `aggregation_rows` | `observations.jl` | generic | own: inlabru's documented `response_block` (matched with R's `match`, here `indexin`) |
| `domain`, `samplers`, `ips` for aggregations: `integration_data` | `observations.jl` | generic | own: inlabru's documented `domain`/`samplers` (fmesher's integration points, the rows joined to `data` by block) |
| `:logitaverage_log`, `:logitaverage_identity` (`rescaled_aggregation`, `logit_aggregation_link`) | `observations.jl` | generic | own: the formulas of the existing logit types with rescaled weights |
| the same types in `Inlabru.aggregate`, `aggregation_jacobian` (`r_rescaled`, `r_logit_link`) | companion `ports/inlabru/r_aggregation.jl` | INLACompat | inlabru's `bm_logitsum(rescale = TRUE)` in R's arithmetic (GPL, with the moved code) |
| `HarmonicsMapper` | `harmonics.jl` | generic | own: inlabru's documented `bm_harmonics` basis, `cos` and `sin` of `2πk (x - a)/(b - a)` times each order's scaling; under INLACompat the C library's `cos` and `sin` (system libm, as R calls them) |
| `matern_cov`, `matern_cov_s2`, `matern_r_ops`, `legendre_polynomial` | `src/spde/matern_cov.jl` | generic | R-INLA's `inla.matern.cov` and `inla.matern.cov.s2` (R code, MIT) in its order of operations; under INLACompat R's `^` (`inlabru_predictor_ops`), R's nmath (`rmath_call`: `gammafn`, `bessel_k`, `qnorm`, `qchisq`) and GSL's Legendre polynomials (`gsl_sf_legendre_Pl`) through the hooks |
| `matern_cov_bands`, `spde_posterior`, `matern_ellipse`, `matern_s1`, `matern_manifold` | `src/bru/spde_posterior.jl` | generic | own: inlabru's documented `materncov.bands` (bands from Gaussian approximations of the log range and log variance, a region of probability `quantile`) and `spde.posterior` (its outputs); the ellipse as `log ρ = m - s r cos θ`, the circle by summing every turn |
| `inlabru_matern_ellipse`, `inlabru_matern_s1` → `Inlabru.matern_ellipse`, `matern_s1`, `r_mod` | companion `ports/inlabru/spde_posterior.jl` | INLACompat | inlabru's `materncov.bands` arithmetic (its weighting of the ellipse's ends by `(1 ∓ cos)/2`, its wrapping round the circle while the correlation exceeds 10⁻³) and R's `%%` (GPL) |
| `Component`'s `main_layer`, `main_selector`, … (`LAYER_OPTIONS`, `component_layer_input`), `spatial_input`'s `layer` and `selector`; `group_mapper`, `replicate_mapper` (`default_mapper`) | `components.jl`, `spatial_covariates.jl` | generic | own: inlabru's documented component arguments (layers by name, index or per row; a selector column; mappers of groups and replicates) |
| `<label>_latent` and `<label>_eval` in predictors and predictions: `uses_root`, `root_components`, `root_effects`, `component_evaluator`, `compat_state_jacobian`, `eval_calls`; `new_iid_values`, `iid_precision` | `model.jl`, `predict.jl`, `frontend/expressions.jl` | generic | own: inlabru's documented `<label>_eval` (`bru_comp_eval`: a component's mapper, marginal and weights at other inputs; new iid levels drawn with the precision) |
| `inlabru_state_jacobian` → `Inlabru.state_jacobian` | companion `ports/inlabru/model.jl` | INLACompat | inlabru's forward differences for root variables (`bm_expr`'s `ibm_jacobian`: the effect moved along its Jacobian's column and the latent value moved, step 10⁻⁶) |
| `iteration_timings`, `iteration_log`, `StepTimer`, `step!`, `process_cpu_times`, `bru_message!` | `diagnostics.jl`, `iinla.jl` | generic | own: inlabru's documented `bru_timings` (its tasks by iteration, CPU and elapsed seconds) and `bru_verbose`; the CPU times from `getrusage` |
| `delta_ic` | `diagnostics.jl` | generic | own: inlabru's documented `deltaIC` (fits ranked by DIC or WAIC, differences from the smallest) |
| `gcpo_settings`, `bru_gcpo`, `block_friends`, `block_gcpo`, `gcpo_table`, `observation_names`; `control_gcpo` and `blocks` of observation models | `diagnostics.jl`, `observations.jl`, `lgcp.jl` | generic | own: inlabru's documented `bru_obs_control_gcpo`, `bru_block_gcpo` and `bru_gcpo_table` (indices shifted by the preceding models' rows, a block's rows friends, a block's score the mean of its rows' with R's two-pass mean, `r_mean`); R-INLA's rule that friends are the groups without level sets (inla.R, MIT) |
| `lgcp_ic`, `delta_ic` | `diagnostics.jl` | generic | own: the criteria derived in the docstring (pointwise predictive densities of a Poisson process's counts as the cells shrink, and of block counts), the Monte Carlo errors by the delta method |
| `tidy`, `glance`, `augment`, `set_missing`, `kept_rows`, `observation_keeps`, `fit_state`, `observation_rows` | `utilities.jl` | generic | own: inlabru's documented tidiers, `bru_set_missing`, `bru_state` and `bru_index` |
| `normal_to_marginal`, `marginal_to_normal`, `transformation_value` | `utilities.jl` | generic | own: inlabru's documented transformations (a tail by `tail.split.`, on the log scale); under INLACompat R's nmath through `rmath_call` (`pnorm`, `qnorm`, `p<family>`, `q<family>`; the companion's `RSession`) |
| `block_weights`, `block_log_weights`, `block_matrix`, `block_sum`, `block_logsumexp` | `blocks.jl` | generic | own: fmesher's documented block functions (MPL-2.0, deferred), sums in row order; under INLACompat the C library's `exp` and `log` (`libm_exp`, `libm_log`) |
| `bru_control_mode`; `bru`'s `cdf`, `lincombs`, `selection`, `control_mode` and `verbose` | `iinla.jl` | generic | own: inlabru passes R-INLA's options to each run (`control.mode` with `fixed`), the final run's summaries as `inla`'s |
| `SumMapper`, `RepeatMapper`, `ReparamMapper`, `PipeMapper`, `ScaleMapper`, `ShiftMapper`, `MultiMapper`, `CollectMapper`; `mapper_value`, `mapper_jacobian`, `is_linear_mapper`, `output_rows`, `hides_nodes` | `mapper_algebra.jl`, `mappers.jl`, `components.jl` | generic | own: inlabru's documented mappers (`bm_sum`: the parts' effects summed, their Jacobians side by side; `bm_repeat`: copies, contiguous or interleaved; `bm_reparam`: `ibm_eval(mapper, input, B %*% state)`; `bm_pipe`: stages in sequence; `bm_multi`: row-wise Kronecker products, offsets combined; `bm_collect`: blocks, `hidden` for `INLA::f`), a component's affine mapper as `b + J u` (inlabru's core `bm_multi`); sums in column order, as R's `rowSums`, and under INLACompat R's sparse products (`r_spmatmul`, `sparse_dense_product`, MIT) |
| `AbstractNonlinearMapper` as a component's `marginal`: `marginal_values`, `stage_component_jacobian` | `mappers.jl`, `components.jl`, `model.jl` | generic | own: inlabru's documented marginal stage (the pipe of a component's core mapper, its marginal and its weights) and the chain rule through the stage's Jacobian |
| `MeshMapper` of a `SpaceCollection` | `mapper_algebra.jl` | generic | own: fmesher's documented `fm_basis` of an `fm_collect` (MPL-2.0, deferred): each row in the space its index names |
| `lgcp_sample` on a `SphereMesh` | `lgcp.jl` | generic | own: inlabru's documented `sample.lgcp` on the sphere (an intensity per unit area of a sphere of radius `R`, by default the mesh's raw units), by thinning a Poisson process of the flat triangles projected radially with the projection's area factor (derived in the docstring), or of the whole sphere |
| `bincount`, `devel_cvmeasure` | `gof.jl` | generic | own: inlabru's documented `bincount` (bins' shares of the integrated intensity per posterior sample, binomial counts mixed over the samples; equal integration intervals) and `devel.cvmeasure` (covariance and correlation from the variances of a sum and its parts) |
| `plotsample`, `point2count`, `clip_ring` | `plot_sampling.jl` | generic | own: inlabru's documented plot sample (a grid from a random start, its plots cut to the region, as its layout) and counts in plots; rings cut to rectangles by Sutherland and Hodgman's algorithm |
| `cv_partition`, `cv_hex`, `partition_cells`, `hexagon_grid`, `column_groups`, `hull_extent`, `grid_cells_cut`, `str_tree_order`, `clip_polygon_convex`, `convex_overlay`, `clip_ring_convex`, `side_crossing`, `nearest_float` | `cv_partition.jl` | generic | own: inlabru's documented `cv_partition` and `cv_hex` (a grid over the box of the samplers' hull, its cells as a chessboard or not; hexagons grouped by column, each cut to the samplers); the layouts of terra's grids and polygons (GPL-3; corners from the extent by products, de minimis) and of sf's hexagonal grid (`make_hex_grid`, GPL-2 or MIT); the order of GEOS's STR tree (LGPL; Leutenegger, Lopez and Edgington's published packing, with GEOS's parameters); the cutting by Weiler and Atherton's and Sutherland and Hodgman's algorithms, with Shewchuk's orientation filter and exact rational arithmetic |
| `polygon_centroid` (`hexagon_lattice`'s `align = :centroid`) | `src/spde/mesh_utilities.jl` | generic | the textbook centroid of a polygon (triangles fanned from the outer ring's first point, holes subtracted) in the evaluation order of GEOS's `Centroid` (LGPL-2.1), so that it equals sf's `st_centroid`: de minimis, the verdict of the GEOS tree order in `cv_partition.jl` above (the lead, 2026-12-02), recorded in the release preparation; the file is fmesher-derived (MPL-2.0, NOTICE) |
| `hierarchical_mesh_basis`, `basis_function_values`, `ReparamSpace`, `spde2_pcmatern(::ReparamSpace)`, `reparametrised`, `with_numerics` and `model_mapper` of its models | `hierarchical_basis.jl` | generic | own: inlabru's documented `make_hierarchical_mesh_basis` (functions centred in turn at the node farthest from the centres so far, reaching that far; values by graph distance or by harmonic extensions under the documented operators) and `inla.spde2.pcmatern_B` (`Bᵀ Mₖ B`, mapped by `bm_reparam`); the first farthest node and the components' first nodes as inlabru takes them; under INLACompat R's sparse products (`r_spmatmul`, MIT) |
| The renamed public names (the core's `docs/src/design.md`, "Public names"): `iteration_timings`, `iteration_log`, `observation_rows`, `fit_state`, `set_missing`, `fill_missing`, `block_gcpo`, `gcpo_table`, `normal_to_marginal`, `marginal_to_normal`, `lgcp_sample`; inlabru's names calling them | `diagnostics.jl`, `utilities.jl`, `spatial_covariates.jl`, `lgcp.jl`, `inlabru_names.jl` | generic | renames of the functions above (no new code) |
