# How ExactNumerics' results would change if the GPL-derived and Numerical
# Recipes code it uses were replaced by the MIT implementations written for
# the purpose (notes/PLAN.md, decisions 1 and 5; notes/EXACT_NUMERICS.md):
#
#   eigen       symmetric_eigen (GSL's symmv)      -> lapack_symmetric_eigen
#   splines     GSL's cspline and Steffen splines  -> NaturalInterpolant, SteffenInterpolant
#   ghq         gmrflib_ghq (NR's gauher)          -> gauss_hermite_rule (R-INLA's values, Golub–Welsch)
#   brent       brent_minimize (R's Brent_fmin)    -> brent_fmin (netlib's fmin.f)
#   betacf      beta_continued_fraction (NR betacf) -> incomplete_beta_fraction
#   linesearch  bru_line_search (inlabru's)        -> bru_exact_line_search
#
# Each run fits the same models under ExactNumerics and saves their summaries;
# `compare` reports the differences from the `before` run. Since the switches
# (phases 1a, 1d and 2) the replacements are ExactNumerics' own and patching
# them in changes nothing: `run before` with two versions of the package gives
# a switch's snapshot. `functions` compares them with INLACompat's code, GSL's
# with INLACompatGPL loaded (JULIA_LOAD_PATH as below, `using INLACompatGPL`
# first).
#
#   julia -t 1 --project=<package> exact_numerics_change.jl run <label> <outdir> [replacement,...|all]
#   julia --project=<package> exact_numerics_change.jl compare <outdir> <label>...
#   julia --project=<package> exact_numerics_change.jl functions
#
# JSON (for the goldens) and DataFrames must be loadable: run with
# JULIA_LOAD_PATH="@:<an environment with JSON>:@stdlib".
using IntegratedNestedLaplaceApproximation, DataFrames, LinearAlgebra, Random, Statistics, Serialization,
      DelimitedFiles, Printf
const INLA = IntegratedNestedLaplaceApproximation
const ROOT = pkgdir(INLA)   # the core's checkout, in the monorepo or after the split
const REPLACEMENTS = ["eigen", "splines", "ghq", "brent", "betacf", "linesearch"]

# --- the replacements, patched into the package -----------------------------

# Calls of each replacement during a fit (does the fit exercise it?).
const CALLS = Dict{String, Int}()
called(k) = (CALLS[k] = get(CALLS, k, 0) + 1; nothing)

function replace!(which::AbstractString)
    if which == "eigen"
        @eval INLA symmetric_eigen(A::AbstractMatrix{<:Real}, ::ExactNumerics) = ($called("eigen"); lapack_symmetric_eigen(A))
    elseif which == "splines"
        # ExactNumerics' splines since phase 1d (gsl_interpolant's MIT method).
    elseif which == "ghq"
        # R-INLA's values (data) for INLACompat's sizes, Golub–Welsch for
        # ExactNumerics; the 15- and 19-point rules ExactNumerics made at load
        # time (GHQ15, LOO_GRID) are replaced in place.
        @eval INLA gmrflib_ghq(n::Integer; compiled::Bool = false) =
            ($called("ghq"); compiled ? gauss_hermite_rule(n, INLACompat()) : gauss_hermite_rule(n))
        x, w = INLA.gauss_hermite_rule(INLA.INLA_GHQ_POINTS)
        INLA.GHQ15[1] .= x
        INLA.GHQ15[2] .= w
        INLA.LOO_GRID .= INLA.loo_grid(first(INLA.gauss_hermite_rule(INLA.INLA_GHQ_POINTS + 4)))
    elseif which == "brent"
        @eval INLA brent_minimize(f, lower::Real, upper::Real; tol::Real = eps()^0.25) =
            ($called("brent"); brent_fmin(f, lower, upper; tol = tol))
    elseif which == "betacf"
        @eval INLA beta_continued_fraction(a, b, x) = ($called("betacf"); incomplete_beta_fraction(a, b, x))
    elseif which == "linesearch"
        @eval INLA bru_line_search(bm::BruModel, lin::Linearisation, u0::AbstractVector, u1::AbstractVector,
                                   weights::AbstractVector, search::LineSearch) =
            ($called("linesearch"); bru_exact_line_search(bm, lin, u0, u1, weights, search))
    else
        error("unknown replacement $which")
    end
end

# --- the models --------------------------------------------------------------

function read_csv(path)
    data, header = readdlm(path, ','; header = true)
    df = DataFrame()
    for (j, h) in enumerate(vec(header))
        vals = [v isa AbstractString && v in ("NA", "") ? missing : v for v in data[:, j]]
        present = collect(skipmissing(vals))
        df[!, strip(String(h), '"')] = if all(v -> v isa Real, present)
            all(v -> isinteger(v), present) && length(present) == length(vals) ? Int.(present) :
                [ismissing(v) ? missing : Float64(v) for v in vals]
        else
            [ismissing(v) ? missing : strip(string(v), '"') for v in vals]
        end
    end
    return df
end
vignette(dir, file) = read_csv(joinpath(ROOT, "vignettes", dir, file))

golden_column(v) = [isnan(x) ? missing : x for x in gvec(v)]
gdata(name) = load_golden(name).inputs.data

function family_model(spec)
    _, formula, df, kwargs = spec
    return () -> inla(formula, df; kwargs..., cmin = 0)
end

function models()
    M = Pair{String, Any}[]
    add(name, f) = push!(M, name => f)
    # the end-to-end goldens of test/frontend/test_inla.jl
    add("frontend", () -> (d = gdata("frontend");
        inla(@inlaformula(y ~ 1 + x + grp + f(id, IID())),
             DataFrame(y = golden_column(d.y), x = gvec(d.x), grp = String.(d.grp), id = Int.(gvec(d.id))); cmin = 0)))
    poisson_df() = (d = gdata("poisson_iid_rw1");
        DataFrame(y = gvec(d.y), x = gvec(d.x), g = Int.(gvec(d.g)), t = Int.(gvec(d.t)), E = gvec(d.E)))
    add("poisson_iid_rw1", () -> inla(@inlaformula(y ~ 1 + x + f(g, IID()) + f(t, RW1())), poisson_df();
                                      family = Poisson(), E = :E, cmin = 0, dic = true, waic = true, cpo = true))
    add("gaussian_regression", () -> (d = gdata("gaussian_regression");
        inla(@inlaformula(y ~ 1 + x), DataFrame(y = gvec(d.y), x = gvec(d.x)); cmin = 0)))
    add("latent_rw2_irregular", () -> (d = gdata("latent_rw2_irregular");
        inla(@inlaformula(y ~ 1 + f(s, RW2())), DataFrame(y = gvec(d.y), s = gvec(d.s)); cmin = 0)))
    add("latent_rw_scaled", () -> (d = gdata("latent_rw_scaled");
        inla(@inlaformula(y ~ 1 + f(t, RW1(; scale_model = true)) + f(s, RW2(; scale_model = true))),
             DataFrame(y = gvec(d.y), t = gvec(d.t), s = gvec(d.s)); cmin = 0)))
    add("latent_ar1", () -> (d = gdata("latent_ar1");
        inla(@inlaformula(y ~ 1 + f(t, AR1())), DataFrame(y = gvec(d.y), t = Int.(gvec(d.t))); cmin = 0)))
    # family goldens: the t's PC prior and the skew normal's tables are
    # splines; the censored beta needs the incomplete beta function
    for name in ("t", "beta", "nbinomial", "weibullsurv")
        add("family_" * name, () -> family_model(family_spec(name))())
    end
    for name in ("beta_censor", "sn", "cenpoisson")
        add("family_" * name, () -> family_model(m15_family_spec(name))())
    end
    # the vignettes' models
    add("vignette_seeds", () -> inla(@inlaformula(r ~ x1 * x2 + f(plate, IID())), vignette("01_glmm", "seeds.csv");
                                     family = Binomial(), Ntrials = :n, cmin = 0, dic = true, waic = true))
    add("vignette_seeds_pc", () -> inla(@inlaformula(r ~ x1 * x2 + f(plate, IID(; precision = PCPrecision(1, 0.01)))),
                                        vignette("01_glmm", "seeds.csv");
                                        family = Binomial(), Ntrials = :n, cmin = 0, dic = true, waic = true))
    pc = PCPrecision(1, 0.01)
    add("vignette_tokyo_rw2", () -> inla(@inlaformula(y ~ 0 + f(time, RW2(; cyclic = true, scale_model = true, precision = pc))),
                                         vignette("02_time_series", "tokyo.csv"); family = Binomial(), Ntrials = :n, cmin = 0))
    add("vignette_tokyo_rw1", () -> inla(@inlaformula(y ~ 0 + f(time, RW1(; cyclic = true, scale_model = true, precision = pc))),
                                         vignette("02_time_series", "tokyo.csv"); family = Binomial(), Ntrials = :n, cmin = 0))
    season = Seasonal(; period = 12, precision = pc)
    options = (family = Poisson(), control_predictor = (link = 1,), cmin = 0, dic = true, waic = true)
    add("vignette_drivers_rw2", () -> inla(@inlaformula(y ~ belt + f(trend, RW2(; scale_model = true, precision = pc)) +
                                                        f(seasonal, season)), vignette("02_time_series", "drivers.csv"); options...))
    add("vignette_drivers_ar1", () -> inla(@inlaformula(y ~ belt + f(trend, AR1(; precision = pc)) + f(seasonal, season)),
                                           vignette("02_time_series", "drivers.csv"); options...))
    kidney() = (k = vignette("04_survival", "kidney.csv"); k.y = SurvivalTime.(k.time, Int.(k.event)); k)
    frailty = IID(; precision = PCPrecision(1, 0.01))
    add("vignette_kidney_weibull", () -> inla(@inlaformula(y ~ age + sex + dis1 + dis2 + dis3 + f(ID, frailty)), kidney();
                                              family = Weibull(), cmin = 0, dic = true, waic = true))
    add("vignette_kidney_coxph", () -> inla(@inlaformula(y ~ age + sex + dis1 + dis2 + dis3 + f(ID, frailty)), kidney();
                                            family = CoxPH(; n_intervals = 15), cmin = 0, dic = true, waic = true))
    add("vignette_epil", () -> inla(@inlaformula(y ~ ClBase4 + CTrt + CBT + ClAge + CV4 + f(Ind, frailty) + f(rand, frailty)),
                                    vignette("08_criteria_sampling", "epil.csv");
                                    family = Poisson(), cmin = 0, dic = true, waic = true, cpo = true))
    # six hyperparameters with R-INLA's default design for m ≥ 3, CCD, whose
    # factorial part is a resolution-V fraction for m ≥ 5: the signs and order
    # of the eigenvectors decide which points it holds
    add("simulated_six_theta", () -> begin
        rng = Xoshiro(6)
        n = 240
        df = DataFrame(g = rand(rng, 1:12, n), h = rand(rng, 1:8, n), t = repeat(1:40, 6), s = repeat(1:60, 4))
        a, b = 0.5 .* randn(rng, 12), 0.3 .* randn(rng, 8)
        trend = cumsum(0.2 .* randn(rng, 40))
        ar = zeros(60)
        for k in 2:60
            ar[k] = 0.7 * ar[k - 1] + 0.3 * randn(rng)
        end
        df.y = [1 + a[g] + b[h] + trend[t] + ar[s] + 0.4 * randn(rng) for (g, h, t, s) in zip(df.g, df.h, df.t, df.s)]
        inla(@inlaformula(y ~ 1 + f(g, IID()) + f(h, IID()) + f(t, RW1()) + f(s, AR1())), df; cmin = 0, design = CCDDesign())
    end)
    # inlabru: non-linear predictors (iterated INLA with the line search)
    nonlinear_effects = @inlaformula(~ Intercept(1) + beta(1) + field(t, RW1()))
    add("bru_nonlinear", () -> (d = gdata("bru_nonlinear");
        inla(nonlinear_effects, observation(@inlaformula(y ~ Intercept + exp(beta) * x + field),
                                            DataFrame(x = gvec(d.x), t = Int.(gvec(d.t)), y = gvec(d.y)); family = Poisson());
             cmin = 0)))
    add("bru_nonlinear_m3", () -> (d = gdata("bru_nonlinear_m3");
        inla(@inlaformula(~ Intercept(1) + beta(1) + field(t, RW1()) + grp(g, IID())),
             observation(@inlaformula(y ~ Intercept + exp(beta) * x + field + grp),
                         DataFrame(x = gvec(d.x), t = Int.(gvec(d.t)), g = Int.(gvec(d.g)), y = gvec(d.y))); cmin = 0)))
    add("bru_marginal", () -> (d = gdata("bru_marginal");
        inla(@inlaformula(~ Intercept(1) + field(g, IID(; precision = (initial = 0.0, fixed = true)); marginal = Exponential(1.0))),
             observation(@inlaformula(y ~ _), DataFrame(g = Int.(gvec(d.g)), y = gvec(d.y))); cmin = 0)))
    add("bru_logsumexp", () -> (g = load_golden("bru_logsumexp"); pix = g.inputs.pixels; blk = g.inputs.blocks;
        pixels = DataFrame(x = gvec(pix.x), block = Int.(gvec(pix[Symbol(".block")])), weight = gvec(pix.weight));
        inla(@inlaformula(~ Intercept(1) + beta(x)),
             observation(@inlaformula(count ~ Intercept + beta), pixels; family = Poisson(),
                         response_data = DataFrame(count = gvec(blk.count)), aggregate = :logsumexp); cmin = 0)))
    add("example_nonlinear_bru", () -> begin
        rng = Xoshiro(4)
        n = 60
        df = DataFrame(x = randn(rng, n), t = 1:n)
        df.y = [rand(rng, Poisson(exp(0.5 + exp(-0.3) * x + 0.3 * sin(t / 6)))) for (x, t) in zip(df.x, df.t)]
        inla(nonlinear_effects, observation(@inlaformula(y ~ Intercept + exp(beta) * x + field), df; family = Poisson()))
    end)
    return M
end

# --- snapshots ---------------------------------------------------------------

numeric_table(df) = Dict(c => [x isa Real ? Float64(x) : NaN for x in df[!, c]]
                         for c in names(df) if eltype(df[!, c]) <: Union{Missing, Real})

function snapshot(r)
    s = Dict{String, Any}()
    for f in (:summary_fixed, :summary_hyperpar, :internal_summary_hyperpar, :summary_linear_predictor,
              :summary_fitted_values)
        s[String(f)] = numeric_table(getfield(r, f))
    end
    for (k, v) in r.summary_random
        s["summary_random/" * k] = numeric_table(v)
    end
    s["mlik"] = [r.mlik.integration, r.mlik.gaussian]
    s["theta"] = Vector{Float64}(collect(r.theta.mode.θ))
    r.dic === nothing || (s["dic"] = r.dic.dic)
    r.waic === nothing || (s["waic"] = r.waic.waic)
    r.cpo === nothing || (s["cpo"] = Vector{Float64}(coalesce.(r.cpo.cpo, NaN)))
    if r.iterations !== nothing
        s["runs"] = length(r.iterations.states)
        s["converged"] = r.iterations.converged
    end
    return s
end

function run_models(label, outdir, which)
    for w in which
        replace!(w)
    end
    mkpath(outdir)
    results = Dict{String, Any}()
    times = Dict{String, Float64}()
    only = split(get(ENV, "MEASURE_MODELS", ""), ","; keepempty = false)
    for (name, fit) in models()
        isempty(only) || name in only || continue
        empty!(CALLS)
        # the replacements were defined after this function was called
        t = @elapsed r = try
            Base.invokelatest(fit)
        catch err
            @warn "$name failed" exception = (err, catch_backtrace())
            nothing
        end
        results[name] = r === nothing ? nothing : merge(snapshot(r), Dict{String, Any}("calls" => copy(CALLS)))
        times[name] = t
        @printf("%-26s %7.1f s\n", name, t)
        flush(stdout)
    end
    serialize(joinpath(outdir, label * ".jls"), (replacements = which, results = results, times = times))
end

# --- comparison --------------------------------------------------------------

const LOCATION = ("mean", "0.025quant", "0.5quant", "0.975quant")

# The largest change of a summary table, in posterior sds: of the mean and
# quantiles (|Δ|/sd), of the mode (located by a numerical optimiser, so to
# about √ε of the scale), and of the sd (|Δsd|/sd).
function table_change(a, b)
    if !haskey(a, "sd")
        return (location = maximum(c -> maximum(abs.(b[c] .- a[c]); init = 0.0), keys(a); init = 0.0), mode = 0.0, sd = 0.0)
    end
    sd = a["sd"]
    change(c) = haskey(a, c) && haskey(b, c) ?
        maximum((abs(b[c][i] - a[c][i]) / sd[i] for i in eachindex(sd) if sd[i] > 0 && isfinite(a[c][i])); init = 0.0) : 0.0
    dsd = maximum((abs(b["sd"][i] - sd[i]) / sd[i] for i in eachindex(sd) if sd[i] > 0); init = 0.0)
    return (location = maximum(change, LOCATION), mode = change("mode"), sd = dsd)
end

function compare_snapshots(A, B)
    rows = []
    for name in first.(models())
        a, b = get(A.results, name, nothing), get(B.results, name, nothing)
        if a === nothing || b === nothing
            push!(rows, (model = name, note = a === nothing ? "failed before" : "failed after"))
            continue
        end
        same = isequal(delete!(copy(a), "calls"), delete!(copy(b), "calls"))
        latent = (location = 0.0, mode = 0.0, sd = 0.0)
        for k in keys(a)
            startswith(k, "summary_") && !occursin("hyperpar", k) && haskey(b, k) || continue
            c = table_change(a[k], b[k])
            latent = (location = max(latent.location, c.location), mode = max(latent.mode, c.mode), sd = max(latent.sd, c.sd))
        end
        hyper = table_change(a["internal_summary_hyperpar"], b["internal_summary_hyperpar"])
        θsd = get(a["internal_summary_hyperpar"], "sd", Float64[])
        dθ = isempty(a["theta"]) ? 0.0 :
             maximum(abs.(b["theta"] .- a["theta"]) ./ (length(θsd) == length(a["theta"]) ? θsd : 1.0))
        dmlik = maximum(abs.(b["mlik"] .- a["mlik"]))
        crit = 0.0
        for k in ("dic", "waic")
            haskey(a, k) && (crit = max(crit, abs(b[k] - a[k])))
        end
        dcpo = haskey(a, "cpo") ? maximum((abs(y - x) / x for (x, y) in zip(a["cpo"], b["cpo"]) if isfinite(x) && x > 0);
                                          init = 0.0) : NaN
        runs = haskey(a, "runs") ? "$(a["runs"]) → $(b["runs"])" : ""
        exercised = join(sort([k for (k, v) in get(b, "calls", Dict()) if v > 0]), ", ")
        push!(rows, (model = name, identical = same, latent_location = latent.location, latent_mode = latent.mode,
                     latent_sd = latent.sd, hyper_location = hyper.location, hyper_mode = hyper.mode, hyper_sd = hyper.sd,
                     theta = dθ, mlik = dmlik, criteria = crit, cpo = dcpo, runs = runs, exercised = exercised))
    end
    return rows
end

fmt(x) = x == 0 ? "0" : isnan(x) ? "" : @sprintf("%.1e", x)

function print_comparison(io, label, rows)
    println(io, "\n### ", label, "\n")
    println(io, "| model | calls | identical | latent mean, quantiles | latent mode | latent sd | θ mean, quantiles | θ mode | θ sd | θ̂ | mlik | DIC, WAIC | CPO | bru runs |")
    println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows
        if hasproperty(r, :note)
            println(io, "| ", r.model, " | | ", r.note, " |||||||||||| ")
            continue
        end
        println(io, "| ", r.model, " | ", r.exercised, " | ", r.identical ? "yes" : "no", " | ", fmt(r.latent_location), " | ",
                fmt(r.latent_mode), " | ", fmt(r.latent_sd), " | ", fmt(r.hyper_location), " | ", fmt(r.hyper_mode), " | ",
                fmt(r.hyper_sd), " | ", fmt(r.theta), " | ", fmt(r.mlik), " | ", fmt(r.criteria), " | ", fmt(r.cpo), " | ",
                r.runs, " |")
    end
end

function compare(outdir, labels)
    A = deserialize(joinpath(outdir, "before.jls"))
    io = IOBuffer()
    for label in labels
        B = deserialize(joinpath(outdir, label * ".jls"))
        print_comparison(io, "$label ($(join(B.replacements, ", ")))", compare_snapshots(A, B))
    end
    text = String(take!(io))
    print(text)
    write(joinpath(outdir, "comparison.md"), text)
end

# --- the functions themselves --------------------------------------------------

function functions_report()
    rng = Xoshiro(2026)
    # eigenvalues: LAPACK's against the GSL port's, on random SPD matrices
    worst_λ = 0.0
    for _ in 1:200, n in (2, 3, 5, 8)
        B = randn(rng, n, n)
        A = B * B' + 0.1I
        λg = sort(first(INLA.symmetric_eigen(A, INLACompat())))
        λl = first(INLA.lapack_symmetric_eigen(A))
        worst_λ = max(worst_λ, maximum(abs.(λl .- λg) ./ abs.(λg)))
    end
    println("eigenvalues, LAPACK vs GSL's symmv (relative): ", fmt(worst_λ))
    # splines on random data
    wn = ws = 0.0
    for _ in 1:200
        n = rand(rng, 3:40)
        x = cumsum(0.01 .+ rand(rng, n))
        y = randn(rng, n)
        q = cumsum(rand(rng, n))
        t = range(x[1], x[end]; length = 97)
        g, m = INLA.gsl_interpolant(x, y, INLACompat()), INLA.NaturalInterpolant(x, y)
        wn = max(wn, maximum(abs(INLA.evaluate(g, u) - INLA.evaluate(m, u)) for u in t) / maximum(abs, y))
        g2, m2 = INLA.gsl_interpolant(x, q, INLACompat(); monotone = true), INLA.SteffenInterpolant(x, q)
        ws = max(ws, maximum(abs(INLA.evaluate(g2, u) - INLA.evaluate(m2, u)) for u in t) / maximum(abs, q))
    end
    println("natural cubic spline vs GSL's cspline (relative to max|y|): ", fmt(wn))
    println("Steffen interpolant vs GSL's steffen (relative to max|y|): ", fmt(ws))
    # Gauss–Hermite: Golub–Welsch (ExactNumerics) against gmrflib_ghq as
    # ExactNumerics computes it today; R-INLA's tables (INLACompat) against
    # the port in R-INLA's arithmetic
    for n in (15, 19, 51, 64)
        x0, w0 = INLA.gmrflib_ghq(n)
        x1, w1 = INLA.gauss_hermite_rule(n)
        println("Gauss–Hermite n = $n, Golub–Welsch vs gmrflib_ghq: nodes ", fmt(maximum(abs.(x1 .- x0))),
                ", weights (relative) ", fmt(maximum(abs.(w1 .- w0) ./ w0)))
    end
    tables = all(INLA.gauss_hermite_rule(n, INLACompat()) == INLA.gmrflib_ghq(n; compiled = true) for n in keys(INLA.RINLA_GAUSS_HERMITE))
    println("Gauss–Hermite tables (INLACompat) identical to gmrflib_ghq(n; compiled = true): ", tables)
    # Brent
    wb = 0.0
    for _ in 1:500
        c, s = randn(rng), 0.1 + rand(rng)
        f(x) = (x - c)^2 / s + 0.3 * sin(3x)
        a = INLA.brent_minimize(f, c - 3, c + 3)
        b = INLA.brent_fmin(f, c - 3, c + 3)
        wb = max(wb, abs(a - b))
    end
    println("Brent: fmin.f vs R's Brent_fmin, largest |Δx| at tol = eps^(1/4): ", fmt(wb))
    # the incomplete beta's continued fraction
    wf = 0.0
    for _ in 1:20_000
        a, b = exp(3 * randn(rng)), exp(3 * randn(rng))
        x = rand(rng) * (a + 1) / (a + b + 2)
        old, new = INLA.beta_continued_fraction(a, b, x), INLA.incomplete_beta_fraction(a, b, x)
        wf = max(wf, abs(new - old) / abs(old))
    end
    println("incomplete beta continued fraction, A&S/Lentz vs NR's betacf (relative): ", fmt(wf))
end

# --- main --------------------------------------------------------------------

include(joinpath(ROOT, "test", "golden.jl"))
include(joinpath(ROOT, "test", "likelihoods", "family_goldens_m15.jl"))

if isempty(ARGS)
    # included for its functions
elseif ARGS[1] == "run"
    which = length(ARGS) >= 4 ? (ARGS[4] == "all" ? REPLACEMENTS : split(ARGS[4], ",")) : String[]
    run_models(ARGS[2], ARGS[3], which)
elseif ARGS[1] == "compare"
    compare(ARGS[2], ARGS[3:end])
elseif ARGS[1] == "functions"
    functions_report()
end
