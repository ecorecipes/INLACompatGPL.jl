# Tests of INLACompatGPL. Values that R-INLA's own Rmath, Arm's libamath or R
# compute are checked bit for bit by the opt-in parity tests (set
# INLACOMPATGPL_PARITY=1 on a machine with the references, see
# jll/verify_parity.jl); the others check the wrappers' plumbing.
using INLACompatGPL
using INLACompatGPL: Rmath, RSession, GSL, r_fft
using Test

@testset "INLACompatGPL" begin
    @testset "GSL 2.8 (GSL_jll)" begin
        @test startswith(GSL.version(), "2.8")
        @test GSL.sf_lngamma(5.0) ≈ log(24.0)
        @test GSL.cdf_ugaussian_Pinv(0.975) ≈ 1.959963984540054
        @test GSL.sf_lambert_W0(1.0) ≈ 0.5671432904097838
        @test GSL.cdf_poisson_P(UInt32(3), 2.0) ≈ 0.857123460498547
        @test GSL.ran_dirichlet_lnpdf([1.0, 1.0, 1.0], [0.2, 0.3, 0.5]) ≈ log(2.0)
        @test GSL.sf_bessel_lnKnu(1.0, 1.0e3) ≈ -1000 - 0.5 * log(2000 / π) atol = 1e-2
        # An underflow, which GSL reports: R-INLA's GSL returns the value
        # (handler off) where GSL's default handler would abort.
        @test GSL.cdf_gamma_P(1.0e-300, 50.0, 1.0) == 0.0
    end

    @testset "RSession (Rmath_jll)" begin
        @test RSession.pnorm(0.0, 0.0, 1.0, true, false) === 0.5
        @test RSession.qnorm(0.975, 0.0, 1.0, true, false) ≈ 1.959963984540054
        @test RSession.lgammafn(5.0) ≈ log(24.0)
        @test RSession.call(:plogis, 0.0, 0.0, 1.0, true, true) ≈ log(0.5)
        @test RSession.call(:qweibull, 0.5, 2.0, 1.0, true, false) ≈ sqrt(log(2.0))
    end

    @testset "ports of GSL's and R's code" begin
        # GSL's log K₁ and Poisson distribution function: the ports agree
        # with the library but in the last bits, for about 0.2% of arguments.
        x = exp.(range(log(1e-4), log(700.0); length = 2000))
        lib = [GSL.sf_bessel_lnKnu(1.0, t) for t in x]
        port = INLACompatGPL.gsl_bessel_lnK1.(x)
        @test count(port .!= lib) <= 0.01 * length(x)
        @test all(isapprox.(port, lib; rtol = 1e-14, atol = 1e-15))
        @test isnan(INLACompatGPL.gsl_bessel_lnK1(-1.0))
        μ = exp.(range(log(1e-3), log(1e4); length = 2000))
        k = [max(0, round(Int, m + 2 * sqrt(m) * sin(i))) for (i, m) in enumerate(μ)]
        lib = [GSL.cdf_poisson_P(k[i], μ[i]) for i in eachindex(μ)]
        port = INLACompatGPL.gsl_cdf_poisson_P.(k, μ)
        @test count(port .!= lib) <= 0.01 * length(μ)
        @test all(isapprox.(port, lib; rtol = 1e-13))
        # R's splines: fmm reproduces cubics, hyman keeps monotone data monotone.
        xs = [0.0, 0.3, 1.1, 1.5, 2.9, 3.0, 4.2]
        cubic(t) = t^3 - 2t^2 + 0.5t - 1
        b, c, d = INLACompatGPL.r_fmm_spline(xs, cubic.(xs))
        @test INLACompatGPL.r_spline_eval(xs, cubic.(xs), b, c, d, [2.0, 5.0]) ≈ cubic.([2.0, 5.0]) rtol = 1e-12
        ym = [0.0, 0.0, 1.0, 1.0, 2.0, 2.5, 4.0]
        b, c, d = INLACompatGPL.r_hyman_spline(xs, ym)
        @test all(diff(INLACompatGPL.r_spline_eval(xs, ym, b, c, d, collect(range(0, 4.2; length = 400)))) .>= -1e-14)
        # R's optimize() (R's own result) and the digits of as.character().
        @test INLACompatGPL.r_brent_fmin(t -> (t - 1 / 3)^2, 0.0, 2.0, eps()^0.25) == 0.33333333333333331
        @test INLACompatGPL.r_character_value(-14.9513951395139486) == -14.951395139514
        @test INLACompatGPL.r_character_value(0.1 + 0.2) === 0.3
        # R's contr.poly(): orthonormal columns, with R's rounding (its .L
        # contrast of 3 levels is -9.07e-17, not 0, in the middle)
        P = INLACompatGPL.r_contr_poly(3)
        @test P[2, 1] == -9.073799640789275e-17
        @test isapprox(P' * P, [1.0 0.0; 0.0 1.0]; atol = 1e-15)
        # GSL's index of the smallest values: the library's, ties included
        # (a later equal value first; one equal to the largest of a full list
        # left out).
        lib_smallest(v, k) = (p = zeros(Csize_t, k);
                              ccall((:gsl_sort_smallest_index, INLACompatGPL.GSL_jll.libgsl), Cint,
                                    (Ptr{Csize_t}, Csize_t, Ptr{Float64}, Csize_t, Csize_t), p, k, v, 1, length(v));
                              Int.(p) .+ 1)
        same = map(1:500) do i
            v = isodd(i) ? Float64.(rand(0:3, 12)) : randn(12)
            k = rand(1:12)
            INLACompatGPL.GSLSort.smallest_index(v, k) == lib_smallest(v, k)
        end
        @test all(same)
        @test INLACompatGPL.GSLSort.smallest_index([1.0, 0.0, 1.0, 0.0], 2) == [4, 2]
        # R-INLA's adaptive cubature (integrator.c; checked bit for bit
        # against the C as R-INLA's binary compiles it, and through R-INLA's
        # interpolated marginals of the hyperparameters in the core's tests).
        C = INLACompatGPL.Cubature
        g(x) = exp(-0.5 * ((x[1] - 0.3)^2 / 0.5 + (x[2] + 0.2)^2 / 2))
        value, err, status = C.adapt_integrate(g, [-6.0, -8.0], [6.0, 8.0], 100000, 1e-6, 1e-5)
        @test status == 0 && isapprox(value, 2π; rtol = 1e-5) && err <= 1e-5 * value
        value, err, status = C.adapt_integrate(x -> exp(-x[1]^2 / 2), [-8.0], [8.0], 0, 0.0, 1e-12)
        @test status == 0 && isapprox(value, sqrt(2π); rtol = 1e-12)
        @test C.adapt_integrate(x -> 2.5, Float64[], Float64[], 0, 0.0, 0.0) == (2.5, 0.0, 0)
        # too few evaluations for one rule: no estimate; for one subdivision: the rule's
        @test C.adapt_integrate(g, [-6.0, -8.0], [6.0, 8.0], 16, 0.0, 0.0) == (0.0, 0.0, -1)
        @test C.adapt_integrate(g, [-6.0, -8.0], [6.0, 8.0], 50, 0.0, 0.0)[3] == -1
    end

    @testset "inlabru's operations (Inlabru)" begin
        I = INLACompatGPL.Inlabru
        # R's `^`: squares, small cubes and fourth powers as products, R's
        # special values, the C library's pow otherwise.
        @test I.r_pow(3.0, 2.0) === 9.0 && I.r_pow(-2.0, 3.0) === -8.0 && I.r_pow(1.5, 4.0) === 1.5 * 1.5 * 1.5 * 1.5
        @test I.r_pow(0.0, -1.0) === Inf && I.r_pow(1.0, NaN) === 1.0 && I.r_pow(-Inf, 3.0) === -Inf
        @test I.r_pow(2.0, 0.5) ≈ sqrt(2.0) && I.r_pow(12.0, 3.0) ≈ 1728.0
        @test I.R_OPS.pow === I.r_pow && I.R_OPS.exp(1.0) ≈ ℯ && I.R_OPS.log(2.0, 8.0) ≈ 3.0
        # The marginal mapper: Exp(1)'s median at z = 0, its derivative.
        @test I.marginal_transform(:exp, (1.0,), 0.0) ≈ log(2.0)
        v = I.marginal_transform(:gamma, (2.0, 0.5), -0.4)
        @test I.marginal_derivative(:gamma, (2.0, 0.5), -0.4, v) ≈
              (I.marginal_transform(:gamma, (2.0, 0.5), -0.4 + 1e-6) - v) / 1e-6 rtol = 1e-4
        # Aggregations: sums with weights, log-sum-exp, a compressed Poisson
        # process (block averages of ηᵢwᵢ over the points, then the
        # integration points), and the Jacobian's triplets.
        block, w, η = [1, 1, 2], [0.5, 1.5, 2.0], [0.2, -0.1, 0.7]
        @test I.aggregate(:sum, block, w, w, 2, 0, η) ≈ [0.5 * 0.2 - 1.5 * 0.1, 2.0 * 0.7]
        @test I.aggregate(:logsumexp, block, w, w, 2, 0, η) ≈ [log(0.5exp(0.2) + 1.5exp(-0.1)), log(2.0) + 0.7]
        @test I.aggregate(:sum, [1, 1, 2], w, [2.0, 4.0, 1.0], 2, 2, [1.0, 3.0, 5.0]) == [(2.0 + 12.0) / 2, 5.0]
        r, c, x = I.aggregation_jacobian(:logsumexp, block, w, w, 2, η)
        @test r == block && c == 1:3 && x[1] + x[2] ≈ 1.0 && x[3] ≈ 1.0
        r, c, x = I.aggregation_jacobian(:sum, block, [0.5, 0.0, 2.0], [0.5, 0.0, 2.0], 2, η)
        @test (r, c, x) == ([1, 2], [1, 3], [0.5, 2.0])
        # bm_logitsum(rescale = TRUE): the log and the value of the blocks'
        # weighted average probability, and the latter's derivatives.
        p = 1 ./ (1 .+ exp.(-η))
        average = [(0.5p[1] + 1.5p[2]) / 2.0, p[3]]
        @test I.aggregate(:logitaverage_log, block, w, w, 2, 0, η) ≈ log.(average)
        @test I.aggregate(:logitaverage_identity, block, w, w, 2, 0, η) ≈ average
        r, c, x = I.aggregation_jacobian(:logitaverage_identity, block, w, w, 2, η)
        @test r == block && c == 1:3 && x ≈ [0.25, 0.75, 1.0] .* p .* (1 .- p)
        # materncov.bands: the ellipse's points (κ, variance), R's %%, and the
        # covariance round a circle, wrapped while the correlation at whole
        # turns exceeds 1e-3.
        κ, v = I.matern_ellipse(1.0, 0.2, 0.3, -0.5, 0.4, 0.95, 4)
        qq = sqrt(-2 * log(0.05))
        @test κ[2] ≈ sqrt(8.0) / exp(0.2 + 0.3qq) && κ[4] ≈ sqrt(8.0) / exp(0.2 - 0.3qq)
        @test v[1] ≈ exp(-0.5 + 0.4qq) && v[4] ≈ exp(-0.5)
        @test I.r_mod(5.5, 4.0) == 1.5 && I.r_mod(-1.0, 4.0) == 3.0
        @test I.matern_s1(x -> exp.(-x), x -> exp.(-x), [0.5], 4.0) ≈ [sum(exp.(-[0.5, 3.5, 4.5, 7.5, 8.5, 11.5]))]
        # The Taylor expansion's sums by block, forward differences.
        A, u, off = [1.0 2.0 0.5; -1.0 0.0 3.0], [0.3, -0.2, 1.1], [0.1, 0.2]
        blocks = [3:3, 1:2]
        @test I.taylor_predictor(off, A, u, blocks) ≈ off .+ A * u
        @test I.taylor_offset(off, A, u, blocks) ≈ off .- A * u
        @test I.effect_derivative(t -> [2.0, -1.0] .* t .+ 1.0, [1.0, 1.0]) ≈ [2.0, -1.0]
        r, c, x = I.latent_jacobian(e -> 3.0 .* e, [1.0, 2.0], [1.0 0.0; 0.0 1.0], [3.0, 6.0])
        @test r == [1, 2] && c == [1, 2] && x ≈ [3.0, 3.0]
        # A predictor of the effect and the latent vector (root variables).
        r, c, x = I.state_jacobian((e, s) -> 2.0 .* e .+ [s[1], 3.0 * s[2]], [1.0, 2.0], [1.0 0.0; 0.0 1.0],
                                   [0.5, 0.5], [2.5, 5.5])
        @test r == [1, 2] && c == [1, 2] && x ≈ [3.0, 5.0]
        # The stack's Predictor nodes (visible values, each component once)
        # and the state's order.
        @test I.stack_nodes([[1, 2], [2, 3]], [2, 1, 3], [1:2, 3:3, 4:6], [[1, 2], [1], [1, 3]]) == [3, 1, 2, 4, 6]
        @test I.state_order(true, [3, 1, 2], [false, true, false]) == [3, 1, 2]
        @test I.state_order(false, [3, 1, 2], [false, true, false]) == [2, 1, 3]
        # The settings of the INLA runs, the rules, the line search's weights.
        @test I.control_inla(1) === nothing
        @test I.control_inla(2).h ≈ 0.001 && I.control_inla(2).tolerance ≈ 5e-5
        @test I.control_inla(3).h ≈ 0.00075 && I.control_inla(3).tolerance ≈ 2.5e-5
        @test I.RULES.hold_theta && !I.RULES.compressed_cp_rowwise
        @test I.line_weights([0.5, 2.0]) == [4.0, 0.25]
        # The line search on a linear predictor stays at the new mode.
        lin(x) = [1.0, 2.0] .* x[1]
        s = I.line_search(lin, lin, [0.0], [1.0], [1.0, 1.0])
        @test s.state ≈ [1.0] && !s.active
        # bru_summarise's moments: inlabru's (N/(N-1))³ scaling of the skewness.
        X = [1.0 2.0 4.0 8.0; 0.0 1.0 0.0 1.0]
        m = vec(sum(X; dims = 2)) ./ 4
        sd = [sqrt(sum((X[i, :] .- m[i]) .^ 2) / 3) for i in 1:2]
        skew, ekurtosis, mean_err, sd_err = I.summary_moments(X, m, sd)
        @test skew[1] ≈ sum(((X[1, :] .- m[1]) ./ sd[1]) .^ 3) / 4 * (4 / 3)^3
        @test mean_err ≈ (sd .+ 2 .* sd_err) ./ 2
    end

    if !INLACompatGPL.is_available()
        @info "libinlacompatgpl is not available on this platform; skipping its tests"
        return
    end

    @testset "libinlacompatgpl" begin
        info = INLACompatGPL.library_info()
        @test info.abi == 1
        @test occursin("R 4.5.3", info.build)
        @test isfile(info.path)
    end

    @testset "Rmath" begin
        @test Rmath.pnorm(0.0, 0.0, 1.0, true, false) === 0.5
        @test Rmath.dnorm(0.0, 0.0, 1.0, false) ≈ 1 / sqrt(2π)
        @test Rmath.qnorm(0.975, 0.0, 1.0, true, false) ≈ 1.959963984540054
        @test Rmath.gammafn(5.0) ≈ 24.0
        @test abs(Rmath.lgammafn(1.0)) < 1e-15
        p = Rmath.pgamma(2.5, 3.0, 1.5, true, false)
        @test Rmath.qgamma(p, 3.0, 1.5, true, false) ≈ 2.5
        @test Rmath.bessel_k(1.0, 0.5, 1.0) ≈ sqrt(π / 2) * exp(-1.0)
        @test Rmath.pt(0.0, 3.0, true, false) ≈ 0.5
        @test Rmath.R_pow_di(2.0, 10) === 1024.0
        @test Rmath.call(:qbeta, 0.5, 2.0, 2.0, true, false) ≈ 0.5
        @test Rmath.call(:plogis, 0.0, 0.0, 1.0, true, true) ≈ log(0.5)
        # R-INLA's Rmath and R's agree to the last bits only (exp, log, ... differ)
        x = 0.1:0.37:9.0
        @test Rmath.pgamma.(x, 2.5, 1.0, true, false) ≈ RSession.pgamma.(x, 2.5, 1.0, true, false)
        @test Rmath.bessel_k.(x, 1.5, 1.0) ≈ RSession.bessel_k.(x, 1.5, 1.0)
    end

    @testset "Arm Optimized Routines" begin
        for x in (-3.7, -0.4, 0.1, 1.0, 2.5, 30.0)
            @test INLACompatGPL.amath_exp(x) ≈ exp(x)
            @test INLACompatGPL.amath_expm1(x) ≈ expm1(x)
            @test INLACompatGPL.amath_sinh(x) ≈ sinh(x)
            @test INLACompatGPL.amath_atan(x) ≈ atan(x)
            x > 0 && @test INLACompatGPL.amath_log(x) ≈ log(x)
            x > 0 && @test INLACompatGPL.amath_log10(x) ≈ log10(x)
            x > 0 && @test INLACompatGPL.amath_log2(x) ≈ log2(x)
            x > -1 && @test INLACompatGPL.amath_log1p(x) ≈ log1p(x)
            x > 0 && @test INLACompatGPL.amath_pow(x, 1.7) ≈ x^1.7
        end
        @test INLACompatGPL.amath_erf(0.5) ≈ 0.5204998778130465
    end

    @testset "R's fft" begin
        @test r_fft([1.0, 2.0, 3.0, 4.0]) ≈ [10, -2 + 2im, -2, -2 - 2im]
        @test r_fft([5.0]) == [5.0 + 0im]
        z = complex.(randn(97), randn(97))
        @test r_fft(r_fft(z); inverse = true) ./ 97 ≈ z
        Z = complex.(randn(6, 10), randn(6, 10))
        F = r_fft(Z)
        @test F ≈ [sum(Z[j + 1, k + 1] * cispi(-2 * (j * u / 6 + k * v / 10)) for j in 0:5, k in 0:9)
                   for u in 0:5, v in 0:9]
        @test r_fft(F; inverse = true) ./ 60 ≈ Z
    end

    if get(ENV, "INLACOMPATGPL_PARITY", "") == "1"
        @testset "parity with R-INLA's libraries and R" begin
            # jll/ beside the package (INLACompatGPL.jl's layout) or beside
            # its directory (the core's gpl/)
            script = first(filter(isfile, [joinpath(@__DIR__, "..", "jll", "verify_parity.jl"),
                                           joinpath(@__DIR__, "..", "..", "jll", "verify_parity.jl")]))
            lib = INLACompatGPL.library_info().path
            # The script needs only the standard library: run it with Julia's
            # default load path, not the test sandbox's.
            env = filter(kv -> !(first(kv) in ("JULIA_LOAD_PATH", "JULIA_PROJECT")), ENV)
            cmd = setenv(`$(Base.julia_cmd()) --startup-file=no $script $lib`, env)
            out = IOBuffer()
            ok = success(pipeline(ignorestatus(cmd); stdout = out, stderr = out))
            report = filter(l -> startswith(l, "| ") || occursin("ERROR", l), split(String(take!(out)), '\n'))
            ok || foreach(println, report)
            @test ok
        end
    end

    include("test_aqua.jl")
    include("test_jet.jl")
end
