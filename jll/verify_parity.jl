# Checks the macOS arm64 build of libinlacompatgpl (build_local.sh) against
# the references it reproduces, where they exist on this machine:
#
#   * Arm's libamath (ArmPL 26.07, as bundled with R-INLA 26.11.21): the
#     library's routines, inlagpl_amath_<name>, bit for bit;
#   * R-INLA's Rmath: R 4.5.3's nmath compiled as R-INLA's CI compiles it and
#     linked against libamath (test/reference/build_inla/build.sh rnmath, whose
#     87 functions are the official binary's instruction for instruction):
#     the library's nmath, bit for bit;
#   * R's fft() (Rscript): the library's fft_factor and fft_work, driven as
#     R's stats package drives them, bit for bit.
#
#   julia verify_parity.jl <libinlacompatgpl.dylib>
#
# Environment: LIBAMATH, RMATH_REFERENCE, RSCRIPT (paths; empty to skip),
# VERIFY_SCRATCH (a directory for R's files, [jll/scratch]); the first
# two default to the reference R-INLA build (test/reference/build_inla/build.sh)
# in INLA_BUILD_ROOT, else in INLA_REFERENCE_DIR/build-inla.
using Libdl, Random

const LIB = abspath(ARGS[1])
const BUILD_INLA = get(() -> joinpath(get(ENV, "INLA_REFERENCE_DIR", ""), "build-inla"), ENV, "INLA_BUILD_ROOT")
const LIBAMATH = get(ENV, "LIBAMATH", joinpath(BUILD_INLA, "deps", "linklibs", "libamath.dylib"))
const RMATH_REFERENCE = get(ENV, "RMATH_REFERENCE", joinpath(BUILD_INLA, "rnmath", "R-4.5.3", "julia", "lib", "libRmath-julia.dylib"))
const RSCRIPT = get(ENV, "RSCRIPT", something(Sys.which("Rscript"), ""))

# Report lines start with "| ": the libraries' own warnings (nmath prints
# them to stdout) are left out by `grep '^| '`.
report(x...) = (println("| ", x...); flush(stdout))

const lib = dlopen(LIB)
report("library: ", LIB)
report(unsafe_string(ccall(dlsym(lib, :inlagpl_build_info), Cstring, ())))
failures = 0
rng = Xoshiro(20261129)
N = 100_000

signed_wide() = (rand(rng) < 0.5 ? -1 : 1) * exp(100 * rand(rng) - 50)
pos() = exp(4 * randn(rng))
prob() = rand(rng) < 0.2 ? exp(-30 * rand(rng)) : rand(rng)
flag() = Cint(rand(rng, 0:1))
ncp() = exp(3 * randn(rng))
count_arg() = Float64(rand(rng, 0:200))
const SPECIALS = [0.0, -0.0, 1.0, -1.0, 0.5, 2.0, Inf, -Inf, NaN, floatmin(), nextfloat(0.0), 1e-300, 1e300, 709.78, -745.1]

callf(p, ::Type{T}, a) where {T} = _call(p, T, a...)
@generated function _call(p::Ptr{Cvoid}, ::Type{T}, a...) where {T}
    types = T.parameters
    return :(ccall(p, Float64, ($(types...),), $([:(a[$i]) for i in 1:length(types)]...)))
end

function compare(title, href, rows)
    global failures
    report(title)
    report(rpad("function", 12), lpad("calls", 9), lpad("differ", 9))
    for (refname, ourname, types, gen) in rows
        pr, po = dlsym(href, refname), dlsym(lib, ourname)
        T = Tuple{types...}
        n = d = 0
        for _ in 1:N
            a = gen()
            n += 1
            d += !(callf(pr, T, a) === callf(po, T, a))
        end
        if length(types) == 1
            for x in SPECIALS
                n += 1
                d += !(callf(pr, T, (x,)) === callf(po, T, (x,)))
            end
        end
        failures += d
        report(rpad(string(refname), 12), lpad(n, 9), lpad(d, 9))
    end
end

if isfile(LIBAMATH)
    ha = dlopen(LIBAMATH)
    D1 = (Float64,)
    compare("Arm Optimized Routines against libamath ($LIBAMATH)", ha, [
        (:exp, :inlagpl_amath_exp, D1, () -> (rand(rng) < 0.7 ? 1400 * rand(rng) - 745 : 40 * randn(rng),)),
        (:log, :inlagpl_amath_log, D1, () -> (abs(signed_wide()),)),
        (:pow, :inlagpl_amath_pow, (Float64, Float64),
         () -> rand(rng) < 0.8 ? (abs(signed_wide()), 20 * randn(rng)) : (-abs(signed_wide()), Float64(rand(rng, -30:30)))),
        (:log1p, :inlagpl_amath_log1p, D1, () -> (rand(rng) < 0.5 ? abs(signed_wide()) : 2 * rand(rng) - 1,)),
        (:expm1, :inlagpl_amath_expm1, D1, () -> (rand(rng) < 0.7 ? 80 * rand(rng) - 40 : 1500 * rand(rng) - 750,)),
        (:erf, :inlagpl_amath_erf, D1, () -> (8 * randn(rng),)),
        (:atan, :inlagpl_amath_atan, D1, () -> (signed_wide(),)),
        (:log10, :inlagpl_amath_log10, D1, () -> (abs(signed_wide()),)),
        (:log2, :inlagpl_amath_log2, D1, () -> (abs(signed_wide()),)),
        (:sinh, :inlagpl_amath_sinh, D1, () -> (rand(rng) < 0.7 ? 20 * randn(rng) : 1500 * rand(rng) - 750,)),
    ])
else
    report("no libamath at $LIBAMATH: skipped")
end

if isfile(RMATH_REFERENCE)
    hr = dlopen(RMATH_REFERENCE)
    F, I = Float64, Cint
    same(name, types, gen) = (name, name, types, gen)
    compare("nmath against R-INLA's Rmath ($RMATH_REFERENCE)", hr, [
        same(:dnorm4, (F, F, F, I), () -> (5randn(rng), randn(rng), pos(), flag())),
        same(:pnorm5, (F, F, F, I, I), () -> (5randn(rng), randn(rng), pos(), flag(), flag())),
        same(:qnorm5, (F, F, F, I, I), () -> (prob(), randn(rng), pos(), flag(), Cint(0))),
        same(:dt, (F, F, I), () -> (10randn(rng), pos(), flag())),
        same(:pt, (F, F, I, I), () -> (10randn(rng), pos(), flag(), flag())),
        same(:qt, (F, F, I, I), () -> (prob(), pos(), flag(), Cint(0))),
        same(:dbeta, (F, F, F, I), () -> (rand(rng), pos(), pos(), flag())),
        same(:pbeta, (F, F, F, I, I), () -> (rand(rng), pos(), pos(), flag(), flag())),
        same(:qbeta, (F, F, F, I, I), () -> (prob(), pos(), pos(), flag(), Cint(0))),
        same(:dgamma, (F, F, F, I), () -> (pos(), pos(), pos(), flag())),
        same(:pgamma, (F, F, F, I, I), () -> (pos(), pos(), pos(), flag(), flag())),
        same(:qgamma, (F, F, F, I, I), () -> (prob(), pos(), pos(), flag(), Cint(0))),
        same(:gammafn, (F,), () -> (20randn(rng),)),
        same(:lgammafn, (F,), () -> (pos(),)),
        same(:digamma, (F,), () -> (pos(),)),
        same(:trigamma, (F,), () -> (pos(),)),
        same(:beta, (F, F), () -> (pos(), pos())),
        same(:lbeta, (F, F), () -> (pos(), pos())),
        same(:bessel_i, (F, F, F), () -> (pos(), 10rand(rng), Float64(rand(rng, 1:2)))),
        same(:bessel_k, (F, F, F), () -> (pos(), 10rand(rng), Float64(rand(rng, 1:2)))),
        same(:bessel_j, (F, F), () -> (pos(), 10rand(rng))),
        same(:bessel_y, (F, F), () -> (pos(), 10rand(rng))),
        same(:dnchisq, (F, F, F, I), () -> (pos(), pos(), ncp(), flag())),
        same(:pnchisq, (F, F, F, I, I), () -> (pos(), pos(), ncp(), flag(), flag())),
        same(:qnchisq, (F, F, F, I, I), () -> (prob(), pos(), ncp(), flag(), Cint(0))),
        same(:dbinom, (F, F, F, I), () -> (count_arg(), Float64(rand(rng, 1:300)), rand(rng), flag())),
        same(:pbinom, (F, F, F, I, I), () -> (count_arg(), Float64(rand(rng, 1:300)), rand(rng), flag(), flag())),
        same(:qbinom, (F, F, F, I, I), () -> (prob(), Float64(rand(rng, 1:300)), rand(rng), flag(), Cint(0))),
        same(:dpois, (F, F, I), () -> (count_arg(), 50pos(), flag())),
        same(:ppois, (F, F, I, I), () -> (count_arg(), 50pos(), flag(), flag())),
        same(:dnbinom, (F, F, F, I), () -> (count_arg(), pos(), rand(rng), flag())),
        same(:pnbinom, (F, F, F, I, I), () -> (count_arg(), pos(), rand(rng), flag(), flag())),
        same(:dlnorm, (F, F, F, I), () -> (pos(), randn(rng), pos(), flag())),
        same(:qlnorm, (F, F, F, I, I), () -> (prob(), randn(rng), pos(), flag(), Cint(0))),
        same(:dweibull, (F, F, F, I), () -> (pos(), pos(), pos(), flag())),
        same(:qweibull, (F, F, F, I, I), () -> (prob(), pos(), pos(), flag(), Cint(0))),
        same(:plogis, (F, F, F, I, I), () -> (10randn(rng), randn(rng), pos(), flag(), flag())),
        same(:qexp, (F, F, I, I), () -> (prob(), pos(), flag(), Cint(0))),
        same(:pcauchy, (F, F, F, I, I), () -> (10randn(rng), randn(rng), pos(), flag(), flag())),
        same(:pf, (F, F, F, I, I), () -> (pos(), pos(), pos(), flag(), flag())),
        same(:qchisq, (F, F, I, I), () -> (prob(), pos(), flag(), Cint(0))),
        same(:lchoose, (F, F), () -> (Float64(rand(rng, 0:1000)), Float64(rand(rng, 0:500)))),
        same(:log1pmx, (F,), () -> (2rand(rng) - 0.9,)),
        same(:lgamma1p, (F,), () -> (2rand(rng) - 0.5,)),
        same(:R_pow, (F, F), () -> (abs(signed_wide()), 10randn(rng))),
    ])
else
    report("no R-INLA Rmath at $RMATH_REFERENCE: skipped")
end

# R's fft(z) for a vector or a matrix (stats/src/fourier.c's driver of
# fft_factor and fft_work), with this library's routines. As in R, the real
# and imaginary parts are interleaved (isn = ∓2) and z of length ≤ 1 is
# returned as it is.
function lib_fft(z::AbstractArray{ComplexF64}; inverse::Bool = false)
    w = collect(reinterpret(Float64, vec(collect(z))))
    length(z) > 1 || return copy(z)
    isn = inverse ? 2 : -2
    factor(n) = (mf = Ref{Cint}(0); mp = Ref{Cint}(0);
                 ccall(dlsym(lib, :fft_factor), Cvoid, (Cint, Ref{Cint}, Ref{Cint}), n, mf, mp); (mf[], mp[]))
    GC.@preserve w begin
        re, im = pointer(w), pointer(w) + sizeof(Float64)
        work(nseg, n, nspn, scratch, iscratch) =
            ccall(dlsym(lib, :fft_work), Cint, (Ptr{Float64}, Ptr{Float64}, Cint, Cint, Cint, Cint, Ptr{Float64}, Ptr{Cint}),
                  re, im, nseg, n, nspn, isn, scratch, iscratch) == 1 || error("fft_work failed")
        if ndims(z) == 1
            n = length(z)
            maxf, maxp = factor(n)
            work(1, n, 1, zeros(4 * maxf), zeros(Cint, maxp))
        else
            maxmaxf = maxmaxp = 1
            for d in size(z)
                d > 1 || continue
                maxf, maxp = factor(d)
                maxmaxf, maxmaxp = max(maxmaxf, maxf), max(maxmaxp, maxp)
            end
            scratch, iscratch = zeros(4 * maxmaxf), zeros(Cint, maxmaxp)
            nseg, n, nspn = length(z), 1, 1
            for d in size(z)
                d > 1 || continue
                nspn *= n
                n = d
                nseg ÷= n
                factor(n)
                work(nseg, n, nspn, scratch, iscratch)
            end
        end
    end
    return reshape(collect(reinterpret(ComplexF64, w)), size(z))
end

function check_fft(rscript)
    report("fft against R's fft() ($rscript)")
    scratch = get(ENV, "VERIFY_SCRATCH", joinpath(@__DIR__, "scratch"))
    mkpath(scratch)
    dir = mktempdir(scratch)
    cases = Any[(n,) for n in (1, 2, 3, 7, 16, 60, 97, 210, 1000, 1024, 4096)]
    append!(cases, [(m, n) for (m, n) in ((2, 3), (8, 8), (31, 31), (64, 50), (100, 100), (128, 96))])
    differ = 0
    for (k, dims) in enumerate(cases), inverse in (false, true)
        z = complex.(randn(rng, dims...), randn(rng, dims...))
        f = joinpath(dir, "z$k-$inverse.bin")
        write(f, reinterpret(Float64, vec(z)))
        out = f * ".out"
        r = """
            z <- readBin("$f", "double", n = $(2 * length(z)), endian = "little")
            z <- complex(real = z[c(TRUE, FALSE)], imaginary = z[c(FALSE, TRUE)])
            $(length(dims) == 2 ? "dim(z) <- c($(dims[1]), $(dims[2]))" : "")
            y <- as.vector(fft(z, inverse = $(inverse ? "TRUE" : "FALSE")))
            writeBin(as.vector(rbind(Re(y), Im(y))), "$out", endian = "little")
            """
        run(pipeline(`$rscript --vanilla -e $r`; stdout = devnull))
        ref = reinterpret(ComplexF64, read(out))
        ours = vec(lib_fft(z; inverse))
        d = count(i -> !(ref[i] === ours[i]), eachindex(ours))
        differ += d
        d == 0 || report("  dims $dims, inverse = $inverse: $d of $(length(ours)) values differ")
    end
    rm(dir; recursive = true)
    report("  $(2 * length(cases)) transforms, $differ values differ")
    return differ
end

if !isempty(RSCRIPT)
    failures += check_fft(RSCRIPT)
else
    report("no Rscript: fft check skipped")
end

report(failures == 0 ? "parity: all checks bit for bit" : "parity: $failures differences")
exit(failures == 0 ? 0 : 1)
