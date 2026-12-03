# The Arm Optimized Routines inside libinlacompatgpl, which its nmath calls
# where R-INLA's Rmath calls Arm's libamath: exported again by the library as
# inlagpl_amath_<name>, for cross-checks (the core keeps its own MIT ports of
# these routines, src/numerics/amath.jl).

const AMATH_NAMES = (:exp, :log, :log1p, :expm1, :erf, :atan, :log10, :log2, :sinh)
const AMATH_SYMBOLS = (map(n -> Symbol(:inlagpl_amath_, n), AMATH_NAMES)..., :inlagpl_amath_pow)

for name in AMATH_NAMES
    f = Symbol(:amath_, name)
    c = QuoteNode(Symbol(:inlagpl_amath_, name))
    @eval begin
        @doc """
            $($(string(f)))(x)

        `$($(string(name)))(x)` as libinlacompatgpl's Arm Optimized Routines
        compute it (Arm's libamath, bit for bit, in the macOS arm64 build).
        """
        $f(x::Real) = ccall(sym($c), Float64, (Float64,), x)
    end
end

"""
    amath_pow(x, y)

`x^y` as libinlacompatgpl's Arm Optimized Routines compute it (Arm's
libamath, bit for bit, in the macOS arm64 build).
"""
amath_pow(x::Real, y::Real) = ccall(sym(:inlagpl_amath_pow), Float64, (Float64, Float64), x, y)
