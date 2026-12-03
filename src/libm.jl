# The platform's C maths library, which R calls for exp, log, `^` and the
# other elementary functions: Apple's libm (in libSystem) on macOS, glibc's
# libm.so.6 on Linux, the C library Julia ships elsewhere. The core binds the
# same functions for its own INLACompat code (src/numerics/system_libm.jl);
# the companion's ports call them directly, as R does.

const SYSTEM_LIBM = Sys.isapple() ? "/usr/lib/libSystem.B.dylib" : Sys.islinux() ? "libm.so.6" : Base.libm_name

for f in (:exp, :log, :expm1, :log1p, :sin, :cos, :tan, :asin, :acos, :atan)
    @eval $(Symbol(:libm_, f))(x::Float64) = ccall(($(QuoteNode(f)), SYSTEM_LIBM), Float64, (Float64,), x)
end
libm_pow(x::Float64, y::Float64) = ccall((:pow, SYSTEM_LIBM), Float64, (Float64, Float64), x, y)

# sin and cos of one argument together, as compilers pair them: Apple's
# __sincos_stret (which differs from sin and cos in the last bit for about
# 0.1% of arguments), glibc's sincos.
@static if Sys.isapple()
    libm_sincos(x::Float64) = ccall((:__sincos_stret, SYSTEM_LIBM), NTuple{2, Float64}, (Float64,), x)
else
    function libm_sincos(x::Float64)
        s, c = Ref{Float64}(0.0), Ref{Float64}(0.0)
        ccall((:sincos, SYSTEM_LIBM), Cvoid, (Float64, Ref{Float64}, Ref{Float64}), x, s, c)
        return (s[], c[])
    end
end
