# GSL 2.8, the version R-INLA bundles, from GSL_jll, called as R-INLA calls
# it: with GSL's error handler off (inla.c calls gsl_set_error_handler_off),
# so that a function reporting an error (an underflow, a domain error)
# returns its value instead of aborting or throwing. The handler is global to
# the process; it is turned off around each call and restored after, so that
# other users of GSL (GSL.jl) keep theirs. These are the functions the core's
# INLAGSLExt takes from GSL.jl today.

"""
    INLACompatGPL.GSL

The functions of GSL 2.8 (GSL_jll) that R-INLA calls (and its R code, through
R's package gsl: `sf_legendre_Pl`), with GSL's names without the `gsl_`
prefix and its C arguments (`k`, `n` unsigned), returning what R-INLA's GSL
returns, also where GSL reports an error.
"""
module GSL

using GSL_jll: libgsl

const HANDLER_LOCK = ReentrantLock()

# f() with GSL's error handler off (R-INLA's setting), then the handler restored.
function handler_off(f)
    lock(HANDLER_LOCK) do
        previous = ccall((:gsl_set_error_handler_off, libgsl), Ptr{Cvoid}, ())
        try
            return f()
        finally
            ccall((:gsl_set_error_handler, libgsl), Ptr{Cvoid}, (Ptr{Cvoid},), previous)
        end
    end
end

"""
    GSL.version()

The version of the GSL library loaded (`gsl_version`).
"""
version() = unsafe_string(unsafe_load(cglobal((:gsl_version, libgsl), Cstring)))

const U = Cuint
# (name, argument types)
const FUNCTIONS = [
    (:sf_bessel_lnKnu, (Float64, Float64)),
    (:sf_lngamma, (Float64,)),
    (:sf_lnfact, (U,)),
    (:sf_lambert_W0, (Float64,)),
    (:sf_psi, (Float64,)),
    (:sf_psi_1, (Float64,)),
    (:sf_legendre_Pl, (Cint, Float64)),
    (:cdf_ugaussian_Pinv, (Float64,)),
    (:cdf_ugaussian_P, (Float64,)),
    (:cdf_gamma_P, (Float64, Float64, Float64)),
    (:cdf_gamma_Q, (Float64, Float64, Float64)),
    (:cdf_gamma_Qinv, (Float64, Float64, Float64)),
    (:cdf_poisson_P, (U, Float64)),
    (:cdf_poisson_Q, (U, Float64)),
    (:cdf_binomial_P, (U, Float64, U)),
    (:cdf_negative_binomial_P, (U, Float64, Float64)),
    (:cdf_negative_binomial_Q, (U, Float64, Float64)),
    (:cdf_tdist_P, (Float64, Float64)),
    (:cdf_tdist_Q, (Float64, Float64)),
    (:ran_poisson_pdf, (U, Float64)),
    (:ran_negative_binomial_pdf, (U, Float64, Float64)),
    (:ran_beta_pdf, (Float64, Float64, Float64)),
    (:ran_ugaussian_pdf, (Float64,)),
]

for (name, types) in FUNCTIONS
    c = QuoteNode(Symbol(:gsl_, name))
    args = [Symbol(:x, i) for i in eachindex(types)]
    @eval $name($(args...)) = handler_off(() -> ccall(($c, libgsl), Float64, ($(types...),), $(args...)))
end

"""
    GSL.ran_dirichlet_lnpdf(α, θ)

The log density at `θ` of the Dirichlet distribution with parameters `α`
(`gsl_ran_dirichlet_lnpdf`).
"""
function ran_dirichlet_lnpdf(α::AbstractVector{<:Real}, θ::AbstractVector{<:Real})
    length(α) == length(θ) || throw(DimensionMismatch("α and θ differ in length"))
    a, t = Vector{Float64}(α), Vector{Float64}(θ)
    return handler_off(() -> ccall((:gsl_ran_dirichlet_lnpdf, libgsl), Float64, (Csize_t, Ptr{Float64}, Ptr{Float64}),
                                   length(a), a, t))
end

end # module GSL

init_gsl() = nothing
