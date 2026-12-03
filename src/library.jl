# libinlacompatgpl (INLACompatGPL_jll): availability, symbols and the build's
# identity.

"""
    is_available()

Whether `libinlacompatgpl` exists for this platform (INLACompatGPL_jll has an
artifact for it). Until the JLL is published only the local macOS arm64
artifact of jll/build_local.sh exists.
"""
is_available() = INLACompatGPL_jll.is_available()

# The entry points of libinlacompatgpl and of Rmath_jll's libRmath, looked up
# once (__init__) and read-only after.
const SYMBOLS = Dict{Symbol, Ptr{Cvoid}}()
const RSESSION_SYMBOLS = Dict{Symbol, Ptr{Cvoid}}()

function sym(name::Symbol)
    p = get(SYMBOLS, name, C_NULL)
    p == C_NULL && error("INLACompatGPL: no entry point $name in libinlacompatgpl",
                         is_available() ? "" : " (the library is not available for this platform; see jll/README.md)")
    return p
end

rsym(name::Symbol) = RSESSION_SYMBOLS[name]

function load_symbols!()
    empty!(RSESSION_SYMBOLS)
    for name in RMATH_SYMBOLS
        RSESSION_SYMBOLS[name] = Libdl.dlsym(Rmath_jll.libRmath_handle, name)
    end
    empty!(SYMBOLS)
    is_available() || return
    handle = INLACompatGPL_jll.libinlacompatgpl_handle
    for name in Iterators.flatten((RMATH_SYMBOLS, AMATH_SYMBOLS,
                                   (:fft_factor, :fft_work, :inlagpl_build_info, :inlagpl_abi_version)))
        SYMBOLS[name] = Libdl.dlsym(handle, name)
    end
    return
end

"""
    library_info()

What `libinlacompatgpl` is and how it was built: R's version, the Arm
Optimized Routines' version, the compilers and flags (`inlagpl_build_info`),
its interface version and the path of the library loaded.
"""
function library_info()
    build = unsafe_string(ccall(sym(:inlagpl_build_info), Cstring, ()))
    abi = Int(ccall(sym(:inlagpl_abi_version), Cint, ()))
    return (path = INLACompatGPL_jll.libinlacompatgpl_path, abi = abi, build = build)
end

const ABI_VERSION = 1

function __init__()
    load_symbols!()
    if is_available()
        abi = ccall(sym(:inlagpl_abi_version), Cint, ())
        abi == ABI_VERSION || @warn "INLACompatGPL expects libinlacompatgpl's interface version $ABI_VERSION, found $abi"
    end
    init_gsl()
    return nothing
end
