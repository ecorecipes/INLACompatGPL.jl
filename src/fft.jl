# R's fft(): stats/src/fft.c (Singleton's mixed-radix transform, in
# libinlacompatgpl) driven as R's stats/src/fourier.c drives it. R-INLA's R
# code takes it for rw2diid's φ table (inla.pc.rw2diid.phi). fft_factor and
# fft_work share static state, so calls are serialised.

const FFT_LOCK = ReentrantLock()

"""
    r_fft(z; inverse = false)

R's `fft(z, inverse)` for a vector or an array of complex numbers (real
numbers are converted): the unnormalised discrete Fourier transform, along
each dimension of length > 1 in turn for an array, as R computes it (bit for
bit on macOS arm64, jll/verify_parity.jl).
"""
function r_fft(z::AbstractArray{<:Number}; inverse::Bool = false)
    zc = collect(ComplexF64, z)
    length(zc) > 1 || return zc
    isn = Cint(inverse ? 2 : -2)
    lock(FFT_LOCK) do
        GC.@preserve zc begin
            # real and imaginary parts interleaved, as in R's Rcomplex: stride 2 (|isn|)
            re = Ptr{Float64}(pointer(zc))
            im = re + sizeof(Float64)
            if ndims(zc) == 1
                n = length(zc)
                maxf, maxp = fft_factor(n)
                fft_work!(re, im, 1, n, 1, isn, zeros(4 * maxf), zeros(Cint, maxp))
            else
                maxmaxf = maxmaxp = 1
                for d in size(zc)
                    d > 1 || continue
                    maxf, maxp = fft_factor(d)
                    maxmaxf, maxmaxp = max(maxmaxf, maxf), max(maxmaxp, maxp)
                end
                work, iwork = zeros(4 * maxmaxf), zeros(Cint, maxmaxp)
                nseg, n, nspn = length(zc), 1, 1
                for d in size(zc)
                    d > 1 || continue
                    nspn *= n
                    n = d
                    nseg ÷= n
                    fft_factor(n)
                    fft_work!(re, im, nseg, n, nspn, isn, work, iwork)
                end
            end
        end
    end
    return zc
end

function fft_factor(n::Integer)
    maxf, maxp = Ref{Cint}(0), Ref{Cint}(0)
    ccall(sym(:fft_factor), Cvoid, (Cint, Ref{Cint}, Ref{Cint}), n, maxf, maxp)
    maxf[] == 0 && error("fft factorization error")
    return Int(maxf[]), Int(maxp[])
end

function fft_work!(re::Ptr{Float64}, im::Ptr{Float64}, nseg, n, nspn, isn, work::Vector{Float64}, iwork::Vector{Cint})
    ok = ccall(sym(:fft_work), Cint, (Ptr{Float64}, Ptr{Float64}, Cint, Cint, Cint, Cint, Ptr{Float64}, Ptr{Cint}),
               re, im, nseg, n, nspn, isn, work, iwork)
    ok == 1 || error("fft_work failed")
    return nothing
end
