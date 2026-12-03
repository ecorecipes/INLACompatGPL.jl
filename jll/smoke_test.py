"""Smoke test of a libinlacompatgpl build on any platform with Python 3.

    python3 smoke_test.py <path to libinlacompatgpl.{so,dylib,dll}>

Prints one line per call: the call and its value as a hexadecimal float, so
that builds can be compared bit for bit (diff the outputs). README.md runs it
on the BinaryBuilder builds for Linux in Docker containers.
"""
import ctypes
import sys

lib = ctypes.CDLL(sys.argv[1])
D, I = ctypes.c_double, ctypes.c_int

lib.inlagpl_build_info.restype = ctypes.c_char_p
print("build:", lib.inlagpl_build_info().decode())
lib.inlagpl_abi_version.restype = I
print("abi:", lib.inlagpl_abi_version())

CALLS = [
    ("dnorm4", (D, D, D, I), [(0.3, 0.0, 1.0, 0), (-7.5, 1.0, 2.0, 1)]),
    ("pnorm5", (D, D, D, I, I), [(1.96, 0.0, 1.0, 1, 0), (-38.5, 0.0, 1.0, 1, 1), (12.0, 0.0, 1.0, 0, 1)]),
    ("qnorm5", (D, D, D, I, I), [(0.975, 0.0, 1.0, 1, 0), (-1e5, 0.0, 1.0, 1, 1)]),
    ("dgamma", (D, D, D, I), [(2.5, 3.2, 0.7, 1), (1e-3, 0.4, 2.0, 0)]),
    ("pgamma", (D, D, D, I, I), [(2.5, 3.2, 0.7, 1, 0), (150.0, 100.0, 1.0, 0, 1)]),
    ("qgamma", (D, D, D, I, I), [(0.3, 2.2, 1.5, 1, 0), (1e-12, 0.1, 1.0, 1, 0)]),
    ("pbeta", (D, D, D, I, I), [(0.3, 2.5, 7.25, 1, 0), (0.999, 0.5, 300.0, 0, 1)]),
    ("qbeta", (D, D, D, I, I), [(0.05, 2.5, 7.25, 1, 0)]),
    ("pt", (D, D, I, I), [(2.1, 4.5, 1, 0), (-40.0, 1.5, 1, 1)]),
    ("dpois", (D, D, I), [(7.0, 3.3, 1), (1000.0, 950.5, 0)]),
    ("dnbinom", (D, D, D, I), [(4.0, 2.5, 0.3, 1)]),
    ("dbinom", (D, D, D, I), [(17.0, 40.0, 0.35, 1)]),
    ("lgammafn", (D,), [(0.5,), (171.3,), (1e-8,)]),
    ("digamma", (D,), [(3.7,)]),
    ("bessel_k", (D, D, D), [(2.5, 1.5, 1.0), (0.01, 0.3, 2.0)]),
    ("inlagpl_amath_exp", (D,), [(0.693,), (-700.25,)]),
    ("inlagpl_amath_log", (D,), [(3.0,), (1e-300,)]),
    ("inlagpl_amath_pow", (D, D), [(1.5, 2.7), (0.999, 1e5)]),
    ("inlagpl_amath_log1p", (D,), [(1e-7,), (2.5,)]),
    ("inlagpl_amath_expm1", (D,), [(1e-7,), (-2.5,)]),
    ("inlagpl_amath_erf", (D,), [(0.4,), (2.2,)]),
    ("inlagpl_amath_atan", (D,), [(0.7,)]),
    ("inlagpl_amath_log10", (D,), [(7.0,)]),
    ("inlagpl_amath_log2", (D,), [(7.0,)]),
    ("inlagpl_amath_sinh", (D,), [(0.3,), (5.0,)]),
]

for name, types, argsets in CALLS:
    f = getattr(lib, name)
    f.restype, f.argtypes = D, list(types)
    for args in argsets:
        print(f"{name}{args} = {f(*args).hex()}")

# R's fft(): one complex transform of length 12, as stats::fft drives it
# (interleaved real and imaginary parts, hence the stride |isn| = 2).
n = 12
maxf, maxp = I(), I()
lib.fft_factor.argtypes = [I, ctypes.POINTER(I), ctypes.POINTER(I)]
lib.fft_factor(n, ctypes.byref(maxf), ctypes.byref(maxp))
z = (D * (2 * n))()
for k in range(n):
    z[2 * k], z[2 * k + 1] = 1.0 / (k + 1), 0.25 * k
work = (D * (4 * maxf.value))()
iwork = (I * maxp.value)()
lib.fft_work.restype = I
lib.fft_work.argtypes = [ctypes.c_void_p, ctypes.c_void_p, I, I, I, I, ctypes.POINTER(D), ctypes.POINTER(I)]
base = ctypes.addressof(z)
assert lib.fft_work(base, base + 8, 1, n, 1, -2, work, iwork) == 1
for k in range(n):
    print(f"fft[{k}] = {z[2 * k].hex()} {z[2 * k + 1].hex()}")
