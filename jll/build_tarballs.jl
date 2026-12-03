# BinaryBuilder recipe for INLACompatGPL_jll: libinlacompatgpl, R's standalone
# nmath (R 4.5.3, the Rmath of R-INLA 26.11.21's inla program), R's Fourier
# transform (stats/src/fft.c) and the Arm Optimized Routines that R-INLA's
# macOS arm64 build takes from Arm's libamath. See README.md and
# bundled/Makefile.
#
#   julia --project=<env with BinaryBuilder> build_tarballs.jl --verbose --deploy=local aarch64-apple-darwin
#
# Built this way (BinaryBuilder's compilers: clang on macOS, GCC on Linux) the
# library is correct on every platform but is not bit for bit R-INLA's: its
# compilers contract a*b + c into fused multiply-adds elsewhere than GCC
# 16.2.0 does. build_local.sh builds the macOS arm64 library with R-INLA's
# compiler for that. GSL is not part of this library: the companion package
# takes it from GSL_jll.
#
# Do not publish from here (no --deploy=<repo>, no Yggdrasil PR): see
# README.md, "Publishing".

using BinaryBuilder, Pkg

name = "INLACompatGPL"
version = v"0.1.0"

sources = [
    # R 4.5.3 from CRAN (the checksum of test/reference/build_inla/build.sh's rnmath stage)
    ArchiveSource("https://cran.r-project.org/src/base/R-4/R-4.5.3.tar.gz",
                  "aa5c1ed4293c7271ac513d654670356ac0e8a6ad5e42be014365d11150b5b8f2"),
    # Arm Optimized Routines v26.07
    GitSource("https://github.com/ARM-software/optimized-routines.git",
              "4be260a5117480382690c6d8c300bc784e927d76"),
    DirectorySource("./bundled"; target = "bundled"),
]

script = raw"""
cd ${WORKSPACE}/srcdir
case "${target}" in
    *-apple-darwin*) TARGET_OS=darwin ;;
    *-w64-mingw32) TARGET_OS=windows ;;
    *-freebsd*) TARGET_OS=freebsd ;;
    *) TARGET_OS=linux ;;
esac
# R 4.5's sources are C11 (and older GCCs default to C89).
make -C bundled -j${nproc} \
    RSRC=${WORKSPACE}/srcdir/R-4.5.3 \
    AOR=${WORKSPACE}/srcdir/optimized-routines \
    OBJ=${WORKSPACE}/srcdir/build \
    TARGET_OS=${TARGET_OS} prefix=${prefix} libdir=${libdir} dlext=${dlext} \
    CFLAGS_NMATH="-O2 -std=gnu11" CFLAGS_FFT="-O2 -std=gnu11" \
    CC=cc install
install_license R-4.5.3/COPYING R-4.5.3/doc/COPYRIGHTS optimized-routines/LICENSE
"""

# The platforms the library is meant for; the parity target is
# aarch64-apple-darwin (built bit for bit by build_local.sh).
platforms = [
    Platform("aarch64", "macos"),
    Platform("x86_64", "macos"),
    Platform("x86_64", "linux"; libc = "glibc"),
    Platform("aarch64", "linux"; libc = "glibc"),
    Platform("x86_64", "windows"),
]

products = [
    LibraryProduct("libinlacompatgpl", :libinlacompatgpl),
]

dependencies = Dependency[]

build_tarballs(ARGS, name, version, sources, script, platforms, products, dependencies; julia_compat = "1.10")
