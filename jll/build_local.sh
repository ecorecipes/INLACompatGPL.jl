#!/usr/bin/env bash
## The macOS arm64 build of libinlacompatgpl with R-INLA's own compiler, which
## BinaryBuilder cannot provide: R 4.5.3's nmath and the Arm Optimized
## Routines compiled by GCC 16.2.0 as R-INLA 26.11.21's CI compiles nmath
## (`-O2 -DMATHLIB_STANDALONE`, ci/deps-macos.sh), the routines with their
## own flags, and fft.c by clang as R compiles its stats package. The library
## is then bit for bit the official binary's Rmath and libamath
## (verify_parity.jl), and is packaged as the artifact of INLACompatGPL_jll:
## a local tarball that $JLL_DIR/Artifacts.toml points at.
##
##   jll/build_local.sh [stage ...]      (default: fetch build package bind verify)
##
## Stages:
##   fetch    R-4.5.3.tar.gz from CRAN and Arm Optimized Routines v26.07 from
##            GitHub into $DL, checked against pinned SHA-256 sums
##   build    bundled/Makefile with the compilers below, in $BUILD_ROOT/build
##   package  $PRODUCTS/INLACompatGPL.v0.1.0.aarch64-apple-darwin.tar.gz
##   bind     $JLL_DIR/Artifacts.toml: the tarball's tree hash and
##            SHA-256 with a file:// URL; installs it in the Julia depot
##   verify   verify_parity.jl: the library against libamath, R-INLA's Rmath
##            and R's fft, where those references exist on this machine
##
## Environment (defaults in brackets):
##   INLA_REFERENCE_DIR  the directory of the reference builds, for the
##                defaults below that use it
##   BUILD_ROOT   [$INLA_REFERENCE_DIR/build-gpl]
##   GCC_BIN_DIR  directory of gcc-16 = GCC 16.2.0, R-INLA's compiler
##                [$INLA_REFERENCE_DIR/build-inla/toolchain/gcc/16.2.0/bin,
##                 which test/reference/build_inla/build.sh toolchain unpacks from Homebrew's bottle]
##   CLANG        [clang] (Xcode's, for fft.c)
##   DL           [$BUILD_ROOT/downloads]
##   PRODUCTS     [$BUILD_ROOT/products]
##   JULIA        [julia]
##   JLL_DIR      the package INLACompatGPL_jll [../INLACompatGPL_jll beside this
##                directory (the core's gpl/), else ../../INLACompatGPL_jll.jl
##                (a checkout of its repository beside INLACompatGPL.jl's)]
##
## Nothing is installed outside $BUILD_ROOT, $PRODUCTS and the Julia depot's
## artifacts directory; nothing is uploaded.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
REF_DIR() { printf '%s' "${INLA_REFERENCE_DIR:?set INLA_REFERENCE_DIR to the directory of the reference builds}"; }
BUILD_ROOT=${BUILD_ROOT:-$(REF_DIR)/build-gpl}
GCC_BIN_DIR=${GCC_BIN_DIR:-$(REF_DIR)/build-inla/toolchain/gcc/16.2.0/bin}
CLANG=${CLANG:-clang}
DL=${DL:-$BUILD_ROOT/downloads}
PRODUCTS=${PRODUCTS:-$BUILD_ROOT/products}
JULIA=${JULIA:-julia}
if [ -z "${JLL_DIR:-}" ]; then
    JLL_DIR=$HERE/../INLACompatGPL_jll
    [ -d "$JLL_DIR" ] || JLL_DIR=$HERE/../../INLACompatGPL_jll.jl
fi

NAME=INLACompatGPL
VERSION=0.1.0
TRIPLET=aarch64-apple-darwin
TARBALL=$PRODUCTS/$NAME.v$VERSION.$TRIPLET.tar.gz
R_VERSION=4.5.3
R_SHA256=aa5c1ed4293c7271ac513d654670356ac0e8a6ad5e42be014365d11150b5b8f2
AOR_VERSION=26.07
AOR_SHA256=0db974d39531e1e922cd1b31da2c3118881c4ce86b3323daf2c13830ef2b229c
SRC=$BUILD_ROOT/src
OBJ=$BUILD_ROOT/build
STAGE=$BUILD_ROOT/stage

## As test/reference/build_inla/build.sh: nothing from the calling environment
## reaches the compilers, whose temporary files stay under $BUILD_ROOT. The
## deployment target is the one GCC defaulted to on R-INLA's macOS 26 runner.
unset CPPFLAGS CFLAGS LDFLAGS LIBS CPATH C_INCLUDE_PATH LIBRARY_PATH GCC_EXEC_PREFIX COMPILER_PATH SDKROOT MAKEFLAGS
export TMPDIR=$BUILD_ROOT/tmp
export MACOSX_DEPLOYMENT_TARGET=26.0
mkdir -p "$DL" "$TMPDIR" "$PRODUCTS"

log() { printf '== %s\n' "$*"; }
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

[ "$(uname -s)-$(uname -m)" = Darwin-arm64 ] || die "this build is for macOS arm64; elsewhere use build_tarballs.jl"

fetch() {   # fetch <file> <sha256> <url>
    local f=$DL/$1
    if [ ! -f "$f" ] || [ "$(shasum -a 256 "$f" | cut -d' ' -f1)" != "$2" ]; then
        log "downloading $1"
        curl -fL --retry 5 --retry-delay 10 -s -o "$f.part" "$3"
        mv "$f.part" "$f"
    fi
    [ "$(shasum -a 256 "$f" | cut -d' ' -f1)" = "$2" ] || die "checksum mismatch: $f"
}

stage_fetch() {
    fetch R-$R_VERSION.tar.gz $R_SHA256 https://cran.r-project.org/src/base/R-4/R-$R_VERSION.tar.gz
    fetch optimized-routines-$AOR_VERSION.tar.gz $AOR_SHA256 \
        https://github.com/ARM-software/optimized-routines/archive/refs/tags/v$AOR_VERSION.tar.gz
    rm -rf "$SRC"
    mkdir -p "$SRC"
    tar -xzf "$DL/R-$R_VERSION.tar.gz" -C "$SRC" R-$R_VERSION/src/nmath R-$R_VERSION/src/include \
        R-$R_VERSION/src/library/stats/src/fft.c R-$R_VERSION/COPYING R-$R_VERSION/doc/COPYRIGHTS
    tar -xzf "$DL/optimized-routines-$AOR_VERSION.tar.gz" -C "$SRC"
    log "fetch: $SRC"
}

stage_build() {
    local gcc=$GCC_BIN_DIR/gcc-16
    [ -x "$gcc" ] || die "no gcc-16 in $GCC_BIN_DIR (run test/reference/build_inla/build.sh toolchain)"
    "$gcc" --version | head -1 | grep -q '16\.2\.0' || die "$gcc is not GCC 16.2.0: $("$gcc" --version | head -1)"
    rm -rf "$OBJ"
    make -C "$HERE/bundled" -j4 \
        RSRC="$SRC/R-$R_VERSION" AOR="$SRC/optimized-routines-$AOR_VERSION" OBJ="$OBJ" \
        TARGET_OS=darwin R_VERSION=$R_VERSION AOR_VERSION=v$AOR_VERSION \
        CC="$gcc" CFLAGS=-O2 \
        CC_NMATH="$gcc" CFLAGS_NMATH=-O2 \
        CC_AOR="$gcc" CFLAGS_AOR="-O2 -std=c99 -frounding-math -fexcess-precision=standard -ffp-contract=fast -fno-math-errno" \
        CC_FFT="$CLANG" CFLAGS_FFT="-O2 -falign-functions=64" \
        > "$BUILD_ROOT/build.log" 2>&1 || { tail -20 "$BUILD_ROOT/build.log"; die "build failed"; }
    local lib=$OBJ/libinlacompatgpl.dylib
    ## Only libSystem: no GCC runtime library, so the artifact is relocatable.
    [ "$(otool -L "$lib" | tail -n +3 | awk '{print $1}')" = /usr/lib/libSystem.B.dylib ] \
        || { otool -L "$lib"; die "unexpected load commands"; }
    ## nmath's exp, log, ... are the routines inside, not libSystem's.
    local leaked
    leaked=$(xcrun dyld_info -imports "$lib" | grep -E ' _(exp|log|pow|log1p|expm1|atan|log10|log2|sinh)  ' || true)
    [ -z "$leaked" ] || { echo "$leaked"; die "nmath binds a routine outside the library"; }
    log "build: $lib"
}

stage_package() {
    rm -rf "$STAGE"
    mkdir -p "$STAGE/lib" "$STAGE/share/licenses/$NAME"
    cp "$OBJ/libinlacompatgpl.dylib" "$STAGE/lib/"
    cp "$SRC/R-$R_VERSION/COPYING" "$STAGE/share/licenses/$NAME/COPYING"
    cp "$SRC/R-$R_VERSION/doc/COPYRIGHTS" "$STAGE/share/licenses/$NAME/COPYRIGHTS"
    cp "$SRC/optimized-routines-$AOR_VERSION/LICENSE" "$STAGE/share/licenses/$NAME/LICENSE"
    {
        echo "name:      $NAME v$VERSION, $TRIPLET"
        echo "script:    jll/build_local.sh (IntegratedNestedLaplaceApproximation.jl)"
        echo "R:         $R_VERSION (src/nmath, src/library/stats/src/fft.c) sha256 $R_SHA256"
        echo "AOR:       optimized-routines v$AOR_VERSION sha256 $AOR_SHA256"
        echo "gcc:       $("$GCC_BIN_DIR/gcc-16" --version | head -1) (nmath, routines, glue)"
        echo "clang:     $("$CLANG" --version | head -1) (fft.c)"
        echo "target:    MACOSX_DEPLOYMENT_TARGET=$MACOSX_DEPLOYMENT_TARGET"
    } > "$STAGE/share/licenses/$NAME/BUILDINFO"
    ( cd "$STAGE" && COPYFILE_DISABLE=1 tar --no-mac-metadata -czf "$TARBALL" lib share )
    log "package: $TARBALL ($(shasum -a 256 "$TARBALL" | cut -d' ' -f1))"
}

stage_bind() {
    [ -f "$JLL_DIR/Artifacts.toml" ] || die "no INLACompatGPL_jll at $JLL_DIR (set JLL_DIR)"
    "$JULIA" --startup-file=no -e '
        using Pkg, Pkg.Artifacts, Base.BinaryPlatforms
        tarball, toml = ARGS
        sha = bytes2hex(open(Pkg.GitTools.SHA.sha256, tarball))
        tree = mktempdir(dirname(tarball)) do dir
            Pkg.PlatformEngines.unpack(tarball, dir)
            Base.SHA1(Pkg.GitTools.tree_hash(dir))
        end
        bind_artifact!(toml, "INLACompatGPL", tree; platform = Platform("aarch64", "macos"),
                       download_info = [("file://" * tarball, sha)], force = true)
        ensure_artifact_installed("INLACompatGPL", toml; platform = Platform("aarch64", "macos"))
        println("bind: ", tree, " -> ", artifact_path(tree))' \
        "$TARBALL" "$JLL_DIR/Artifacts.toml"
}

stage_verify() {
    "$JULIA" --startup-file=no "$HERE/verify_parity.jl" "$OBJ/libinlacompatgpl.dylib" > "$BUILD_ROOT/verify.log" 2>&1 \
        && grep '^| ' "$BUILD_ROOT/verify.log" \
        || { grep '^| \|ERROR' "$BUILD_ROOT/verify.log"; die "parity check failed (log: $BUILD_ROOT/verify.log)"; }
}

STAGES=("$@")
[ ${#STAGES[@]} -gt 0 ] || STAGES=(fetch build package bind verify)
for s in "${STAGES[@]}"; do
    declare -F "stage_$s" >/dev/null || die "unknown stage $s"
    "stage_$s"
done
