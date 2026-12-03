# INLACompatGPL_jll: building libinlacompatgpl

`libinlacompatgpl` is one shared library holding

* R 4.5.3's standalone mathematical library (`src/nmath`, Rmath), the Rmath
  that R-INLA 26.11.21's `inla` program links statically;
* R's Fourier transform (`src/library/stats/src/fft.c`: `fft_factor`,
  `fft_work`; R 4.5.3 has it in the stats package, not in `src/appl`),
  which R-INLA's R code calls through `fft()` (rw2diid's φ table);
* the Arm Optimized Routines (v26.07) that R-INLA's macOS arm64 build takes
  from Arm's `libamath` rather than the C library: `exp`, `log`, `pow`,
  `log1p`, `expm1`, and also `atan`, `log10`, `log2` and `sinh` (nmath
  calls these nine; the official binary binds all nine to libamath, see
  below), plus `erf`. They are compiled hidden, so that nmath's calls bind
  to them inside the library, and exported again as `inlagpl_amath_<name>`.

Licences: R's code is GPL-2.0-or-later; the Arm Optimized Routines are
MIT OR Apache-2.0 WITH LLVM-exception (used under MIT); the library as a
whole is GPL-2.0-or-later. GSL is not in it: the companion package takes GSL
2.8 from GSL_jll. The wrapper code of the JLL package (`../INLACompatGPL_jll`)
is MIT, as BinaryBuilder's.

| file | what |
|---|---|
| `bundled/Makefile` | the build, shared by both routes below |
| `bundled/include/` | `config.h` (R-INLA's CI's), `Rconfig.h` (an installed R's definitions) |
| `bundled/src/inlacompatgpl.c` | `inlagpl_amath_*`, `inlagpl_build_info`, `inlagpl_abi_version` |
| `build_tarballs.jl` | BinaryBuilder recipe (every platform; not bit for bit) |
| `build_local.sh` | macOS arm64 with GCC 16.2.0, R-INLA's compiler (bit for bit) |
| `verify_parity.jl` | checks a build against libamath, R-INLA's Rmath and R's `fft()` |

## The parity build (macOS arm64): `build_local.sh`

BinaryBuilder's compilers (clang for macOS, GCC ≤ 14 for Linux) cannot
reproduce GCC 16.2.0, which decides where `a*b + c` becomes a fused
multiply-add; the official binary's Rmath and its last bits depend on it.
`build_local.sh` compiles

* nmath as R-INLA's CI does (`ci/deps-macos.sh`): `gcc-16 -O2
  -DMATHLIB_STANDALONE -I. -I<R headers>` in the nmath directory, with its
  `config.h`, `MACOSX_DEPLOYMENT_TARGET=26.0` (GCC's default on the macOS 26
  runner);
* the Arm Optimized Routines with their own flags (`config.mk.dist`:
  `-std=c99 -frounding-math -fexcess-precision=standard -ffp-contract=fast
  -fno-math-errno -DWANT_ERRNO=0 -DWANT_EXPERIMENTAL_MATH=1`) and `gcc-16
  -O2`;
* `fft.c` as R compiles its stats package on macOS (`R CMD config`:
  `clang -O2 -falign-functions=64`);

with GCC 16.2.0 from `test/reference/build_inla/build.sh toolchain` (Homebrew's
bottle, unpacked privately; nothing installed system-wide). It packages
`lib/libinlacompatgpl.dylib` and the licences as
`INLACompatGPL.v0.1.0.aarch64-apple-darwin.tar.gz` in `$PRODUCTS`
(`$BUILD_ROOT/products`), binds `../INLACompatGPL_jll/Artifacts.toml`
to it with a `file://` URL and installs it in the Julia depot.

```sh
jll/build_local.sh                 # fetch build package bind verify
jll/build_local.sh verify          # the parity checks only
```

Result (2026-11-29, `verify_parity.jl`, 100,000 random arguments per
function plus special values): the routines agree with ArmPL 26.07's
`libamath` bit for bit (all ten functions); nmath agrees bit for bit with
R-INLA's Rmath as `build.sh rnmath` rebuilt it (instruction for instruction
the official binary's 87 Rmath functions) on all 45 functions tried,
including the 16 R-INLA calls; `fft_factor`/`fft_work`, driven as R's
`fourier.c` drives them, agree bit for bit with R 4.6.2's `fft()` on 34
vector and matrix transforms, forward and inverse. The flags matter:
`gcc-16 -O3` changes one `log2` value in 200,000, and Apple clang `-O3`
changes `exp` and `pow` in the last bit for some arguments.

Which functions the official binary takes from `libamath`
(`xcrun dyld_info -imports` of `build.sh rnmath`'s library, linked as the
official one): `atan exp expm1 log log10 log1p log2 pow sinh`; the rest
(`sin cos tan lgamma sqrt fmod ...`) from libSystem. `bessel_k` (dmatern)
calls `sinh`, so the four beyond the six of the plan are needed.

## BinaryBuilder: `build_tarballs.jl`

```sh
TMPDIR=<a directory under $HOME> DOCKER_CONTEXT=colima-binarybuilder \
BINARYBUILDER_AUTOMATIC_APPLE=true BINARYBUILDER_RUNNER=docker \
julia --project=<env with BinaryBuilder> jll/build_tarballs.jl --verbose --deploy=local \
    x86_64-linux-gnu,aarch64-linux-gnu,x86_64-apple-darwin,aarch64-apple-darwin,x86_64-w64-mingw32
```

`--deploy=local` writes a development JLL to `~/.julia/dev/INLACompatGPL_jll`
(the same code as `../INLACompatGPL_jll`, whose UUID is BinaryBuilder's
`jll_uuid("INLACompatGPL_jll")`); nothing is pushed or uploaded.

**Status (2026-11-29): built for all five platforms** (BinaryBuilder 0.6.6,
BinaryBuilderBase 1.50.0, Julia 1.12.7, rootfs v2026.11.24; GCC 4.8.5 for
Linux and Windows, clang with GCCBootstrap 12 for macOS), in about 15
minutes, on a colima profile made for it (`colima start --profile
binarybuilder --arch aarch64 --vm-type vz --vz-rosetta --cpu 4 --memory 8
--disk 60 --runtime docker`, which runs the x86_64 build environment under
Rosetta; context `colima-binarybuilder`; no other profile was touched, and
the profile is left stopped). Two things were needed:

* `TMPDIR` under `$HOME`: the Docker runner mounts its compiler wrappers from
  `mktempdir()`, by default under `/var/folders`, which colima does not share
  with the VM (the first run stopped at `make: cc: No such file or
  directory`).
* `-std=gnu11` for nmath and `fft.c`: GCC 4.8.5 defaults to C89, and R 4.5's
  sources declare variables in `for` loops.

The tarballs and BinaryBuilder's generated `Artifacts.toml` are kept in
`$BUILD_ROOT/products/binarybuilder`; `../INLACompatGPL_jll`
binds the Linux, Windows and x86_64 macOS ones from there (`file://`) and
keeps the GCC 16.2.0 build for aarch64 macOS. BinaryBuilder's own macOS arm64
library (tree hash `fc4a48dd…`) is not bound: it is correct but not R-INLA's
bit for bit. `verify_parity.jl` on it: the routines differ from libamath in
`exp` (8 of 100,015 arguments) and `pow` (2 of 100,000), and nmath from
R-INLA's Rmath in 41,701 of about 4.5 million calls (26 of 45 functions,
up to 5.6% of `pf`'s calls, last bits); its `fft` is R's bit for bit.

`smoke_test.py` (Python's ctypes, any platform) prints 57 values as
hexadecimal floats, so builds can be diffed. Run on the parity build, on
BinaryBuilder's macOS libraries (`arch -x86_64 /usr/bin/python3` for
x86_64) and on its Linux libraries in containers
(`docker --context colima-binarybuilder run --rm --platform linux/amd64
-v <dir>:/w python:3.12-slim python3 /w/smoke_test.py /w/<lib>`; likewise
`linux/arm64`), the values differ from the parity build's in the last bits
in 2 (aarch64 macOS), 3 (aarch64 Linux) and 13 (x86_64 Linux and macOS,
which agree with each other) of the 57: `qgamma`, `qbeta`, `qnorm`,
`lgammafn` at 171.3, `bessel_k` and some `fft` outputs; the Arm routines
agree everywhere. The Windows DLL was built and audited but not run (no
Windows host or Wine here). On Linux the library imports only libc's and
libm's other functions (`sin`, `cos`, `fma`, ...); `exp`, `log` and the
other routines bind inside it and are not exported.

## Publishing (the owner's steps; nothing has been published)

The owner's decision (2026-11-30): route 2 below, in the ecorecipes
organisation, with its registry. The JLL is the repository
`ecorecipes/INLACompatGPL_jll.jl`, whose release `INLACompatGPL-v0.1.0+0`
holds the five tarballs (`build_local.sh`'s GCC 16.2.0 build for macOS arm64,
BinaryBuilder's for the rest); it, the companion (`ecorecipes/INLACompatGPL.jl`)
and the core (`ecorecipes/IntegratedNestedLaplaceApproximation.jl`) are
registered in [EcorecipesRegistry](https://github.com/ecorecipes/EcorecipesRegistry),
whose `scripts/sync_registry.jl` indexes the sibling checkouts of a workspace
(General's `_jll` naming rule does not apply there). The release laid out
the JLL's repository with `make_jll_repo.jl`:
`Artifacts.toml` pointing at the release's assets, the assets and their
`SHA256SUMS` in `release/` to upload, and `check` to verify the uploaded
assets. Users then install with

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/ecorecipes/EcorecipesRegistry.git")
Pkg.add("INLACompatGPL")   # and its JLL
```

Registering in General later would need one of the other routes, because
General reserves `_jll` names for Yggdrasil's packages (AutoMerge's
`guideline_underscore_jll_name_check`: "This is reserved for packages that
come from Yggdrasil"), and a package in General cannot depend on one outside
it:

1. **Yggdrasil.** Copy `build_tarballs.jl` and `bundled/` to
   `I/INLACompatGPL/` in a fork of JuliaPackaging/Yggdrasil (the sources
   from a tagged release of INLACompatGPL.jl) and open a pull request; its CI
   builds every platform with BinaryBuilder and registers `INLACompatGPL_jll`
   in General. Yggdrasil builds from sources with its own compilers, so its
   macOS arm64 library is not R-INLA's bit for bit: for parity the companion
   would ship the GCC 16.2.0 build as an artifact of its own and prefer it on
   macOS arm64.
2. **A JLL repository with GitHub releases** (chosen, above), registered in
   a registry of the owner's.
3. **No JLL.** The companion carries the same `Artifacts.toml` itself, the
   five tarballs being release assets of INLACompatGPL.jl, and opens the
   library with Libdl instead of JLLWrappers (a few lines); it is then an
   ordinary package for General, with the parity build as its macOS arm64
   artifact.

Whichever route, the `file://` URLs in `../INLACompatGPL_jll/Artifacts.toml`
give way to the published ones, and the `[sources]` entries for the JLL and
the companion (in the companion's and the core's Project.toml files) go once
they are registered.
