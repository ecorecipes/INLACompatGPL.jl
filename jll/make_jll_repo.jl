# Lays out the repository INLACompatGPL_jll.jl for publication (README.md here,
# "Publishing"): the wrapper package of INLACompatGPL_jll with an
# Artifacts.toml that points at the assets of a GitHub release, the assets
# themselves in release/<tag>/ (outside git) to upload, and a README. Nothing
# is pushed or uploaded; the directory is then made a git repository
# (`git init -b main`) and committed (the core's release did both).
#
#   julia jll/make_jll_repo.jl <repository directory> [release base URL]
#
# The source is the package INLACompatGPL_jll whose Artifacts.toml points at
# the local tarballs (file://; build_local.sh, build_tarballs.jl): $JLL_DIR,
# by default ../INLACompatGPL_jll beside this directory (the core's gpl/), else
# ../../INLACompatGPL_jll.jl. The base URL defaults to the release
# INLACompatGPL-v0.1.0+0 of github.com/ecorecipes/INLACompatGPL_jll.jl; rerun
# the script with another one to rebind. `check` verifies a layout: every
# asset's SHA-256 and tree hash against Artifacts.toml, downloading them from a
# base URL (e.g. a local HTTP server of release/<tag>) into a scratch depot:
#
#   julia jll/make_jll_repo.jl check <repository directory> <base URL to download from>
using TOML, SHA, Tar

const NAME = "INLACompatGPL"
const VERSION_TAG = "INLACompatGPL-v0.1.0+0"
const DEFAULT_BASE = "https://github.com/ecorecipes/INLACompatGPL_jll.jl/releases/download/$VERSION_TAG"
const JLL = let monorepo = normpath(joinpath(@__DIR__, "..", "INLACompatGPL_jll"))
    get(ENV, "JLL_DIR", isdir(monorepo) ? monorepo : normpath(joinpath(@__DIR__, "..", "..", "INLACompatGPL_jll.jl")))
end

sha256_file(path) = bytes2hex(open(sha256, path))

function make(repo::AbstractString, base::AbstractString)
    mkpath(repo)
    local_toml = TOML.parsefile(joinpath(JLL, "Artifacts.toml"))
    release = joinpath(repo, "release", VERSION_TAG)
    mkpath(release)
    entries = map(local_toml[NAME]) do entry
        download = only(entry["download"])
        startswith(download["url"], "file://") || error("expected a local tarball, got $(download["url"])")
        tarball = download["url"][(length("file://") + 1):end]
        sha256_file(tarball) == download["sha256"] || error("SHA-256 of $tarball differs from Artifacts.toml")
        asset = basename(tarball)
        cp(tarball, joinpath(release, asset); force = true)
        new = copy(entry)
        new["download"] = [Dict("url" => "$base/$asset", "sha256" => download["sha256"])]
        new
    end
    for f in ("Project.toml", "LICENSE")
        cp(joinpath(JLL, f), joinpath(repo, f); force = true)
    end
    cp(joinpath(JLL, "src"), joinpath(repo, "src"); force = true)
    open(joinpath(repo, "Artifacts.toml"), "w") do io
        TOML.print(io, Dict(NAME => entries); sorted = true)
    end
    open(joinpath(release, "SHA256SUMS"), "w") do io
        for asset in sort(readdir(release))
            endswith(asset, ".tar.gz") && println(io, sha256_file(joinpath(release, asset)), "  ", asset)
        end
    end
    write(joinpath(repo, ".gitignore"), "/release/\nManifest*.toml\n")
    write(joinpath(repo, "README.md"), readme(base))
    # the generated note at the head of the module
    src = joinpath(repo, "src", "INLACompatGPL_jll.jl")
    write(src, replace(read(src, String),
        "# (../jll/build_tarballs.jl generates the same with --deploy=local). Until it\n# is published, Artifacts.toml points at a local tarball (../jll/build_local.sh).\n" =>
        "# (jll/build_tarballs.jl in INLACompatGPL's repository generates the same\n# with --deploy=local); its artifacts are this repository's release assets.\n"))
    return nothing
end

function readme(base)
    return """
    # INLACompatGPL_jll.jl

    The binary package of `libinlacompatgpl`, the compiled half of
    [INLACompatGPL](https://github.com/ecorecipes/INLACompatGPL.jl), the
    GPL-licensed companion of
    [IntegratedNestedLaplaceApproximation.jl](https://github.com/ecorecipes/IntegratedNestedLaplaceApproximation.jl)'s
    `INLACompat` numerics. The library holds

    * R 4.5.3's standalone mathematical library (nmath, Rmath), the Rmath that
      R-INLA 26.11.21's `inla` program links;
    * R's Fourier transform (`fft.c` of R's stats package), which R-INLA's R
      code calls through `fft()`;
    * the Arm Optimized Routines (v26.07) that stand in for Arm's `libamath`.

    | platform | build |
    |---|---|
    | aarch64-apple-darwin | GCC 16.2.0, R-INLA's compiler and flags: R-INLA's official binary's Rmath and libamath bit for bit |
    | x86_64-apple-darwin, x86_64-linux-gnu, aarch64-linux-gnu, x86_64-w64-mingw32 | BinaryBuilder 0.6.6: correct, not R-INLA's bit for bit (last bits of a few functions) |

    The build recipes and the parity checks are in INLACompatGPL's repository
    (`jll/`). The artifacts are this repository's release assets
    ($(VERSION_TAG)); `Artifacts.toml` points at
    $(base).

    ## Installing

    From the ecorecipes registry, with the companion that depends on it:

    ```julia
    using Pkg
    Pkg.Registry.add(url = "https://github.com/ecorecipes/EcorecipesRegistry.git")
    Pkg.add("INLACompatGPL")
    ```

    ## Licences

    The wrapper code (this repository) is MIT-licensed, as BinaryBuilder's
    (`LICENSE`). The library is GPL-2.0-or-later (R's code); the Arm Optimized
    Routines in it are used under MIT. Each tarball carries the licences
    (`share/licenses/INLACompatGPL`).

    ## Corresponding source

    The library is built from R 4.5.3 (`R-4.5.3.tar.gz`, from CRAN) and Arm
    Optimized Routines v26.07 (`optimized-routines-26.07.tar.gz`), with the
    build files of INLACompatGPL's `jll/` directory (`bundled/`, the
    compiler settings in `build_local.sh` and `build_tarballs.jl`). The
    release holds all three as assets beside the tarballs
    (`INLACompatGPL-jll-build.tar.gz` is `jll/`).

    ## Releasing (the owner's steps)

    1. Push this repository to `ecorecipes/INLACompatGPL_jll.jl`. If the release
       will live elsewhere than
       $(base),
       rebind first: `julia jll/make_jll_repo.jl <this directory> <base URL>`
       (in INLACompatGPL's repository).
    2. Create the release `$(VERSION_TAG)` with every file of
       `release/$(VERSION_TAG)/` as its assets (`SHA256SUMS` lists them):
       `gh release create $(VERSION_TAG) release/$(VERSION_TAG)/*`.
    3. Check them: `julia jll/make_jll_repo.jl check <this directory> $(base)`.
    4. Register the package in EcorecipesRegistry, with INLACompatGPL: check
       this repository out as `INLACompatGPL_jll.jl` beside the registry's
       clone and the other ecorecipes packages, and run the registry's
       `julia +1.13 EcorecipesRegistry/scripts/sync_registry.jl` there. Its
       version has no build suffix, which that script cannot register.

    ```julia
    using INLACompatGPL_jll
    ccall((:pnorm5, libinlacompatgpl), Cdouble, (Cdouble, Cdouble, Cdouble, Cint, Cint), 1.96, 0, 1, 1, 0)
    ```
    """
end

# Downloads every platform's asset from `base` into a scratch depot and checks
# its SHA-256 and tree hash against Artifacts.toml.
function check(repo::AbstractString, base::AbstractString)
    toml = TOML.parsefile(joinpath(repo, "Artifacts.toml"))
    depot = mktempdir(joinpath(repo, "release"))
    ok = true
    for entry in toml[NAME]
        url = only(entry["download"])["url"]
        asset = basename(url)
        file = joinpath(depot, asset)
        run(pipeline(`curl -fsSL -o $file $base/$asset`))
        sha_ok = sha256_file(file) == only(entry["download"])["sha256"]
        tree = open(Tar.tree_hash, `gzip -dc $file`)
        tree_ok = tree == entry["git-tree-sha1"]
        println(rpad(asset, 58), " sha256 ", sha_ok ? "ok" : "MISMATCH", ", tree ", tree_ok ? "ok" : "MISMATCH")
        ok &= sha_ok && tree_ok
    end
    rm(depot; recursive = true)
    ok || error("the release assets do not match Artifacts.toml")
    return nothing
end

if !isempty(ARGS) && ARGS[1] == "check"
    check(ARGS[2], ARGS[3])
else
    isempty(ARGS) && error("usage: julia make_jll_repo.jl <repository directory> [release base URL]")
    make(ARGS[1], length(ARGS) > 1 ? ARGS[2] : DEFAULT_BASE)
end
