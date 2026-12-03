# Workflows

* `CI.yml`: the package's tests on macOS (arm64 and Intel), Linux (x64 and
  arm64) and Windows (allowed to fail: the Windows DLL has never run), with
  INLACompatGPL_jll from EcorecipesRegistry. R-INLA's parity is the core's
  CI's (its `companion` job), which tests the core with this package.
* `TagBot.yml`: tags and GitHub releases of the versions registered in
  EcorecipesRegistry, daily.
* `CompatHelper.yml`: weekly `[compat]` pull requests, against General and
  EcorecipesRegistry; an SSH deploy key in the secret `COMPATHELPER_PRIV`
  lets them trigger CI.

The repository settings they need are described in the core's
[`.github/workflows/README.md`](https://github.com/ecorecipes/IntegratedNestedLaplaceApproximation.jl/blob/main/.github/workflows/README.md).
