# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

ClimDown is an R package (PCIC) for statistical downscaling of daily GCM output to a fine grid. All input and output is NetCDF. System dependencies: libnetcdf (>= 4.4.0) and udunits2 (`libnetcdf-dev`, `netcdf-bin`, `libudunits2-dev` on Debian/Ubuntu).

## Commands

`NAMESPACE` and `man/` are **not committed**. Roxygen generates them, so run roxygen before installing, loading or checking the package:

```sh
echo 'roxygen2::roxygenize()' | R --no-save      # or devtools::document()
```

Development with devtools: `devtools::load_all()`, `devtools::document()`, `devtools::check()` (check also runs the tests).

Tests use **RUnit**, not testthat. Run them from inside `tests/`, because the tests open `./tiny_gcm.nc`, `./tiny_obs.nc` and `./tiny_clims.nc` by relative path:

```sh
cd tests
Rscript testsuite.R       # tests the installed ClimDown package (loadNamespace)
Rscript devtestsuite.R    # tests the source tree via devtools::load_all("..")
```

To run a single test file or function, from `tests/` in R:

```r
library(RUnit); devtools::load_all("..")
runTestFile("test_ca.R")                                   # one file
runTestFile("test_ca.R", testFuncRegexp="^test.ca.netcdf.wrapper$")  # one function
```

Test functions must match `^test.+` and files must match `^test_.+.R$`.

## Architecture

The BCCAQ pipeline (`R/BCCAQ.R`, `bccaq.netcdf.wrapper`) chains four steps. Each step is exported as a `*.netcdf.wrapper` function and passes data on through temporary NetCDF files:

1. **CI** (Climate Imprint, `R/CI.R`): interpolates GCM daily anomalies onto the obs grid and adds the obs monthly climatologies → `ci.file`. If the obs file already contains climatologies, `is.clim.file` detects this and CI reads them directly instead of computing them.
2. **QDM** (Quantile Delta Mapping, `R/QDM.R`): bias-corrects the CI output against obs → `qdm.file`. Note the argument order: `qdm.netcdf.wrapper(obs.file, gcm.file, ...)`.
3. **CA** (Constructed Analogues, `R/CA.R`): aggregates obs to the GCM grid, applies DQM bias correction to the GCM, and finds analogue days. It returns an in-memory `list(indices, weights)`, not a file.
4. **Rerank** (`R/rerank.R`): reorders the QDM values within each month, using the ranks from the CA analogues → final output.

Cross-cutting pieces:
- **Configuration is done through global `options()`**, not function arguments. `.onLoad` in `R/config.R` sets the defaults (calibration period, `n.analogues`, `max.GB`, `n.threads`, NetCDF chunking, QDM per-variable `tau`/`seasonal`/`ratio` lists keyed by `pr`/`tasmax`/`tasmin`, `target.units`). They are documented in the `options` roxygen block in `R/ClimDown.R`. `ci.netcdf.wrapper` takes no varname argument: it reads `getOption('gcm.varname')` and `getOption('obs.varname')`, which `.onLoad` does **not** set, so callers and tests must set them. `test_ci.R` and `test_qdm.R` rely on `test_bccaq.R` having set them earlier in the suite.
- **Compiled kernels** (`src/`, Rcpp + OpenMP): `qdm_tile_cpp` (`src/qdm.cpp`) reimplements the per-cell `tQDM()`/`QDM()` logic, and `rerank_tile_cpp` (`src/rerank.cpp`) applies the analogues and does the monthly reorder. `src/climdown.h` holds C++ versions of R's `jitter`, type-6 `quantile`, `approx(rule=2)` (including its ties=mean regularization) and `seq(length.out=)`. Keep them faithful to R: `tests/test_kernels.R` checks them against the original R code in `tests/reference_impl.R`. The R functions `QDM`/`tQDM` stay in `R/QDM.R` as that reference. After changing an exported C++ signature, run `Rcpp::compileAttributes()` (`devtools::document()` does this too) and commit `R/RcppExports.R` and `src/RcppExports.cpp`.
- **Determinism**: kernels never use R's RNG inside OpenMP regions. Each wrapper draws a base seed with `draw.seed()` (from R's RNG, so `set.seed()` controls a run), and each (cell, group) pair gets its own xoshiro stream seeded from the base seed and the *global* cell number (`tile.cell.ids`). Results therefore do not depend on `n.threads` or the tiling. CA seeds each `foreach` iteration with `seeded.eval(seed + i, ...)`.
- **I/O layout** (`R/io.R`): files that ClimDown writes are netCDF4, created by `nc.create.chunked` with chunks of `nc.chunk.xy`² cells × `nc.chunk.time` days. QDM and rerank loop over `spatial.tiles` (cells × all time, sized by `max.GB`, aligned to chunks) via `read.tile`/`write.tile`. CI writes time slabs aligned to `nc.chunk.time`. `stage.obs` copies the needed obs period into a temporary chunked file first, because user obs files are often stored one day per chunk.
- **Parallelism**: CA uses `foreach` with `%dopar%`. The user registers a backend (doParallel or doMPI). Without one it runs serially and issues a warning. QDM and rerank use OpenMP threads (`n.threads`) instead. Files that use foreach declare `globalVariables` for the NSE variables. Avoid helper names like `time.xxx` or `with.xxx`: roxygen treats them as S3 methods of `time()`/`with()`.
- `R/io.R` `CD_ncvar_get` wraps `ncvar_get`. It handles unit conversion to `target.units` (udunits2) and clamping of negative precipitation, both controlled by the `check.units` and `check.neg.precip` options.
- `R/netcdf.calendar.R` converts NetCDF time to PCICt, which handles 360-day and noleap GCM calendars. `compute.time.overlap` raises an error if the calibration period is not covered by the data. This is why the tests set `calibration.end` to 1972-12-31 to fit the tiny fixture files.

Other directories:
- `bench/` (excluded from the build): `make_synthetic.R` generates benchmark NetCDF inputs, `run_bench.R <lib|dev> <outdir> [vars] [threads]` times each stage, and `compare.R <base> <new>` checks two runs for statistical equivalence and the exact rerank invariant. Install the build to time with `R CMD INSTALL --library=<dir> .`, because `load_all` compiles with `-O0`.
- `exec/`: Rscript command-line wrappers for each step. Several of them are out of date with the current wrapper signatures (for example, wrong argument counts or names), so do not treat them as a reference.
- `R/BCSD/`: an older standalone BCSD workflow (shell, cdo and configs). It is excluded from the package build in `.Rbuildignore` and is not part of the package.

## Releasing (from CONTRIBUTING.rst)

Check out `release` and merge `master`, add a CHANGELOG entry, bump `Version` and `Date` in `DESCRIPTION`, regenerate the docs with roxygen, then commit and tag the commit with the version number.
