#!/usr/bin/env Rscript
## Time each ClimDown stage on the synthetic data and keep the outputs.
##
## Usage: Rscript run_bench.R <lib> <outdir> [vars] [n.threads] [datadir] [max.GB]
##   lib       library path holding the ClimDown build to time, or 'dev' to
##             use devtools::load_all() on the source tree
##   outdir    where outputs and timings.csv go
##   vars      comma separated (default: tasmax,pr)
##   n.threads value for options(n.threads=) (ignored by the old code)
##   datadir   synthetic inputs (default: bench/data)
##   max.GB    value for options(max.GB=) (default: 1)
##
## Each stage runs on the outputs of the previous stage *of the same run*:
## CI -> QDM, CA, then rerank(QDM, CA).

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) stop('Usage: Rscript run_bench.R <lib|dev> <outdir> [vars] [n.threads] [datadir] [max.GB]')
lib     <- args[[1]]
outdir  <- args[[2]]
vars    <- strsplit(if (length(args) >= 3) args[[3]] else 'tasmax,pr', ',')[[1]]
threads <- as.integer(if (length(args) >= 4) args[[4]] else 1)
datadir <- if (length(args) >= 5) args[[5]] else file.path('bench', 'data')
max.gb  <- as.numeric(if (length(args) >= 6) args[[6]] else 1)

suppressPackageStartupMessages({
    library(ncdf4)
    if (lib == 'dev') {
        devtools::load_all('.', quiet=TRUE)
    } else {
        library(ClimDown, lib.loc=lib)
    }
})

## PCICt 0.5.5 under R >= 4.6 cannot format() a zero-length PCICt, which
## CA's bias.correct.dqm() does when no GCM days precede the calibration
## period. Patch that one case for this session (the same for any build).
if (inherits(try(format(PCICt::as.PCICt('2000-01-01', cal='365')[0], '%m'), silent=TRUE),
             'try-error')) {
    pcict.format <- getS3method('format', 'PCICt')
    registerS3method('format', 'PCICt',
                     function(x, ...) if (length(x) == 0) character(0) else pcict.format(x, ...),
                     envir=asNamespace('PCICt'))
}

dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
cal <- read.table(file.path(datadir, 'calibration.txt'), sep='=', col.names=c('k', 'v'))
cal <- setNames(as.list(cal$v), cal$k)

timings <- data.frame(var=character(), stage=character(), seconds=numeric())
timed <- function(var, stage, expr) {
    cat(sprintf('== %s %s\n', var, stage))
    t <- system.time(val <- force(expr))[['elapsed']]
    cat(sprintf('== %s %s: %.1f s\n', var, stage, t))
    timings[nrow(timings) + 1, ] <<- list(var, stage, t)
    val
}

for (v in vars) {
    options(calibration.start=as.POSIXct(cal$calibration.start, tz='GMT'),
            calibration.end=as.POSIXct(cal$calibration.end, tz='GMT'),
            gcm.varname=v, obs.varname=v, n.threads=threads, max.GB=max.gb)
    gcm <- file.path(datadir, sprintf('gcm_%s.nc', v))
    obs <- file.path(datadir, sprintf('obs_%s.nc', v))
    ci.file  <- file.path(outdir, sprintf('ci_%s.nc', v))
    qdm.file <- file.path(outdir, sprintf('qdm_%s.nc', v))
    out.file <- file.path(outdir, sprintf('bccaq_%s.nc', v))

    set.seed(1)
    timed(v, 'ci', ci.netcdf.wrapper(gcm, obs, ci.file))
    set.seed(2)
    timed(v, 'qdm', qdm.netcdf.wrapper(obs, ci.file, qdm.file, v))
    set.seed(3)
    analogues <- timed(v, 'ca', ca.netcdf.wrapper(gcm, obs, v))
    saveRDS(analogues, file.path(outdir, sprintf('analogues_%s.rds', v)))
    set.seed(4)
    timed(v, 'rerank', rerank.netcdf.wrapper(qdm.file, obs, analogues, out.file, v))
}

write.csv(timings, file.path(outdir, 'timings.csv'), row.names=FALSE)
print(timings)
