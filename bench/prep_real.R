#!/usr/bin/env Rscript
## Build a daily precipitation benchmark from real data, for checking that
## the R (baseline) and Rcpp (new) builds of ClimDown agree.
##
## Usage: Rscript bench/prep_real.R [indir] [outdir] [lon0,lon1,lat0,lat1] [cal.start] [cal.end]
##   indir     holds daymet_v4_daily_na_prcp_2015.nc and the yearly CRCM5
##             pr_NAM-12_*_1hr_*.nc files (default: bench/data); all CRCM5
##             years found are used, in time order
##   outdir    where gcm_pr.nc, obs_pr.nc and calibration.txt go
##             (default: bench/data/real)
##   box       obs domain in degrees (default: -126,-116,48,56, southern BC)
##   cal.start first calibration day (default: 2015-01-01)
##   cal.end   last calibration day (default: 2015-12-31)
##
## ClimDown wants daily data on regular 1-D lon/lat grids, but both inputs
## are on projected grids with 2-D lat/lon, so this script:
##   Obs  Daymet v4 prcp (1 km Lambert conformal, mm/day, standard calendar),
##        all of 2015, box-averaged onto a regular 0.1 degree grid over the
##        box. A 0.1 degree cell with no Daymet land cells is NA (ocean).
##        Units are written as kg m-2 d-1 (= mm/day for water), which udunits
##        can convert; it cannot convert mm/day to kg m-2 d-1.
##   GCM  CRCM5 pr (0.11 degree rotated pole, kg m-2 s-1, hourly, noleap),
##        every year in indir (2015-2016 here), hourly -> daily mean, then
##        box-averaged onto a regular 0.5 degree grid covering the box plus a
##        1 degree margin.
##
## Constraints on the periods (all present in the baseline code too):
##  - calibration must span all 12 calendar months: CI indexes the GCM
##    calibration climatology by every GCM month;
##  - the GCM "future" (after cal.end) must cover all 12 months, and so must
##    the GCM "pre-calibration" period (before cal.start) unless it is empty:
##    mnDQM in CA runs DQM on both for every month, indexing its per-month
##    lists by position;
##  - an empty pre-calibration period makes bias.correct.dqm() format() an
##    empty PCICt vector, which errors under R 4.6 / PCICt 0.5.5;
##    run_bench.R patches that case for its session.
## Daymet is 2015 only and there is no 2014 CRCM5 file, so calibration is
## all of 2015, with no pre-calibration period, and 2016 is the "future".
##
## Then:
##   Rscript bench/run_bench.R bench/lib_baseline bench/output/real_baseline pr 1 bench/data/real
##   Rscript bench/run_bench.R bench/lib_head     bench/output/real_new      pr 1 bench/data/real
##   Rscript bench/compare.R bench/output/real_baseline bench/output/real_new pr

suppressPackageStartupMessages(library(ncdf4))

args <- commandArgs(trailingOnly=TRUE)
arg <- function(i, default) if (length(args) >= i) args[[i]] else default
indir   <- arg(1, file.path('bench', 'data'))
outdir  <- arg(2, file.path('bench', 'data', 'real'))
box     <- as.numeric(strsplit(arg(3, '-126,-116,48,56'), ',')[[1]])
cal.start <- arg(4, '2015-01-01')
cal.end   <- arg(5, '2015-12-31')
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

obs.res <- 0.1
gcm.res <- 0.5
margin  <- 1

## Regular target grids (cell centres)
centres <- function(a, b, res) seq(a + res / 2, b - res / 2, by=res)
obs.lon <- centres(box[1], box[2], obs.res)
obs.lat <- centres(box[3], box[4], obs.res)
gbox <- box + c(-margin, margin, -margin, margin)
gcm.lon <- centres(gbox[1], gbox[2], gcm.res)
gcm.lat <- centres(gbox[3], gbox[4], gcm.res)

## The index block (start/count) of a projected grid whose 2-D lon/lat fall
## in a box, so only that block is read, plus the target cell (1-based, lon
## fastest; NA outside the target grid) of every source cell in the block
block.of <- function(nc, b, res, pad=0.5) {
    lon <- ncvar_get(nc, 'lon')
    lat <- ncvar_get(nc, 'lat')
    lon[lon > 180] <- lon[lon > 180] - 360
    inb <- lon >= b[1] - pad & lon <= b[2] + pad & lat >= b[3] - pad & lat <= b[4] + pad
    ix <- range(which(apply(inb, 1, any)))
    iy <- range(which(apply(inb, 2, any)))
    lon <- lon[ix[1]:ix[2], iy[1]:iy[2]]
    lat <- lat[ix[1]:ix[2], iy[1]:iy[2]]
    nx <- round((b[2] - b[1]) / res)
    ny <- round((b[4] - b[3]) / res)
    gi <- floor((lon - b[1]) / res) + 1
    gj <- floor((lat - b[3]) / res) + 1
    cell <- ifelse(gi >= 1 & gi <= nx & gj >= 1 & gj <= ny, (gj - 1) * nx + gi, NA)
    list(start=c(ix[1], iy[1]), count=c(diff(ix) + 1, diff(iy) + 1),
         cell=as.vector(cell), ncell=nx * ny)
}

## Box mean of source cells (rows of x, one column per time step) into the
## target cells, ignoring NA source values; NA where a target has no data
box.mean <- function(x, blk) {
    ok <- !is.na(blk$cell)
    x <- x[ok, , drop=FALSE]
    cell <- blk$cell[ok]
    have <- !is.na(x)
    x[!have] <- 0
    sums <- rowsum(x, cell)
    counts <- rowsum(have * 1, cell)
    rv <- matrix(NA_real_, blk$ncell, ncol(x))
    rv[as.integer(rownames(sums)), ] <- ifelse(counts > 0, sums / counts, NA)
    rv
}

write.nc <- function(file, data, lon, lat, time, calendar, units) {
    dlon <- ncdim_def('lon', 'degrees_east', lon)
    dlat <- ncdim_def('lat', 'degrees_north', lat)
    dtime <- ncdim_def('time', 'days since 1950-01-01 00:00:00', time,
                       unlim=TRUE, calendar=calendar)
    var <- ncvar_def('pr', units, list(dlon, dlat, dtime), missval=1e20, prec='float')
    nc <- nc_create(file, var)
    ncatt_put(nc, 'time', 'calendar', calendar)
    ncvar_put(nc, var, data, count=c(length(lon), length(lat), length(time)))
    nc_close(nc)
    cat('Wrote', file, paste(c(length(lon), length(lat), length(time)), collapse='x'), '\n')
}

## Read a (x, y, time) variable block in slabs of time steps, box-averaging
## each slab, so the full-resolution block never has to fit in memory at once
read.boxed <- function(nc, varid, blk, t0, nt, slab, reduce=identity) {
    out <- NULL
    for (s in seq(t0, t0 + nt - 1, by=slab)) {
        n <- min(slab, t0 + nt - s)
        cat(sprintf('  %s: steps %d-%d\n', varid, s, s + n - 1))
        x <- ncvar_get(nc, varid, start=c(blk$start, s), count=c(blk$count, n),
                       collapse_degen=FALSE)
        dim(x) <- c(prod(blk$count), n)
        out <- cbind(out, box.mean(reduce(x), blk))
    }
    out
}

## ---- Obs: Daymet --------------------------------------------------------
nc <- nc_open(file.path(indir, 'daymet_v4_daily_na_prcp_2015.nc'))
blk <- block.of(nc, box, obs.res)
invisible(gc())
obs.days <- floor(nc$dim$time$vals)             # noon stamps -> day start
cat('Reading Daymet block', paste(blk$count, collapse='x'), 'x', length(obs.days), 'days\n')
obs <- read.boxed(nc, 'prcp', blk, 1, length(obs.days), slab=30)
nc_close(nc)
cat('Daymet 1 km cells per 0.1 degree cell:',
    paste(range(tabulate(blk$cell, blk$ncell)), collapse='..'),
    '; ocean (NA) cells:', sum(is.na(obs[, 1])), 'of', nrow(obs), '\n')
write.nc(file.path(outdir, 'obs_pr.nc'), obs, obs.lon, obs.lat, obs.days, 'standard', 'kg m-2 d-1')  # 1 mm water = 1 kg m-2
rm(obs); invisible(gc())

## ---- GCM: CRCM5 ---------------------------------------------------------
gcm.in <- sort(list.files(indir, pattern='^pr_NAM-12_.*_1hr_.*\\.nc$', full.names=TRUE))
stopifnot(length(gcm.in) >= 1)
gcm <- NULL
days <- NULL
for (f in gcm.in) {
    nc <- nc_open(f)
    blk <- block.of(nc, gbox, gcm.res)          # same grid in every year
    hour.day <- floor(nc$dim$time$vals)         # days since 1950-01-01, noleap
    stopifnot(all(table(hour.day) == 24))
    cat('Reading', basename(f), 'block', paste(blk$count, collapse='x'), 'x',
        length(hour.day), 'hours\n')
    ## Slabs of whole days (24 h), averaged to daily means before box-averaging
    gcm <- cbind(gcm, read.boxed(nc, 'pr', blk, 1, length(hour.day), slab=24 * 30,
                                 reduce=function(x) {
        nd <- ncol(x) / 24
        dim(x) <- c(nrow(x), 24, nd)
        apply(x, c(1, 3), mean)
    }))
    days <- c(days, sort(unique(hour.day)))
    nc_close(nc)
}
stopifnot(!anyNA(gcm), ncol(gcm) == length(days), !is.unsorted(days, strictly=TRUE),
          all(diff(days) == 1))
cat('CRCM5 cells per 0.5 degree cell:', paste(range(tabulate(blk$cell, blk$ncell)), collapse='..'), '\n')
write.nc(file.path(outdir, 'gcm_pr.nc'), gcm, gcm.lon, gcm.lat, days, 'noleap', 'kg m-2 s-1')

writeLines(c(sprintf('calibration.start=%s', cal.start), sprintf('calibration.end=%s', cal.end)),
           file.path(outdir, 'calibration.txt'))
