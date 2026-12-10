#!/usr/bin/env Rscript
## Generate synthetic NetCDF inputs for benchmarking ClimDown.
##
## Usage: Rscript make_synthetic.R [outdir] [nlon] [nlat] [obs_years] [gcm_years] [obs_format]
##   outdir     output directory (default: bench/data)
##   nlon/nlat  fine (obs) grid size (default: 60 x 40)
##   obs_years  length of the daily obs record starting 1971 (default: 10)
##   gcm_years  length of the daily GCM record starting 1961 (default: 40)
##   obs_format 'classic' (contiguous, time slowest) or 'chunked' (netCDF4,
##              one chunk per timestep, like many distributed obs products)
##
## Produces gcm_{tasmax,pr}.nc (365_day calendar, 1 degree, 0-360 lons, K and
## kg m-2 s-1) and obs_{tasmax,pr}.nc (standard calendar, 1/12 degree, degC
## and kg m-2 d-1, with a fixed NA "ocean" mask). Weather is spatially
## coherent so that the constructed analogue search is meaningful.

suppressPackageStartupMessages(library(ncdf4))

args <- commandArgs(trailingOnly=TRUE)
arg <- function(i, default) if (length(args) >= i) args[[i]] else default
outdir     <- arg(1, file.path('bench', 'data'))
nlon       <- as.integer(arg(2, 60))
nlat       <- as.integer(arg(3, 40))
obs.years  <- as.integer(arg(4, 10))
gcm.years  <- as.integer(arg(5, 40))
obs.format <- arg(6, 'classic')

dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
set.seed(20261210)

## Grids
res <- 1/12
obs.lon <- -100 + res/2 + (seq_len(nlon) - 1) * res
obs.lat <-   50 + res/2 + (seq_len(nlat) - 1) * res
gcm.lon <- seq(floor(min(obs.lon)) - 2, ceiling(max(obs.lon)) + 2, by=1) + 360
gcm.lat <- seq(floor(min(obs.lat)) - 2, ceiling(max(obs.lat)) + 2, by=1)

## Time axes
gcm.start <- 1961
gcm.nt <- gcm.years * 365
gcm.time <- (gcm.start - 1950) * 365 + seq_len(gcm.nt) - 1           # 365_day
gcm.doy <- (seq_len(gcm.nt) - 1) %% 365 + 1
gcm.yr  <- gcm.start + (seq_len(gcm.nt) - 1) %/% 365

obs.dates <- seq(as.Date('1971-01-01'), as.Date(sprintf('%d-12-31', 1970 + obs.years)), by='day')
obs.nt <- length(obs.dates)
obs.time <- as.numeric(obs.dates - as.Date('1950-01-01'))             # standard
obs.doy <- as.integer(format(obs.dates, '%j'))
obs.yr  <- as.integer(format(obs.dates, '%Y'))

## Large-scale daily weather: AR(1) amplitudes of a few smooth spatial modes
weather <- function(nt, lon, lat, nmodes=4) {
    lx <- (lon - min(lon)) / diff(range(lon))
    ly <- (lat - min(lat)) / diff(range(lat))
    amp <- matrix(0, nt, nmodes)
    e <- matrix(rnorm(nt * nmodes), nt, nmodes)
    for (t in 2:nt) amp[t, ] <- 0.8 * amp[t - 1, ] + e[t, ]
    modes <- lapply(seq_len(nmodes), function(m) {
        outer(cos(pi * m * lx / 2 + m), sin(pi * m * ly / 2 + 2 * m))
    })
    field <- array(0, c(length(lon), length(lat), nt))
    for (m in seq_len(nmodes)) field <- field + outer(modes[[m]], amp[, m])
    field
}

seasonal <- function(doy, ndays) sin(2 * pi * (doy - 105) / ndays)

make.tasmax <- function(lon, lat, doy, ndays, yr, trend, offset, w, noise) {
    lat.grad <- outer(rep(0, length(lon)), -0.6 * (lat - mean(lat)), '+')
    clim <- outer(lat.grad, 15 * seasonal(doy, ndays), '+')
    tr <- rep(trend * (yr - min(yr)), each=length(lon) * length(lat))
    clim + 10 + offset + 3 * w + tr + rnorm(length(clim), sd=noise)
}

make.pr <- function(w, scale, wetness) {
    p.wet <- plogis(qlogis(wetness) + 0.8 * w)
    wet <- runif(length(w)) < p.wet
    pr <- array(0, dim(w))
    pr[wet] <- rgamma(sum(wet), shape=0.8, scale=scale)
    pr
}

write.nc <- function(file, varname, units, data, lon, lat, time, calendar, chunked) {
    dlon <- ncdim_def('lon', 'degrees_east', lon)
    dlat <- ncdim_def('lat', 'degrees_north', lat)
    dtime <- ncdim_def('time', 'days since 1950-01-01 00:00:00', time, calendar=calendar)
    if (chunked) {
        var <- ncvar_def(varname, units, list(dlon, dlat, dtime), missval=1e20, prec='float',
                         chunksizes=c(length(lon), length(lat), 1), compression=1)
        nc <- nc_create(file, var, force_v4=TRUE)
    } else {
        var <- ncvar_def(varname, units, list(dlon, dlat, dtime), missval=1e20, prec='float')
        nc <- nc_create(file, var)
    }
    ncatt_put(nc, 'time', 'calendar', calendar)
    ncvar_put(nc, var, data)
    nc_close(nc)
    cat('Wrote', file, paste(dim(data), collapse='x'), '\n')
}

## Fixed "ocean" mask in the obs grid: a corner wedge
mask <- outer(seq_len(nlon) / nlon, seq_len(nlat) / nlat, function(x, y) x + y < 0.35)

## GCM: own weather (not synchronized with obs), warm bias, wet bias, trend
gcm.w <- weather(gcm.nt, gcm.lon, gcm.lat)
gcm.tas <- make.tasmax(gcm.lon, gcm.lat, gcm.doy, 365, gcm.yr, trend=0.04, offset=2, gcm.w, noise=1.5)
write.nc(file.path(outdir, 'gcm_tasmax.nc'), 'tasmax', 'K', gcm.tas + 273.15,
         gcm.lon, gcm.lat, gcm.time, '365_day', chunked=FALSE)
rm(gcm.tas)
gcm.pr <- make.pr(gcm.w, scale=5 * 1.3, wetness=0.45) / 86400
write.nc(file.path(outdir, 'gcm_pr.nc'), 'pr', 'kg m-2 s-1', gcm.pr,
         gcm.lon, gcm.lat, gcm.time, '365_day', chunked=FALSE)
rm(gcm.pr, gcm.w)

## Obs: smooth weather plus fine-scale static structure and noise
obs.w <- weather(obs.nt, obs.lon, obs.lat)
topo <- outer(sin(obs.lon * 7), cos(obs.lat * 5)) * 2
obs.tas <- make.tasmax(obs.lon, obs.lat, obs.doy, 365.25, obs.yr, trend=0.02, offset=0, obs.w, noise=1)
obs.tas <- obs.tas + as.vector(topo)
obs.tas[rep(mask, obs.nt)] <- NA
chunked <- obs.format == 'chunked'
write.nc(file.path(outdir, 'obs_tasmax.nc'), 'tasmax', 'degC', obs.tas,
         obs.lon, obs.lat, obs.time, 'standard', chunked)
rm(obs.tas)
obs.pr <- make.pr(obs.w, scale=5, wetness=0.4)
obs.pr[rep(mask, obs.nt)] <- NA
write.nc(file.path(outdir, 'obs_pr.nc'), 'pr', 'kg m-2 d-1', obs.pr,
         obs.lon, obs.lat, obs.time, 'standard', chunked)

writeLines(c(sprintf('calibration.start=%s', '1971-01-01'),
             sprintf('calibration.end=%d-12-31', 1970 + obs.years)),
           file.path(outdir, 'calibration.txt'))
