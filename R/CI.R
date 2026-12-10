##******************************************************************************
# Climate Imprint (CI) downscaling algorithm
# Conceptually based (very) loosely off of code by Alex Cannon <acannon@uvic.ca>
# Rewritten by James Hiebert <hiebert@uvic.ca>

is.range.subset <- function(inner, outer) {
    if (any(is.na(c(inner, outer)))) {
        FALSE
    } else {
        outer[1] < inner[1] & outer[2] > inner[2]
    }
}

# O(n) time, O(n) space
monthly.climatologies <- function(gcm, gcm.times, varname) {
    if (varname == 'pr') { # PRISM climatologies given as monthly total climatologies
        # Calculate total precipitation by month for full baseline series
        monthly.ts.factor <- factor(format(gcm.times, '%Y-%m'))
        clim.mon.factor <- factor(format(as.Date(paste0(levels(monthly.ts.factor), '-01')), '%m'))
        monthly.totals <- apply(gcm, 1:2, function(x, fac) {
            tapply(x, fac, sum, na.rm=T)
        }, monthly.ts.factor)
        # Take average of monthly totals by calendar month
        rv <- apply(monthly.totals, 2:3, function(x, fac) {
            tapply(x, fac, mean, na.rm=T)
        }, clim.mon.factor)
    } else {
        monthly.factor <- factor(format(gcm.times, '%m'))
        rv <- apply(gcm, 1:2, function(x) {
            tapply(x, monthly.factor, mean)
        })
    }
    aperm(rv, c(2, 3, 1))
}

# O(2n) time, O(2n) space
daily.anomalies <- function(gcm, gcm.times, cal.start, cal.end, varname) {
    `%op%` <- ifelse (varname == 'pr', `/`, `-`)
    ti <- compute.time.overlap(gcm.times, cal.start, cal.end)
    clima <- monthly.climatologies(gcm[,,ti], gcm.times[ti], varname)
    months <- as.integer(format(gcm.times, '%m'))
    gcm %op% clima[, , months, drop=FALSE]
}

# Computes a mean across time (3rd dimension) for each level of fact.
# Return value is a grid the size of the first 2 dimensions of nc['var.id']
# with the 3rd dimension being the number of factor levels. Means include
# every time step (an NA anywhere makes that cell and level NA); levels with
# no time steps are 0.
# O(n) time, O(x*y*12 + x*y*nt.per.chunk) space
chunked.factored.running.mean <- function(nc, fact, var.id, nt.per.chunk=100) {
    dims <- nc$var[[var.id]]$varsize
    nt <- dims[3]
    ncells <- dims[1] * dims[2]
    nl <- nlevels(fact)

    sums <- matrix(0, nl, ncells)
    counts <- numeric(nl)
    chunks <- chunk.indices(nt, nt.per.chunk)

    for (i in chunks) {
        f <- fact[i['start']:i['stop']]

        # fetch the data
        print(paste("Reading timesteps", i['start'], ':', i['stop'], '/', nt, 'from file:', nc$filename))
        x <- CD_ncvar_get(nc, varid=var.id, start=c(1, 1, i['start']), # get obs for one chunk
                       count=c(-1, -1, i['length']))
        dim(x) <- c(ncells, i[['length']])

        print("Computing the temporal mean")
        codes <- as.integer(f)
        s <- rowsum(t(x), codes, reorder=TRUE)
        present <- as.integer(rownames(s))
        sums[present, ] <- sums[present, ] + s
        counts <- counts + tabulate(codes, nl)
        rm(x, s)
    }
    rv <- sums / counts
    rv[counts == 0, ] <- 0
    array(t(rv), dim=c(dims[1:2], nl))
}

xy.grid <- function(lats, lons) {
    yy <- matrix(lats, ncol=length(lats), nrow=length(lons), byrow=T)
    xx <- matrix(lons, ncol=length(lats), nrow=length(lons), byrow=F)
    list(x=xx, y=yy)
}

# The grid geometry part of fields::interp.surface(), computed once: for
# every destination point, the linear index of its lower-left source cell
# and the fractional offsets ex, ey within that cell (NA outside the grid)
bilinear.weights <- function(src.x, src.y, dst) {
    nx <- length(src.x)
    ny <- length(src.y)
    lx <- approx(src.x, 1:nx, dst[, 1])$y
    ly <- approx(src.y, 1:ny, dst[, 2])$y
    lx1 <- floor(lx)
    ly1 <- floor(ly)
    ex <- lx - lx1
    ey <- ly - ly1
    ex[lx1 == nx] <- 1
    ey[ly1 == ny] <- 1
    lx1[lx1 == nx] <- nx - 1
    ly1[ly1 == ny] <- ny - 1
    i11 <- lx1 + (ly1 - 1) * nx
    list(i11=i11, i21=i11 + 1, i12=i11 + nx, i22=i11 + nx + 1, ex=ex, ey=ey)
}

# Apply bilinear weights to many source fields at once. z is a matrix with
# one source field (in nx * ny cell order) per column; returns one column per
# destination field. Same arithmetic, in the same order, as interp.surface().
apply.bilinear <- function(wts, z) {
    ex <- wts$ex
    ey <- wts$ey
    z[wts$i11, , drop=FALSE] * (1 - ex) * (1 - ey) +
        z[wts$i21, , drop=FALSE] * ex * (1 - ey) +
        z[wts$i12, , drop=FALSE] * (1 - ex) * ey +
        z[wts$i22, , drop=FALSE] * ex * ey
}

# Interpolate the GCM (anomalies) to the obs grid and write them to
# output.nc in time slabs. If clima (x, y, 12) and months (per GCM time
# step) are given, the climatology is applied on the way (added, or for pr
# multiplied) so the output needs no second pass.
chunked.interpolate.gcm.to.obs <- function(gcm.lats, gcm.lons,
                                           obs.lats, obs.lons,
                                           gcm, output.nc, varname,
                                           nt.per.chunk=100,
                                           clima=NULL, months=NULL) {
    nt <- dim(gcm)[3]
    print(output.nc$var[[varname]]$varsize)
    print(c(length(obs.lons), length(obs.lats), dim(gcm)[3]))
    stopifnot(output.nc$var[[varname]]$varsize == c(length(obs.lons), length(obs.lats), dim(gcm)[3]))
    obs.grid <- xy.grid(obs.lats, obs.lons)

    if (!(is.range.subset(range(obs.lons), range(gcm.lons)) &
          is.range.subset(range(obs.lats), range(gcm.lats)))) {
        stop("Observation domain must be a proper spatial subset of the GCM domain (but it's not). Please check your input files.")
    }

    dst <- matrix(c(obs.grid$x, obs.grid$y), ncol=2)
    wts <- bilinear.weights(gcm.lons, gcm.lats, dst)
    `%op%` <- ifelse(varname == 'pr', `*`, `+`)
    gcm.cells <- dim(gcm)[1] * dim(gcm)[2]

    chunks <- chunk.indices(nt, nt.per.chunk)

    for (i in chunks) {
        i0 <- i['start']
        iN <- i['stop']
        print(paste("Interpolating timesteps", i0, "-", iN, "/", nt, "to file", output.nc$filename))
        z <- gcm[, , i0:iN, drop=FALSE]
        dim(z) <- c(gcm.cells, i[['length']])
        rv <- apply.bilinear(wts, z)
        dim(rv) <- c(length(obs.lons), length(obs.lats), i[['length']])
        if (!is.null(clima)) {
            rv <- rv %op% clima[, , months[i0:iN], drop=FALSE]
        }
        ncvar_put(output.nc, varname, vals=rv, start=c(1, 1, i0), count=c(-1, -1, i['length']))
        rm(z, rv)
        gc()
    }
    nc_sync(output.nc)
    NULL
}

# FIXME: this name is duplicated from CA.R
mk.output.ncdf <- function(file.name, gcm.varname, obs.varname, gcm.template, obs.template, global.attrs=list()) {
    dims <- c(obs.template$var[[obs.varname]]$dim[1:2], gcm.template$var[[gcm.varname]]$dim[3])
    nc <- nc.create.chunked(file.name, gcm.varname, getOption('target.units')[gcm.varname], dims)
    mapply(function(name, value) {
        ncatt_put(nc, varid=0, attname=name, attval=value)
    }, names(global.attrs), global.attrs)
    nc
}

nc_getx <- function(nc) {
    lons <- ncvar_get(nc, 'lon')
    if (max(lons) > 180) {
        lons <- lons - 360
    }
    lons
}

nc_gety <- function(nc) {
    sort(ncvar_get(nc, 'lat'))
}

is.clim.file <- function(obs) {
    "climatology_bnds" %in% names(obs$var) | "climatology_bounds" %in% names(obs$var)
}

#' @title High-level NetCDF wrapper for Climate Imprint (CI)
#'
#' @description CI performs several steps. For the GCM input it
#' calculates daily climate anomalies from a given calibration period
#' (default 1951-2005). These daily GCM anomalies are interpolated to
#' the high-resolution observational grid. These interpolated daily
#' anomalies constitute the "Climate Imprint". If the high resolution
#' gridded observations are daily observations instead of pre-computed
#' monthly climatologies, they are then grouped into months and a climatology
#' is calculated for each month. Finally the observed climatology is
#' added to the GCM-based climate imprint and the final result is
#' saved to output.file.
#'
#' @param gcm.file Filename of GCM simulations
#' @param obs.file Filename of high-res gridded historical observations 
#' (either daily data or monthly climatologies)
#' @param output.file Filename to create (or overwrite) with the climate imprint outputs
#'
#' @examples
#' \dontrun{
#' ci.nc <- tempfile(fileext='.nc')
#' ClimDown::ci.netcdf.wrapper('./tiny_gcm.nc', './tiny_obs.nc', ci.nc)
#' unlink(ci.nc)
#' }
#'
#' @references Hunter, R. D., & Meentemeyer, R. K. (2005). Climatologically aided mapping of daily precipitation and temperature. Journal of Applied Meteorology, 44(10), 1501-1510.
#'
#' Ahmed, K. F., Wang, G., Silander, J., Wilson, A. M., Allen, J. M., Horton, R., & Anyah, R. (2013). Statistical downscaling and bias correction of climate model outputs for climate change impact assessment in the US northeast. Global and Planetary Change, 100, 320-332.
#' @export
ci.netcdf.wrapper <- function(gcm.file, obs.file, output.file) {

    gcm.varname <- getOption('gcm.varname')
    obs.varname <- getOption('obs.varname')
    
    nc.gcm <- nc_open(gcm.file)
    gcm <- CD_ncvar_get(nc.gcm, gcm.varname)
    gcm.lats <- nc_gety(nc.gcm)
    gcm.lons <- nc_getx(nc.gcm)
    gcm.times <- netcdf.calendar(nc.gcm)

    print('Calculating daily anomalies on the GCM')
    cal <- attr(gcm.times, 'cal')
    cstart <- as.PCICt(getOption('calibration.start'), cal=cal)
    cend <- as.PCICt(getOption('calibration.end'), cal=cal)
    anom <- daily.anomalies(gcm, gcm.times, cstart, cend, gcm.varname)
    rm(gcm)

    nc.obs <- nc_open(obs.file)
    obs.lats <- nc_gety(nc.obs)
    obs.lons <- nc_getx(nc.obs)
    obs.times <- netcdf.calendar(nc.obs)

    # Calculate the chunk size
    nt.per.chunk <- optimal.chunk.size(length(obs.lats) * length(obs.lons), getOption('max.GB'))

    print('Check observations file')
    if (is.clim.file(nc.obs)) {
        print('Reading the monthly climatologies from the observations')
        monthly.climatologies <- ncvar_get(nc.obs, obs.varname)
    } else {
        print('Calculating the monthly factor across the observation time series')
        monthly.factor <- factor(as.numeric(format(obs.times, '%m')))
        
        print('Calculating the monthly climatologies for the observations')
        monthly.climatologies <- chunked.factored.running.mean(nc.obs, monthly.factor, obs.varname, nt.per.chunk)   
    }

    print('Creating cache file for the interpolated GCM')
    output.nc <-mk.output.ncdf(output.file, gcm.varname, obs.varname, nc.gcm, nc.obs)
    nc_close(nc.gcm)
    nc_close(nc.obs)

    print('Calculating the monthly factor across the GCM time series')
    gcm.months <- as.integer(factor(as.numeric(format(gcm.times, '%m'))))

    # Write whole time chunks of the output file
    ct <- getOption('nc.chunk.time')
    nt.per.slab <- max(ct, nt.per.chunk - nt.per.chunk %% ct)

    print('Interpolating the GCM daily anomalies to observation grid and adding the monthly climatologies')
    chunked.interpolate.gcm.to.obs(gcm.lats, gcm.lons, obs.lats, obs.lons, anom, output.nc, gcm.varname,
                                   nt.per.slab, clima=monthly.climatologies, months=gcm.months)
    nc_close(output.nc)
}

