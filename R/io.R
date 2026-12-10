positive_pr <- function(x, varid) {
    if (varid == 'pr') {
        x[x < 0] <- 0
    }
    x
}

CD_ncvar_get <- function(nc, varid=NA, start=NA, count=NA, verbose=FALSE,
                         signedbyte=TRUE, source.units=NULL) {
    x <- ncvar_get(nc, varid, start, count, verbose, signedbyte, collapse_degen=FALSE)
    if (getOption('check.neg.precip')) {
        x <- positive_pr(x, varid)
    }
    if (getOption('check.units')) {
        if (is.null(source.units)) {
            source.units <- ncatt_get(nc, varid, 'units')$value
        }
        ud.convert(x, source.units, getOption('target.units')[varid])
    } else {
        x
    }
}

## A seed for the compiled kernels' RNG streams, drawn from R's RNG so that
## set.seed() makes a whole run reproducible
draw.seed <- function() {
    as.numeric(sample.int(.Machine$integer.max, 1))
}

## Chunk shape for a (lon, lat, time) variable written by ClimDown
nc.chunk.dims <- function(nx, ny, nt) {
    cxy <- getOption('nc.chunk.xy')
    c(min(nx, cxy), min(ny, cxy), min(nt, getOption('nc.chunk.time')))
}

## Create a netCDF4 file holding one (lon, lat, time) variable, chunked so
## that both spatial tiles over all time and time slabs over all space can be
## read and written in whole chunks
nc.create.chunked <- function(file.name, varname, units, dims) {
    lens <- sapply(dims, function(d) d$len)
    var <- ncvar_def(varname, units, dims, NA, chunksizes=nc.chunk.dims(lens[1], lens[2], lens[3]))
    nc_create(file.name, var, force_v4=TRUE)
}

## Time slabs (all space, some time steps) that fit in max.GB and are
## aligned to the time chunk length
slab.indices <- function(nt, ncells, max.GB=getOption('max.GB')) {
    ct <- getOption('nc.chunk.time')
    size <- optimal.chunk.size(ncells, max.GB)
    size <- max(ct, size - size %% ct)
    chunk.indices(nt, size)
}

## Spatial tiles (some cells, all time) that fit in max.GB, given the bytes
## needed per cell, aligned to the spatial chunk size. Full-width bands of
## rows are preferred; rows are split only if a single band of chunk rows is
## too large. A tile is never smaller than one chunk, which may exceed max.GB
## for very long time series.
spatial.tiles <- function(nx, ny, bytes.per.cell, max.GB=getOption('max.GB')) {
    cxy <- getOption('nc.chunk.xy')
    budget <- max(1, floor(max.GB * 2^30 / bytes.per.cell))
    cx <- min(nx, cxy)
    cy <- min(ny, cxy)
    if (budget >= nx * cy) {
        tx <- nx
        ty <- min(ny, max(cy, floor(budget / nx / cy) * cy))
    } else {
        ty <- cy
        tx <- min(nx, max(cx, floor(budget / ty / cx) * cx))
    }
    tiles <- list()
    for (y0 in seq(1, ny, by=ty)) {
        for (x0 in seq(1, nx, by=tx)) {
            tiles[[length(tiles) + 1]] <- c(x0=x0, nx=min(tx, nx - x0 + 1),
                                            y0=y0, ny=min(ty, ny - y0 + 1))
        }
    }
    tiles
}

## Global cell numbers (1-based, lon varying fastest) of the cells in a tile,
## in the order the tile's cells are stored. These seed the per-cell RNG
## streams, so results do not depend on the tiling.
tile.cell.ids <- function(tile, nx.total) {
    x <- seq(tile[['x0']], length.out=tile[['nx']])
    y <- seq(tile[['y0']], length.out=tile[['ny']])
    as.integer(outer(x, (y - 1) * nx.total, '+'))
}

## Read a tile over n time steps starting at t0 as a (cells x time) matrix
read.tile <- function(nc, varname, tile, t0, n, convert=TRUE) {
    start <- unname(c(tile[['x0']], tile[['y0']], t0))
    count <- unname(c(tile[['nx']], tile[['ny']], n))
    x <- if (convert) {
        CD_ncvar_get(nc, varid=varname, start=start, count=count)
    } else {
        ncvar_get(nc, varid=varname, start=start, count=count, collapse_degen=FALSE)
    }
    dim(x) <- c(tile[['nx']] * tile[['ny']], n)
    x
}

## Write a (cells x time) matrix to a tile, starting at time step t0
write.tile <- function(nc, varname, tile, t0, x) {
    n <- ncol(x)
    dim(x) <- c(tile[['nx']], tile[['ny']], n)
    ncvar_put(nc, varid=varname, vals=x,
              start=unname(c(tile[['x0']], tile[['y0']], t0)),
              count=unname(c(tile[['nx']], tile[['ny']], n)))
}

## Copy time steps t0..t0+n-1 of a (lon, lat, time) variable into a temporary
## netCDF4 file chunked for tile access, reading the source in time slabs
## (which is efficient for any common source layout). Values are converted
## to the target units and checked for negative precipitation on the way, as
## CD_ncvar_get() does.
##
## Returns list(nc=<open staged file>, t0=1, file=<path>), or the source
## itself (list(nc=nc, t0=t0, file=NULL)) when staging is off or not useful.
stage.obs <- function(nc, varname, t0, n, n.tiles) {
    if (!isTRUE(getOption('stage.obs')) || n.tiles <= 1) {
        return(list(nc=nc, t0=t0, file=NULL))
    }
    dims <- nc$var[[varname]]$dim
    tdim <- dims[[3]]
    staged.time <- ncdim_def(tdim$name, tdim$units, tdim$vals[t0:(t0 + n - 1)])
    file <- tempfile('climdown_obs_', fileext='.nc')
    print(paste('Staging', n, 'observation time steps in', file))
    out <- nc.create.chunked(file, varname, unname(getOption('target.units')[varname]),
                             list(dims[[1]], dims[[2]], staged.time))
    ncells <- dims[[1]]$len * dims[[2]]$len
    for (s in slab.indices(n, ncells)) {
        x <- CD_ncvar_get(nc, varid=varname, start=c(1, 1, t0 + s[['start']] - 1),
                          count=c(-1, -1, s[['length']]))
        ncvar_put(out, varid=varname, vals=x, start=c(1, 1, s[['start']]),
                  count=c(-1, -1, s[['length']]))
        rm(x)
    }
    nc_close(out)
    list(nc=nc_open(file), t0=1, file=file)
}

unstage.obs <- function(staged) {
    if (!is.null(staged$file)) {
        nc_close(staged$nc)
        unlink(staged$file)
    }
}
