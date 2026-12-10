## Stack a list of per-time-step analogue vectors (indices or weights, each
## of length k) into a k x nt matrix
analogue.matrix <- function(x) {
    k <- unique(lengths(x))
    if (length(k) != 1) {
        stop("Every time step must have the same number of analogues")
    }
    matrix(unlist(x, use.names=FALSE), nrow=k)
}

#' @title High-level NetCDF wrapper for Quantile Reranking
#'
#' @description Quantile Reranking is the final, critical step in the
#'     BCCAQ pipeline. Its purpose is this: since Climate Analogues
#'     (CA) gets its high resolution information by using a linear
#'     combination of historical daily time series for the domain as a
#'     whole, it ends up reintroducing some bias. This is because the
#'     quantile mapping bias correction step was performed only at
#'     course resolution (of the GCM). Quantile Reranking fixes this
#'     by re-applying a simple quantile mapping bias correction at
#'     each grid box. The advantage of doing this as a final step is
#'     that the downscaling method retains the primary advantage of
#'     BCCA: high spatial consistency (e.g. when a storm or a heat
#'     wave hits a specific area, it probably also hits neighboring
#'     areas, etc.).
#'
#' @details All input files (save for the analogues_file) should have
#'     the same spatial domain.
#'
#'     The domain is processed in spatial tiles sized by the
#'     \code{max.GB} option. For each tile the observations are read
#'     once, over only the time range the analogues refer to, and the
#'     per-cell computation runs in compiled code using
#'     \code{n.threads} OpenMP threads (see \code{\link{options}}).
#'     Ties among the analogue values are broken at random using
#'     per-cell streams seeded from R's RNG, so results are
#'     reproducible with \code{set.seed()} and independent of the
#'     number of threads.
#'
#' @param qdm.file The output file from the QDM script
#' @param obs.file Filename of high-res gridded historical observations
#' @param analogues Temporal analogues. This is a list of two arrays:
#'     the index values and the fractional weights. Each array is the
#'     length of the number of timesteps by k (typically 30).
#' @param out.file The file to create (or overwrite) with the final NetCDF output
#' @param varname Name of the NetCDF variable to downscale (e.g. 'tasmax')
#'
#' @examples
#' \dontrun{
#' options(
#'     calibration.end=as.POSIXct('1972-12-31', tz='GMT')
#' )
#' ci.file <- tempfile(fileext='.nc')
#' ClimDown::ci.netcdf.wrapper('./tiny_gcm.nc', './tiny_obs.nc', ci.file, 'tasmax')
#' qdm.file <<- tempfile(fileext='.nc')
#' ClimDown::qdm.netcdf.wrapper('./tiny_obs.nc', ci.file, qdm.file, 'tasmax')
#' unlink(ci.file)
#' analogues <<- ClimDown::ca.netcdf.wrapper('./tiny_gcm.nc', './tiny_obs.nc')
#' out.file <- tempfile(fileext='.nc')
#' ClimDown::rerank.netcdf.wrapper(qdm.file, './tiny_obs.nc', analogues, out.file, varname='tasmax')
#' unlink(qdm.file)
#' unlink(out.file)
#' }
#'
#' @references Schefzik, R., Thorarinsdottir, T. L., & Gneiting, T. (2013). Uncertainty quantification in complex simulation models using ensemble copula coupling. Statistical Science, 28(4), 616-640.
#'
#' Wilks, D. S. (2015). Multivariate ensemble Model Output Statistics using empirical copulas. Quarterly Journal of the Royal Meteorological Society, 141(688), 945-952.
#' @export
rerank.netcdf.wrapper <- function(qdm.file, obs.file, analogues, out.file, varname='tasmax') {
    ptm <- proc.time()
    seed <- draw.seed()

    qdm.nc <- nc_open(qdm.file)
    obs.nc <- nc_open(obs.file)

    cat('Creating output file', out.file, '\n')
    out.nc <- nc.create.chunked(out.file, varname, getOption('target.units')[varname],
                                qdm.nc$var[[varname]]$dim)

    nlat <- qdm.nc$dim$lat$len
    nlon <- qdm.nc$dim$lon$len

    qdm.time <- compute.time.stats(qdm.nc)
    nt <- qdm.time$n
    month.group <- as.integer(factor(format(qdm.time$vals, '%Y-%m')))

    # Analogues as k x nt matrices, with the indices relative to the range
    # of observed time steps that they refer to
    idx <- analogue.matrix(analogues$indices[seq_len(nt)])
    w <- analogue.matrix(analogues$weights[seq_len(nt)])
    storage.mode(idx) <- 'integer'
    obs.range <- range(idx, na.rm=TRUE)
    n.obs <- obs.range[2] - obs.range[1] + 1L
    idx <- idx - obs.range[1] + 1L

    # Each cell needs its obs series, its QDM series, the result and copies
    tiles <- spatial.tiles(nlon, nlat, (n.obs + 3 * nt) * 8)
    staged <- stage.obs(obs.nc, varname, obs.range[1], n.obs, length(tiles))

    for (k in seq_along(tiles)) {
        tile <- tiles[[k]]
        print(paste0('Reranking tile ', k, '/', length(tiles),
                     ' (lon ', tile[['x0']], '+', tile[['nx']], ', lat ', tile[['y0']], '+', tile[['ny']], ')'))
        obs <- read.tile(staged$nc, varname, tile, staged$t0, n.obs)
        qdm <- read.tile(qdm.nc, varname, tile, qdm.time$t0, nt, convert=FALSE)

        result <- rerank_tile_cpp(obs, idx, w, qdm, month.group,
                                  is_pr=(varname == 'pr'),
                                  seed=seed,
                                  cell_ids=tile.cell.ids(tile, nlon),
                                  n_threads=getOption('n.threads'))
        rm(obs, qdm)

        write.tile(out.nc, varname, tile, 1, result)
        rm(result)
        gc()
    }

    unstage.obs(staged)
    nc_close(qdm.nc)
    nc_close(obs.nc)
    nc_close(out.nc)

    print('Elapsed time')
    print(proc.time() - ptm)
}
