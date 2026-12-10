## Checks of the compiled kernels and tiling helpers against the original R
## implementations in reference_impl.R

source('reference_impl.R')

## Synthetic inputs for the QDM kernel: ncells cells, obs for 1971-1980
## (gregorian), GCM 1961-2020 (365_day), with an all-NA cell and a few NAs
qdm.inputs <- function(ncells=5, ratio=FALSE, seasonal=FALSE) {
    obs.dates <- PCICt::as.PCICt('1971-01-01', cal='gregorian') + 86400 * (0:3652)
    gcm.dates <- PCICt::as.PCICt('1961-01-01', cal='365_day') + 86400 * (0:(60 * 365 - 1))
    cstart <- PCICt::as.PCICt('1971-01-01', cal='365_day')
    cend <- PCICt::as.PCICt('1980-12-31', cal='365_day')
    mc.mask <- gcm.dates > cstart & gcm.dates < cend
    tf <- ClimDown:::mk.factor.set(obs.dates, gcm.dates[mc.mask], gcm.dates,
                                   multiyear=TRUE, seasonal=seasonal,
                                   n.multiyear=30, expand.multiyear=TRUE)
    gen <- if (ratio) function(n) rgamma(n, 2, 1) + 0.01 else function(n) rnorm(n, 10, 5)
    o.c <- matrix(gen(ncells * length(obs.dates)), ncells)
    m.p <- matrix(gen(ncells * length(gcm.dates)) * 1.1 + 0.5, ncells)
    o.c[2, ] <- NA
    m.p[2, ] <- NA
    o.c[3, c(5, 50, 500)] <- NA
    m.p[4, c(7, 70, 700, 7000)] <- NA
    list(o.c=o.c, m.p=m.p, mc.mask=mc.mask, tf=tf,
         codes=ClimDown:::qdm.group.codes(tf, mc.mask))
}

run.qdm.kernel <- function(x, ratio, trace, jitter.factor, n.tau, seed=1, threads=1) {
    ClimDown:::qdm_tile_cpp(x$o.c, x$m.p, x$codes$oc, x$codes$mc, x$codes$mp,
                            x$codes$mp.to.month, ratio, trace, jitter.factor,
                            if (is.null(n.tau)) 0L else as.integer(n.tau),
                            seed, seq_len(nrow(x$m.p)), threads)
}

test.qdm.kernel.matches.R.additive <- function() {
    set.seed(10)
    x <- qdm.inputs()
    for (n.tau in list(101, NULL)) {
        expected <- ref.qdm(x$o.c, x$m.p, x$mc.mask, x$tf, FALSE, 0.005, 0, n.tau)
        actual <- run.qdm.kernel(x, FALSE, 0.005, 0, n.tau)
        checkEquals(expected, actual, tolerance=1e-10)
    }
}

test.qdm.kernel.matches.R.ratio.seasonal <- function() {
    ## All values above trace, so the R code draws no random numbers
    set.seed(11)
    x <- qdm.inputs(ratio=TRUE, seasonal=TRUE)
    expected <- ref.qdm(x$o.c, x$m.p, x$mc.mask, x$tf, TRUE, 0.005, 0, 1001)
    actual <- run.qdm.kernel(x, TRUE, 0.005, 0, 1001)
    checkEquals(expected, actual, tolerance=1e-10)
}

test.qdm.kernel.jitter.is.small.and.deterministic <- function() {
    set.seed(12)
    x <- qdm.inputs(ratio=TRUE, seasonal=TRUE)
    x$o.c[x$o.c < 0.5] <- 0  # values below trace exercise the censoring
    x$m.p[x$m.p < 0.5] <- 0
    a <- run.qdm.kernel(x, TRUE, 0.005, 0.01, 1001, seed=5, threads=1)
    b <- run.qdm.kernel(x, TRUE, 0.005, 0.01, 1001, seed=5, threads=4)
    c <- run.qdm.kernel(x, TRUE, 0.005, 0.01, 1001, seed=6, threads=1)
    checkIdentical(a, b)
    checkTrue(!identical(a, c))
    checkTrue(all(is.na(a[2, ])))
    checkEquals(is.na(a), is.na(x$m.p))
    ## Same distribution as the R implementation (which uses R's RNG)
    set.seed(13)
    r <- ref.qdm(x$o.c, x$m.p, x$mc.mask, x$tf, TRUE, 0.005, 0.01, 1001)
    for (cell in c(1, 3, 4, 5)) {
        checkEquals(quantile(r[cell, ], 1:19 / 20, na.rm=TRUE),
                    quantile(a[cell, ], 1:19 / 20, na.rm=TRUE), tolerance=0.02)
    }
}

## Synthetic inputs for the rerank kernel
rerank.inputs <- function(ncells=7, nobs=300, nt=400, k=5, integer.obs=FALSE) {
    obs <- matrix(if (integer.obs) sample(0:3, ncells * nobs, TRUE) else rnorm(ncells * nobs),
                  ncells, nobs)
    idx <- matrix(sample.int(nobs, k * nt, TRUE), k, nt)
    w <- matrix(runif(k * nt, -0.2, 1), k, nt)
    qdm <- matrix(rnorm(ncells * nt), ncells, nt)
    group <- rep(seq_len(ceiling(nt / 30)), each=30)[seq_len(nt)]
    obs[2, ] <- NA                  # an ocean cell
    qdm[2, ] <- NA
    qdm[3, c(4, 40, 41)] <- NA      # missing QDM values
    obs[4, idx[1, 10]] <- NA        # a missing obs value used by an analogue
    list(obs=obs, idx=idx, w=w, qdm=qdm, group=group)
}

run.rerank.kernel <- function(x, is.pr, seed=1, threads=1) {
    storage.mode(x$idx) <- 'integer'
    ClimDown:::rerank_tile_cpp(x$obs, x$idx, x$w, x$qdm, as.integer(x$group), is.pr,
                               seed, seq_len(nrow(x$qdm)), threads)
}

test.rerank.kernel.matches.R <- function() {
    set.seed(20)
    x <- rerank.inputs()
    checkEquals(ref.rerank(x$obs, x$idx, x$w, x$qdm, x$group, FALSE),
                run.rerank.kernel(x, FALSE))
    x$obs <- abs(x$obs)
    checkEquals(ref.rerank(x$obs, x$idx, x$w, x$qdm, x$group, TRUE),
                run.rerank.kernel(x, TRUE))
}

test.rerank.kernel.ties.permute.and.are.deterministic <- function() {
    set.seed(21)
    x <- rerank.inputs(integer.obs=TRUE)
    x$qdm[3, ] <- rnorm(ncol(x$qdm))  # no missing QDM values in this test
    a <- run.rerank.kernel(x, TRUE, seed=3, threads=1)
    b <- run.rerank.kernel(x, TRUE, seed=3, threads=4)
    checkIdentical(a, b)
    checkTrue(!identical(a, run.rerank.kernel(x, TRUE, seed=4, threads=1)))
    ## Every cell-month of the output is a permutation of the QDM values
    for (cell in c(1, 3, 5, 6, 7)) {
        for (g in unique(x$group)) {
            cols <- x$group == g
            checkEquals(sort(x$qdm[cell, cols]), sort(a[cell, cols]))
        }
    }
}

test.spatial.tiles.cover.domain.once <- function() {
    op <- options(nc.chunk.xy=4)
    on.exit(options(op))
    for (bytes in c(1e3, 2^30 / 50, 2^30 / 7, 2^30)) {
        tiles <- ClimDown:::spatial.tiles(13, 9, bytes, max.GB=1)
        ids <- unlist(lapply(tiles, ClimDown:::tile.cell.ids, nx.total=13))
        checkEquals(sort(ids), 1:(13 * 9))
    }
    ## Tiles are aligned to the chunk size
    tiles <- ClimDown:::spatial.tiles(13, 9, 2^30 / 7, max.GB=1)
    checkTrue(all(sapply(tiles, function(t) (t[['x0']] - 1) %% 4 == 0 && (t[['y0']] - 1) %% 4 == 0)))
}

test.bilinear.weights.match.interp.surface <- function() {
    set.seed(30)
    gx <- c(0, 1.5, 3, 4.5)
    gy <- c(10, 11, 12)
    z <- array(rnorm(4 * 3 * 5), c(4, 3, 5))
    grid <- ClimDown:::xy.grid(seq(10, 12, length.out=5), seq(0, 4.5, length.out=7))
    dst <- matrix(c(grid$x, grid$y), ncol=2)
    expected <- sapply(1:5, function(t) fields::interp.surface(list(x=gx, y=gy, z=z[, , t]), dst))
    wts <- ClimDown:::bilinear.weights(gx, gy, dst)
    checkIdentical(expected, ClimDown:::apply.bilinear(wts, matrix(z, ncol=5)))
}

test.aggregate.obs.matches.tapply <- function() {
    set.seed(31)
    op <- options(trimmed.mean=0)
    on.exit(options(op))
    obs <- array(rnorm(6 * 4 * 9), c(6, 4, 9))
    obs[1:2, 1:2, ] <- NA          # a coarse cell with no obs at all
    obs[5, 3, c(2, 4)] <- NA       # scattered missing values
    xi <- matrix(rep(1:3, each=2), 6, 4)
    yi <- matrix(rep(1:2, each=2), 6, 4, byrow=TRUE)
    cell.number <- xi * max(yi) + yi
    cell.factor <- factor(cell.number, unique(as.vector(cell.number)))
    expected <- unname(apply(obs, 3, function(x) tapply(x, cell.factor, mean, na.rm=TRUE)))
    checkEquals(expected, ClimDown:::aggregate_obs(cell.factor, obs))
}

test.chunked.factored.running.mean.with.na <- function() {
    set.seed(32)
    x <- array(rnorm(3 * 2 * 40), c(3, 2, 40))
    x[1, 1, 5] <- NA
    dims <- list(ncdim_def('x', '', 1:3), ncdim_def('y', '', 1:2), ncdim_def('t', '', 1:40))
    var <- ncvar_def('tasmax', 'degC', dims)
    file <- tempfile(fileext='.nc')
    nc <- nc_create(file, var)
    ncvar_put(nc, 'tasmax', x)
    f <- factor(rep(1:4, length.out=40))
    x <- ncvar_get(nc, "tasmax")  # as stored (float precision)
    rv <- ClimDown:::chunked.factored.running.mean(nc, f, 'tasmax', nt.per.chunk=7)
    nc_close(nc)
    unlink(file)
    checkEquals(unname(ref.factored.mean(x, f)), rv)
}
