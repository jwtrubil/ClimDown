#!/usr/bin/env Rscript
## Compare the outputs of two benchmark runs (e.g. baseline vs new code).
##
## Usage: Rscript compare.R <baseline_dir> <new_dir> [vars]
##
## CI is deterministic, so it should match closely. QDM, CA and rerank use
## random numbers, so they are compared statistically; the rerank output is
## also checked against its exact invariant (each cell-month is a
## permutation of the QDM values of that cell-month).

suppressPackageStartupMessages({ library(ncdf4); library(PCICt) })

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) stop('Usage: Rscript compare.R <baseline_dir> <new_dir> [vars]')
base.dir <- args[[1]]
new.dir <- args[[2]]
vars <- strsplit(if (length(args) >= 3) args[[3]] else 'tasmax,pr', ',')[[1]]

read.var <- function(file, v) {
    nc <- nc_open(file)
    on.exit(nc_close(nc))
    x <- ncvar_get(nc, v, collapse_degen=FALSE)
    time <- nc$dim$time
    cal <- ncatt_get(nc, 'time', 'calendar')$value
    origin <- strsplit(time$units, ' ')[[1]][3]
    dates <- as.PCICt(origin, cal=cal) + time$vals * 86400
    list(x=matrix(x, ncol=dim(x)[3]), months=format(dates, '%Y-%m'), moy=as.integer(format(dates, '%m')))
}

status <- function(ok) if (ok) 'PASS' else 'FAIL'
results <- list()
report <- function(var, check, ok, detail) {
    cat(sprintf('[%s] %-7s %-46s %s\n', status(ok), var, check, detail))
    results[[length(results) + 1]] <<- ok
}

## Largest difference between per-cell quantiles, relative to each cell's sd
quantile.gap <- function(a, b, probs=c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)) {
    cells <- which(rowSums(!is.na(a)) > 0)
    cells <- cells[unique(round(seq(1, length(cells), length.out=min(200, length(cells)))))]
    max(sapply(cells, function(i) {
        s <- sd(a[i, ], na.rm=TRUE)
        if (!is.finite(s) || s == 0) s <- 1
        max(abs(quantile(a[i, ], probs, na.rm=TRUE) - quantile(b[i, ], probs, na.rm=TRUE))) / s
    }))
}

## Largest difference between per-cell calendar-month means, relative to sd
monthly.gap <- function(a, b, moy) {
    s <- apply(a, 1, sd, na.rm=TRUE)
    s[!is.finite(s) | s == 0] <- 1
    ma <- t(rowsum(t(a), moy, na.rm=TRUE)) / tabulate(moy)[sort(unique(moy))]
    mb <- t(rowsum(t(b), moy, na.rm=TRUE)) / tabulate(moy)[sort(unique(moy))]
    max(abs(ma - mb) / s, na.rm=TRUE)
}

## Is each cell-month of out a permutation of the same cell-month of qdm?
is.monthly.permutation <- function(out, qdm, months) {
    for (m in unique(months)) {
        cols <- months == m
        a <- out[, cols, drop=FALSE]
        b <- qdm[, cols, drop=FALSE]
        a[is.na(a)] <- -Inf
        b[is.na(b)] <- -Inf
        a <- t(apply(a, 1, sort))
        b <- t(apply(b, 1, sort))
        if (!isTRUE(all.equal(a, b, tolerance=1e-6))) return(FALSE)
    }
    TRUE
}

for (v in vars) {
    f <- function(dir, stage) file.path(dir, sprintf('%s_%s.nc', stage, v))

    ## CI
    a <- read.var(f(base.dir, 'ci'), v)$x
    b <- read.var(f(new.dir, 'ci'), v)$x
    report(v, 'CI: NA mask identical', identical(is.na(a), is.na(b)), '')
    d <- max(abs(a - b), na.rm=TRUE)
    report(v, 'CI: max abs difference < 1e-4', d < 1e-4, sprintf('%.3g', d))
    rm(a, b)

    ## QDM
    qa <- read.var(f(base.dir, 'qdm'), v)
    qb <- read.var(f(new.dir, 'qdm'), v)
    report(v, 'QDM: NA mask identical', identical(is.na(qa$x), is.na(qb$x)), '')
    g <- quantile.gap(qa$x, qb$x)
    report(v, 'QDM: per-cell quantiles within 0.05 sd', g < 0.05, sprintf('max gap %.3g sd', g))
    g <- monthly.gap(qa$x, qb$x, qa$moy)
    report(v, 'QDM: per-cell monthly means within 0.02 sd', g < 0.02, sprintf('max gap %.3g sd', g))

    ## CA
    ca.a <- readRDS(file.path(base.dir, sprintf('analogues_%s.rds', v)))
    ca.b <- readRDS(file.path(new.dir, sprintf('analogues_%s.rds', v)))
    same <- mean(mapply(function(x, y) setequal(x, y), ca.a$indices, ca.b$indices))
    report(v, 'CA: same analogue set on >= 95% of days', same >= 0.95, sprintf('%.1f%% of days', 100 * same))
    w.cor <- mean(mapply(function(ia, wa, ib, wb) {
        if (!setequal(ia, ib)) return(NA)
        cor(wa[order(ia)], wb[order(ib)])
    }, ca.a$indices, ca.a$weights, ca.b$indices, ca.b$weights), na.rm=TRUE)
    report(v, 'CA: weights correlate > 0.99 on those days', w.cor > 0.99, sprintf('mean r = %.4f', w.cor))

    ## Rerank
    ra <- read.var(f(base.dir, 'bccaq'), v)$x
    rb <- read.var(f(new.dir, 'bccaq'), v)$x
    report(v, 'rerank: NA mask identical', identical(is.na(ra), is.na(rb)), '')
    report(v, 'rerank (new): cell-months permute its QDM', is.monthly.permutation(rb, qb$x, qb$months), '')
    report(v, 'rerank (baseline): cell-months permute QDM', is.monthly.permutation(ra, qa$x, qa$months), '')
    g <- quantile.gap(ra, rb)
    report(v, 'rerank: per-cell quantiles within 0.05 sd', g < 0.05, sprintf('max gap %.3g sd', g))
    ## Daily rank agreement shows the analogues order days the same way
    cells <- which(rowSums(!is.na(ra)) > 0)
    cells <- cells[unique(round(seq(1, length(cells), length.out=min(100, length(cells)))))]
    r.cor <- median(sapply(cells, function(i) cor(ra[i, ], rb[i, ], method='spearman', use='complete.obs')))
    report(v, 'rerank: median per-cell daily rank corr > 0.9', r.cor > 0.9, sprintf('%.4f', r.cor))
    rm(qa, qb, ra, rb)
}

n.fail <- sum(!unlist(results))
cat(sprintf('\n%d checks, %d failed\n', length(results), n.fail))
quit(status=if (n.fail > 0) 1 else 0)
