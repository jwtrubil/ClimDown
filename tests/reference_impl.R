## Reference implementations of the original (pre-Rcpp) algorithms, used by
## the tests to check the compiled kernels and vectorized R code against.
## This file does not match the test file pattern, so RUnit only runs it
## when a test file sources it.

## The original rerank: the analogue application of apply.analogues.netcdf()
## (weighted obs, negative pr products clamped, then summed) followed by the
## per-cell, per-month reorder of the QDM values. Ranks use ties='average'
## without jitter, so callers must use tie-free analogue values.
ref.rerank <- function(obs, idx, w, qdm, group, is.pr) {
    nt <- ncol(qdm)
    ca <- sapply(seq_len(nt), function(t) {
        terms <- sweep(obs[, idx[, t], drop=FALSE], 2, w[, t], '*')
        if (is.pr) terms[!is.na(terms) & terms < 0] <- 0
        rowSums(terms)
    })
    if (is.pr) ca[!is.na(ca) & ca < 0] <- 0
    out <- qdm
    out[] <- NA
    for (g in unique(group)) {
        cols <- which(group == g)
        for (cell in seq_len(nrow(qdm))) {
            r <- rank(ca[cell, cols], ties.method='average')
            out[cell, cols] <- sort(qdm[cell, cols])[r]
        }
    }
    out
}

## The original per-cell QDM loop body of qdm.netcdf.wrapper()
ref.qdm <- function(o.c, m.p, mc.mask, time.factors, ratio, trace, jitter.factor, n.tau) {
    t(sapply(seq_len(nrow(m.p)), function(cell) {
        oc <- o.c[cell, ]
        mp <- m.p[cell, ]
        if (all(is.na(oc), is.na(mp))) {
            rep(NA, length(mp))
        } else {
            suppressWarnings(
                ClimDown:::tQDM(o.c=oc, m.c=mp[mc.mask], m.p=mp,
                                time.factors$oc, time.factors$mc, time.factors$mp,
                                ratio=ratio, trace=trace,
                                jitter.factor=jitter.factor, n.tau=n.tau)
            )
        }
    }))
}

## The original CI climatology: per-cell tapply means over the full series
ref.factored.mean <- function(x, f) {
    aperm(apply(x, 1:2, function(y) tapply(y, f, mean)), c(2, 3, 1))
}
