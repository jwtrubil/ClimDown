// Quantile Delta Mapping kernel: the per-cell work of tQDM()/QDM() in
// R/QDM.R, for a whole spatial tile at once.

#include <Rcpp.h>
#include "climdown.h"

using namespace Rcpp;

namespace {

struct QdmParams {
    bool ratio;
    double trace;
    double jitter_factor;
    int n_tau;  // <= 0 means "sample length", like n.tau=NULL in R
};

struct QdmWork {
    std::vector<double> oc, mc, mp, sorted, tau, q_oc, q_mc, q_mp, jitter;
    std::vector<std::pair<double, double> > pairs;
    cd::LinearFun f_mp, f_mc, f_oc;
};

void sorted_non_na(const std::vector<double>& x, std::vector<double>& out) {
    out.clear();
    for (double v : x) if (!cd::is_na(v)) out.push_back(v);
    std::sort(out.begin(), out.end());
}

void censor_trace(std::vector<double>& x, double trace, cd::Rng& rng) {
    const double eps = DBL_EPSILON;
    for (double& v : x) if (!cd::is_na(v) && v < trace) v = rng.unif(eps, trace);
}

// QDM(o.c, m.c, m.p)$mhat.p, written to out (same length as w.mp)
void qdm_one(QdmWork& w, const QdmParams& p, cd::Rng& rng, std::vector<double>& out) {
    out.assign(w.mp.size(), cd::NA);
    bool all_na = true;
    for (double v : w.mp) if (!cd::is_na(v)) { all_na = false; break; }
    if (all_na) return;

    cd::jitter(w.oc, p.jitter_factor, rng, w.jitter);
    cd::jitter(w.mc, p.jitter_factor, rng, w.jitter);
    cd::jitter(w.mp, p.jitter_factor, rng, w.jitter);
    if (p.ratio) {
        censor_trace(w.oc, p.trace, rng);
        censor_trace(w.mc, p.trace, rng);
        censor_trace(w.mp, p.trace, rng);
    }

    const size_t n = std::max(w.oc.size(), std::max(w.mc.size(), w.mp.size()));
    const int n_tau = p.n_tau > 0 ? p.n_tau : static_cast<int>(n);
    cd::seq_len_out(1.0 / (n + 1), static_cast<double>(n) / (n + 1), n_tau, w.tau);

    sorted_non_na(w.oc, w.sorted);
    cd::quantile6(w.sorted, w.tau, w.q_oc);
    sorted_non_na(w.mc, w.sorted);
    cd::quantile6(w.sorted, w.tau, w.q_mc);
    sorted_non_na(w.mp, w.sorted);
    cd::quantile6(w.sorted, w.tau, w.q_mp);

    w.f_mp.build(w.q_mp, w.tau, w.pairs);  // empirical CDF of m.p
    w.f_mc.build(w.tau, w.q_mc, w.pairs);  // quantile function of m.c
    w.f_oc.build(w.tau, w.q_oc, w.pairs);  // quantile function of o.c

    for (size_t i = 0; i < w.mp.size(); ++i) {
        double v = w.mp[i];
        double tau = w.f_mp(v);
        double m;
        if (p.ratio) {
            double delta = v / w.f_mc(tau);
            m = w.f_oc(tau) * delta;
            if (m < p.trace) m = 0;  // false for NA
        } else {
            double delta = v - w.f_mc(tau);
            m = w.f_oc(tau) + delta;
        }
        out[i] = m;
    }
}

}  // namespace

// oc:          ncells x n_oc observations in the calibration period
// mp:          ncells x n_mp GCM values (whole period)
// oc_group:    length n_oc, 1-based month/season code of each obs time step
// mc_group:    length n_mp, month/season code of each GCM time step inside the
//              calibration period (the m.c subset), NA elsewhere
// mp_group:    length n_mp, 1-based code of the (multi-)year x month/season
//              block each GCM time step belongs to
// mp_to_month: length max(mp_group), the month/season code of each block
// cell_ids:    length ncells, global cell numbers (seed the RNG streams)
// [[Rcpp::export]]
NumericMatrix qdm_tile_cpp(NumericMatrix oc, NumericMatrix mp,
                           IntegerVector oc_group, IntegerVector mc_group,
                           IntegerVector mp_group, IntegerVector mp_to_month,
                           bool ratio, double trace, double jitter_factor, int n_tau,
                           double seed, IntegerVector cell_ids, int n_threads) {
    const int ncells = mp.nrow(), n_oc = oc.ncol(), n_mp = mp.ncol();
    if (oc.nrow() != ncells) stop("oc and mp must have the same number of rows (cells)");
    if (oc_group.size() != n_oc) stop("oc_group must have one entry per obs time step");
    if (mc_group.size() != n_mp || mp_group.size() != n_mp)
        stop("mc_group and mp_group must have one entry per GCM time step");
    if (cell_ids.size() != ncells) stop("cell_ids must have one entry per cell");

    const int n_months = std::max(cd::max_code(oc_group.begin(), n_oc, NA_INTEGER),
                                  cd::max_code(mc_group.begin(), n_mp, NA_INTEGER));
    const int n_blocks = cd::max_code(mp_group.begin(), n_mp, NA_INTEGER);
    if (mp_to_month.size() < n_blocks) stop("mp_to_month is shorter than the number of blocks");

    const std::vector<std::vector<int> > oc_pos =
        cd::group_positions(oc_group.begin(), n_oc, n_months, NA_INTEGER);
    const std::vector<std::vector<int> > mc_pos =
        cd::group_positions(mc_group.begin(), n_mp, n_months, NA_INTEGER);
    const std::vector<std::vector<int> > mp_pos =
        cd::group_positions(mp_group.begin(), n_mp, n_blocks, NA_INTEGER);
    std::vector<int> block_month(n_blocks);
    for (int b = 0; b < n_blocks; ++b) {
        int m = mp_to_month[b];
        block_month[b] = (m == NA_INTEGER || m < 1 || m > n_months) ? -1 : m - 1;
    }

    const QdmParams params = {ratio, trace, jitter_factor, n_tau};
    const uint64_t useed = static_cast<uint64_t>(seed);
    const double* ocp = oc.begin();
    const double* mpp = mp.begin();
    const int* ids = cell_ids.begin();
    NumericMatrix result(ncells, n_mp);
    double* out = result.begin();

#pragma omp parallel num_threads(cd::effective_threads(n_threads))
    {
        QdmWork w;
        std::vector<double> mhat;
#pragma omp for schedule(dynamic, 8)
        for (int c = 0; c < ncells; ++c) {
            // A cell with no obs and no GCM data at all is all NA
            bool any = false;
            for (int t = 0; t < n_oc && !any; ++t) any = !cd::is_na(ocp[c + (size_t)ncells * t]);
            for (int t = 0; t < n_mp && !any; ++t) any = !cd::is_na(mpp[c + (size_t)ncells * t]);
            for (int t = 0; t < n_mp; ++t) out[c + (size_t)ncells * t] = cd::NA;
            if (!any) continue;

            for (int b = 0; b < n_blocks; ++b) {
                const std::vector<int>& P = mp_pos[b];
                const int m = block_month[b];
                if (P.empty() || m < 0) continue;
                w.oc.clear();
                for (int t : oc_pos[m]) w.oc.push_back(ocp[c + (size_t)ncells * t]);
                w.mc.clear();
                for (int t : mc_pos[m]) w.mc.push_back(mpp[c + (size_t)ncells * t]);
                w.mp.clear();
                for (int t : P) w.mp.push_back(mpp[c + (size_t)ncells * t]);

                cd::Rng rng(useed, static_cast<uint64_t>(ids[c]), static_cast<uint64_t>(b));
                qdm_one(w, params, rng, mhat);
                for (size_t i = 0; i < P.size(); ++i) out[c + (size_t)ncells * P[i]] = mhat[i];
            }
        }
    }
    return result;
}
