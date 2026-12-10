// Quantile reranking kernel: applies the constructed analogues to the
// observations and reorders the QDM values of every cell within each month
// to follow the ranks of the analogue values (R/rerank.R).

#include <Rcpp.h>
#include "climdown.h"

using namespace Rcpp;

namespace {

struct Ranked {
    double value;
    uint64_t key;  // random tie breaker
    int pos;
};

}  // namespace

// obs:      ncells x n_obs observations (the time range the analogues refer to)
// idx:      k x nt analogue time indices, 1-based columns of obs
// w:        k x nt analogue weights
// qdm:      ncells x nt QDM output for the same cells
// group:    length nt, 1-based month code of each time step
// is_pr:    clamp negative weighted analogue terms and sums to zero
// cell_ids: length ncells, global cell numbers (seed the RNG streams)
// [[Rcpp::export]]
NumericMatrix rerank_tile_cpp(NumericMatrix obs, IntegerMatrix idx, NumericMatrix w,
                              NumericMatrix qdm, IntegerVector group, bool is_pr,
                              double seed, IntegerVector cell_ids, int n_threads) {
    const int ncells = qdm.nrow(), nt = qdm.ncol(), k = idx.nrow(), n_obs = obs.ncol();
    if (obs.nrow() != ncells) stop("obs and qdm must have the same number of rows (cells)");
    if (idx.ncol() != nt || w.ncol() != nt || w.nrow() != k)
        stop("idx and w must be k x nt, matching the columns of qdm");
    if (group.size() != nt) stop("group must have one entry per time step");
    if (cell_ids.size() != ncells) stop("cell_ids must have one entry per cell");
    for (int i = 0; i < k * nt; ++i) {
        int j = idx[i];
        if (j != NA_INTEGER && (j < 1 || j > n_obs)) stop("analogue index out of range of obs");
    }

    const int n_groups = cd::max_code(group.begin(), nt, NA_INTEGER);
    const std::vector<std::vector<int> > pos =
        cd::group_positions(group.begin(), nt, n_groups, NA_INTEGER);

    const uint64_t useed = static_cast<uint64_t>(seed);
    const double* op = obs.begin();
    const int* ip = idx.begin();
    const double* wp = w.begin();
    const double* qp = qdm.begin();
    const int* ids = cell_ids.begin();
    NumericMatrix result(ncells, nt);
    double* out = result.begin();
    std::fill(out, out + (size_t)ncells * nt, cd::NA);

#pragma omp parallel num_threads(cd::effective_threads(n_threads))
    {
        std::vector<double> ca(nt), sorted_q;
        std::vector<Ranked> ranked;
        std::vector<int> na_pos;
#pragma omp for schedule(dynamic, 16)
        for (int c = 0; c < ncells; ++c) {
            // Constructed analogue: sum_k w[k, t] * obs[c, idx[k, t]].
            // As in the original code, negative pr terms are set to zero
            // before summing and NA anywhere makes the sum NA.
            for (int t = 0; t < nt; ++t) {
                double s = 0;
                for (int j = 0; j < k; ++j) {
                    int col = ip[j + (size_t)k * t];
                    double term = (col == NA_INTEGER)
                        ? cd::NA
                        : wp[j + (size_t)k * t] * op[c + (size_t)ncells * (col - 1)];
                    if (is_pr && term < 0) term = 0;
                    s += term;
                }
                if (is_pr && s < 0) s = 0;
                ca[t] = s;
            }

            for (int g = 0; g < n_groups; ++g) {
                const std::vector<int>& P = pos[g];
                if (P.empty()) continue;
                cd::Rng rng(useed, static_cast<uint64_t>(ids[c]), static_cast<uint64_t>(g));

                // Rank the analogue values (NA last, in time order), breaking
                // exact ties at random. This matches rank(jitter(ca)), because
                // jitter() is too small to reorder values that differ.
                ranked.clear();
                na_pos.clear();
                for (int t : P) {
                    if (cd::is_na(ca[t])) na_pos.push_back(t);
                    else ranked.push_back(Ranked{ca[t], rng.next(), t});
                }
                std::sort(ranked.begin(), ranked.end(), [](const Ranked& a, const Ranked& b) {
                    return a.value < b.value || (a.value == b.value && a.key < b.key);
                });

                // sort() drops NA, so any rank past the non-NA QDM values is NA
                sorted_q.clear();
                for (int t : P) {
                    double q = qp[c + (size_t)ncells * t];
                    if (!cd::is_na(q)) sorted_q.push_back(q);
                }
                std::sort(sorted_q.begin(), sorted_q.end());

                size_t r = 0;
                for (const Ranked& e : ranked) {
                    out[c + (size_t)ncells * e.pos] = r < sorted_q.size() ? sorted_q[r] : cd::NA;
                    ++r;
                }
                for (int t : na_pos) {
                    out[c + (size_t)ncells * t] = r < sorted_q.size() ? sorted_q[r] : cd::NA;
                    ++r;
                }
            }
        }
    }
    return result;
}
