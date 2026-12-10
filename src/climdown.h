// Shared helpers for the ClimDown compiled kernels.
//
// Nothing in here touches the R API, so all of it is safe to call from
// inside OpenMP parallel regions.

#ifndef CLIMDOWN_H
#define CLIMDOWN_H

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cd {

const double NA = std::numeric_limits<double>::quiet_NaN();

inline bool is_na(double x) { return std::isnan(x); }

// ---------------------------------------------------------------------------
// Random numbers
//
// Every (seed, cell, group) triple gets its own xoshiro256** stream whose
// state is derived with splitmix64. Results therefore depend only on the
// base seed and on the global cell number, never on how cells are assigned
// to threads or tiles.
// ---------------------------------------------------------------------------

inline uint64_t mix64(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

class Rng {
public:
    Rng(uint64_t seed, uint64_t a, uint64_t b) {
        uint64_t x = mix64(seed + 0x9e3779b97f4a7c15ULL);
        x = mix64(x ^ mix64(a + 0x632be59bd9b4e019ULL));
        x = mix64(x ^ mix64(b + 0x85157af5d7a6e1b5ULL));
        for (int i = 0; i < 4; ++i) {
            x += 0x9e3779b97f4a7c15ULL;
            s_[i] = mix64(x);
        }
    }

    uint64_t next() {
        const uint64_t result = rotl(s_[1] * 5, 7) * 9;
        const uint64_t t = s_[1] << 17;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotl(s_[3], 45);
        return result;
    }

    // Uniform on [0, 1)
    double unif01() { return (next() >> 11) * 0x1.0p-53; }

    double unif(double a, double b) { return a + (b - a) * unif01(); }

private:
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t s_[4];
};

// ---------------------------------------------------------------------------
// Re-implementations of the R functions used by QDM
// ---------------------------------------------------------------------------

// R's round(x, digits), up to R's careful handling of representation error
inline double round_digits(double x, double digits) {
    double p = std::pow(10.0, digits);
    return std::nearbyint(x * p) / p;
}

// R's jitter(x, factor) with amount=NULL, drawing from rng instead of R's RNG.
// `work` is scratch space.
inline void jitter(std::vector<double>& x, double factor, Rng& rng,
                   std::vector<double>& work) {
    if (x.empty() || factor == 0) return;
    work.clear();
    for (double v : x) if (std::isfinite(v)) work.push_back(v);
    if (work.empty()) return;  // R would signal an error here
    double r0 = *std::min_element(work.begin(), work.end());
    double r1 = *std::max_element(work.begin(), work.end());
    double z = r1 - r0;
    if (z == 0) z = std::fabs(r0);
    if (z == 0) z = 1;
    double digits = 3 - std::floor(std::log10(z));
    for (double& v : work) v = round_digits(v, digits);
    std::sort(work.begin(), work.end());
    work.erase(std::unique(work.begin(), work.end()), work.end());
    double d;
    if (work.size() > 1) {
        d = std::numeric_limits<double>::infinity();
        for (size_t i = 1; i < work.size(); ++i) d = std::min(d, work[i] - work[i - 1]);
    } else {
        d = (work[0] != 0) ? work[0] / 10 : z / 10;
    }
    double amount = factor / 5 * std::fabs(d);
    for (double& v : x) v += amount * rng.unif(-1, 1);
}

// seq(from, to, length.out=n) with R's exact endpoint handling
inline void seq_len_out(double from, double to, int n, std::vector<double>& out) {
    out.resize(n);
    if (n == 0) return;
    if (n == 1) { out[0] = from; return; }
    if (n == 2) { out[0] = from; out[1] = to; return; }
    if (from == to) { std::fill(out.begin(), out.end(), from); return; }
    double by = (to - from) / (n - 1);
    out[0] = from;
    for (int i = 1; i < n - 1; ++i) out[i] = from + i * by;
    out[n - 1] = to;
}

// quantile(x, probs, type=6, na.rm=TRUE) given the sorted non-NA values of x
inline void quantile6(const std::vector<double>& s, const std::vector<double>& probs,
                      std::vector<double>& out) {
    out.resize(probs.size());
    const long n = static_cast<long>(s.size());
    if (n == 0) { std::fill(out.begin(), out.end(), NA); return; }
    const double fuzz = 4 * DBL_EPSILON;
    for (size_t i = 0; i < probs.size(); ++i) {
        double p = std::max(0.0, std::min(1.0, probs[i]));
        double nppm = p * (n + 1);
        double j = std::floor(nppm * (1 + fuzz));
        double h = nppm - j;
        if (std::fabs(h) < fuzz) h = 0;
        long jl = static_cast<long>(j);
        // R pads x as c(x[1], x[1], x, x[n], x[n]) and reads x[j+2], x[j+3]
        double lo = s[std::max(0L, std::min(n - 1, jl - 1))];
        double hi = s[std::max(0L, std::min(n - 1, jl))];
        double q = lo;
        if (h == 1) {
            q = hi;
        } else if (h > 0 && h < 1 && lo != hi) {
            q = (1 - h) * lo + h * hi;
        }
        out[i] = q;
    }
}

// A piecewise linear function as approx() sees it after regularize.values():
// NA pairs dropped, sorted by x, tied x collapsed to the mean of their y.
struct LinearFun {
    std::vector<double> x, y;

    void build(const std::vector<double>& xs, const std::vector<double>& ys,
               std::vector<std::pair<double, double> >& work) {
        work.clear();
        for (size_t i = 0; i < xs.size(); ++i) {
            if (!is_na(xs[i]) && !is_na(ys[i])) work.push_back(std::make_pair(xs[i], ys[i]));
        }
        std::stable_sort(work.begin(), work.end(),
                         [](const std::pair<double, double>& a, const std::pair<double, double>& b) {
                             return a.first < b.first;
                         });
        x.clear();
        y.clear();
        size_t i = 0;
        while (i < work.size()) {
            size_t j = i;
            double sum = 0;
            while (j < work.size() && work[j].first == work[i].first) sum += work[j++].second;
            x.push_back(work[i].first);
            y.push_back(sum / (j - i));
            i = j;
        }
    }

    // approx(x, y, xout=v, rule=2)$y
    double operator()(double v) const {
        if (is_na(v)) return v;
        const size_t n = x.size();
        if (n == 0) return NA;
        if (n == 1) return y[0];  // R would signal an error here
        if (v < x[0]) return y[0];
        if (v > x[n - 1]) return y[n - 1];
        size_t i = 0, j = n - 1;
        while (i < j - 1) {
            size_t ij = (i + j) / 2;
            if (v < x[ij]) j = ij; else i = ij;
        }
        if (v == x[j]) return y[j];
        if (v == x[i]) return y[i];
        return y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]));
    }
};

// Positions 0..n-1 grouped by a 1-based group code (NA / <1 codes are skipped)
inline std::vector<std::vector<int> > group_positions(const int* code, int n, int n_groups,
                                                      int na_int) {
    std::vector<std::vector<int> > pos(n_groups);
    for (int i = 0; i < n; ++i) {
        int c = code[i];
        if (c == na_int || c < 1 || c > n_groups) continue;
        pos[c - 1].push_back(i);
    }
    return pos;
}

inline int max_code(const int* code, int n, int na_int) {
    int m = 0;
    for (int i = 0; i < n; ++i) if (code[i] != na_int && code[i] > m) m = code[i];
    return m;
}

inline int effective_threads(int n_threads) {
#ifdef _OPENMP
    return std::max(1, n_threads);
#else
    (void)n_threads;
    return 1;
#endif
}

}  // namespace cd

#endif
