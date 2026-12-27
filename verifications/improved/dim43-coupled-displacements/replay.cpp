// Exact integral contact list and final checks. The floating-point search
// between these steps supplies guesses only.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <omp.h>
#include <utility>
#include <vector>
using namespace std;

using Link = pair<int, int>;
static vector<Link> links;

// Input rows are bounded by 1000 in absolute value.
inline int product(const int16_t *a, const int16_t *b) {
    int s = 0;
#pragma omp simd reduction(+ : s)
    for (int k = 0; k < 40; ++k)
        s += int(a[k]) * int(b[k]);
    return s;
}

// Rows [0,m) move, [m,old) are fixed from the parent, [old,n) are new.
// A job gives two ranges (a subrange on the left), the first unsafe
// integral product and a flag for comparisons inside one family.
extern "C" int prepare(int n, int m, int old, int count, const int *jobs, const int16_t *forms,
                       const int16_t *x, int *take, int *ids, int workers) {
    vector<vector<Link>> lists(count);
#pragma omp parallel for schedule(dynamic) num_threads(workers)
    for (int t = 0; t < count; ++t) {
        const int *q = jobs + 6 * t;
        for (int i = q[0]; i < q[1]; ++i) {
            for (int j = q[5] ? i + 1 : q[2]; j < q[3]; ++j) {
                if (product(forms + 40 * i, x + 40 * j) >= q[4])
                    lists[t].emplace_back(i, j);
            }
        }
    }

    // With two fixed endpoints, an unsafe pair is an actual conflict.
    // Always retain the new families and discard only old fixed rows.
    fill(take, take + n, 1);
    for (const auto &list : lists) {
        for (auto [i, j] : list) {
            if (i < m)
                continue;
            if (i >= old || j < old)
                return -1;
            take[i] = 0;
        }
    }

    // Compact the index space. Keep the order within each of the three sets.
    vector<int> used(n, 0), index(n);
    fill(used.begin(), used.begin() + m, 1);
    for (const auto &list : lists)
        for (auto [i, j] : list)
            if (i < m && take[j])
                used[j] = 1;
    int size = 0;
    for (int i = 0; i < n; ++i) {
        if (used[i]) {
            index[i] = size;
            ids[size++] = i;
        }
    }
    links.clear();
    for (const auto &list : lists)
        for (auto [i, j] : list)
            if (i < m && take[j])
                links.emplace_back(i, index[j]);
    if (links.size() > 2000000000)
        return -2;
    sort(links.begin(), links.end());
    return size;
}

extern "C" int check(const int64_t *forms, const int64_t *rays, const int64_t *roots, int workers) {
    int bad = 0;
#pragma omp parallel for reduction(+ : bad) num_threads(workers)
    for (int e = 0; e < int(links.size()); ++e) {
        auto [i, j] = links[e];
        __int128 z = 0;
        for (int k = 0; k < 43; ++k)
            z += __int128(forms[43 * i + k]) * rays[43 * j + k];
        if (2 * z > __int128(roots[i]) * roots[j])
            ++bad;
    }
    return bad ? -bad : int(links.size());
}

// Numerical proposal only. The last coordinate in each Row is zero padding.
struct Row {
    double x[44];
};
inline double dot(const Row &x, const Row &y) {
    double s = 0.;
#pragma omp simd reduction(+ : s)
    for (int k = 0; k < 44; k++)
        s += x.x[k] * y.x[k];
    return s;
}
inline void ax(Row &d, const Row &x, const Row &y, double step, double a) {
#pragma omp simd
    for (int k = 0; k < 44; k++)
        d.x[k] -= step * (y.x[k] - a * x.x[k]);
}
struct Edge {
    int i, j;
    double m, c;
};
struct Bin {
    vector<Edge> edges;
    vector<int> active;
};
extern "C" void project(int nm, int old, const Row *Y, Row *V, int nt) {
    const double eps = 2.e-7, cap = .00199, omega = 1.34;
    const int pre = 50, steps = 280;
    // The round-robin schedule pairs blocks so that concurrent updates have
    // disjoint sets of moving endpoints. Put fixed neighbors on the diagonal.
    const int K = 80;
    vector<Bin> b(K * K);
    auto part = [&](int i) { return (int)((long long)i * K / nm); };
    vector<vector<int>> sched(1);
    for (int i = 0; i < K; i++)
        sched[0].push_back(i * K + i);
    for (int i = 0; i < K - 1; i++) {
        vector<int> p;
        p.push_back(i * K + K - 1);
        for (int j = 1; j < K / 2; j++) {
            int a = (i + j) % (K - 1), q = (i + K - 1 - j) % (K - 1);
            if (a > q)
                swap(a, q);
            p.push_back(a * K + q);
        }
        sched.push_back(p);
    }
    for (auto [i, j] : links) {
        int p = part(i), q = j < nm ? part(j) : p;
        auto &g = b[p * K + q];
        if (j >= old)
            g.active.push_back(g.edges.size());
        g.edges.push_back({i, j, 0., dot(Y[i], Y[j])});
    }
    double mx = 0.;
    bool done = false;
#pragma omp parallel num_threads(nt)
    {
        for (int it = 0; it < steps; it++) {
            bool sweep = (it < 4 || it % 10 == 0 || it == steps - 1);
            for (auto &batch : sched) {
                int k = batch.size();
#pragma omp for schedule(dynamic, 1)
                for (int t = 0; t < k; t++) {
                    auto &g = b[batch[t]];
                    auto adjust = [&](Edge &e) {
                        int i = e.i, j = e.j;
                        double diff = dot(V[i], Y[j]) + dot(V[j], Y[i]) + e.c - .5 + eps;
                        if (it >= pre)
                            diff += dot(V[i], V[j]) - .249999 * (dot(V[i], V[i]) + dot(V[j], V[j]));

                        if (diff <= 0 && e.m == 0)
                            return;
                        // Near convergence keep the move satisfying a constraint, without a dual
                        // penalty.
                        double step =
                            it < pre ? max(-e.m, omega * diff / ((1. - e.c * e.c) * (1 + (j < nm))))
                                     : max(0., 1.16 * diff / ((1. - e.c * e.c) * (1 + (j < nm))));
                        if (step != 0) {
                            e.m += step;
                            ax(V[i], Y[i], Y[j], step, e.c);
                            if (j < nm)
                                ax(V[j], Y[j], Y[i], step, e.c);
                        }
                    };
                    for (int q : g.active)
                        adjust(g.edges[q]);
                }
            }
#pragma omp for
            for (int i = 0; i < nm; i++) {
                double a = dot(V[i], V[i]);
                if (a > cap * cap) {
                    double m = cap / sqrt(a);
                    for (double &r : V[i].x)
                        r *= m;
                }
            }
            if (!sweep)
                continue;
#pragma omp single
            {
                mx = 0.;
            }
#pragma omp for reduction(max : mx) schedule(dynamic, 2)
            for (int z = 0; z < K * K; z++) {
                auto &g = b[z];
                g.active.clear();
                int l = 0;
                for (auto &e : g.edges) {
                    int i = e.i, j = e.j;
                    double d = dot(V[i], Y[j]) + dot(V[j], Y[i]) + e.c - .5 + eps;
                    double corr = dot(V[i], V[j]) - .249999 * (dot(V[i], V[i]) + dot(V[j], V[j]));

                    if (it >= pre)
                        d += corr;
                    mx = max(mx, d);
                    if (d > 0 || e.m > 0 || (it >= pre && d > -eps * .5))
                        g.active.push_back(l);

                    l++;
                }
            }
#pragma omp single
            {
                if (it % 50 == 0) {
                    printf("Sweep %d, largest residual %.3g\n", it, mx);
                    fflush(stdout);
                }
                if (it >= pre && mx < eps * .35)
                    done = true;
            }
            if (done)
                break;
        }
    }
}
