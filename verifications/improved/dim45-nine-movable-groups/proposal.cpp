// Numerical construction only. Exact tests are in integer.cpp.
// Coordinates 45 to 47 are zero padding. Blocks with disjoint
// moving endpoints run together in each round.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <omp.h>
#include <utility>
#include <vector>
using namespace std;
struct Link {
    int i, j;
};
struct Row {
    double x[48];
};
inline double dot(const Row &x, const Row &y) {
    double s = 0.;
#pragma omp simd reduction(+ : s)
    for (int k = 0; k < 48; ++k)
        s += x.x[k] * y.x[k];
    return s;
}
inline void ax(Row &d, const Row &x, const Row &y, double step, double a) {
#pragma omp simd
    for (int k = 0; k < 48; ++k)
        d.x[k] -= step * (y.x[k] - a * x.x[k]);
}
static constexpr int K = 48;
struct Sub {
    vector<Link> data;
    vector<int> act;
    double c;
};
struct Tile {
    vector<Sub> subsets;
};
static Tile tiles[K][K];
static int split(int a, int b, int i) { return int(1LL * (i - a) * K / (b - a)); }
extern "C" void assign(int a, int b, int c, int d, const Link *p, int n, double angle) {
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j)
            tiles[i][j].subsets.push_back({{}, {}, angle});
    for (int l = 0; l < n; ++l) {
        Link e = p[l];
        auto &v = tiles[split(a, b, e.i)][split(c, d, e.j)].subsets.back();
        if (angle > .5)
            v.act.push_back(v.data.size());
        v.data.push_back(e);
    }
}
extern "C" void fit(int n, const Row *Y, Row *V, const double *cap, const double *wt, int workers,
                    int steps, int freq) {
    const double tol = 1.e-6, omega = 1.06;
    double mx = 0, wall = omp_get_wtime();
    long touched = 0;
    bool done = false;
#pragma omp parallel num_threads(workers)
    {
        for (int t = 0; t < steps; ++t) {
            for (int s = 0; s < K; ++s) {
#pragma omp for schedule(dynamic, 1)
                for (int a = 0; a < K; ++a) {
                    for (auto &g : tiles[a][(a + s) % K].subsets) {
                        double c = g.c;
                        for (int l : g.act) {
                            auto [i, j] = g.data[l];
                            double d = c - .5 + tol + dot(V[i], Y[j]) + dot(V[j], Y[i]) +
                                       dot(V[i], V[j]) - .2498 * (dot(V[i], V[i]) + dot(V[j], V[j]));
                            if (d <= 0)
                                continue;
                            double step = omega * d / ((1. - c * c) * (wt[i] + wt[j]));
                            if (wt[i] > 0)
                                ax(V[i], Y[i], Y[j], step * wt[i], c);
                            if (wt[j] > 0)
                                ax(V[j], Y[j], Y[i], step * wt[j], c);
                        }
                    }
                }
            }
#pragma omp for
            for (int i = 0; i < n; ++i) {
                double d = dot(V[i], V[i]);
                if (d > cap[i] * cap[i]) {
                    double s = cap[i] / sqrt(d);
                    for (double &r : V[i].x)
                        r *= s;
                }
            }
            if (t == 0 || t == 3 || t == 8 || t == 15 || t % freq == freq - 1 || t == steps - 1) {
#pragma omp single
                {
                    mx = 0;
                    touched = 0;
                }
#pragma omp for schedule(dynamic, 1) reduction(max : mx) reduction(+ : touched)
                for (int x = 0; x < K * K; ++x) {
                    for (auto &g : tiles[x / K][x % K].subsets) {
                        vector<int> active;
                        int old = 0;
                        for (int l = 0; l < int(g.data.size()); ++l) {
                            auto [i, j] = g.data[l];
                            double e = g.c - .5 + tol + dot(V[i], Y[j]) + dot(V[j], Y[i]) +
                                       dot(V[i], V[j]) - .2498 * (dot(V[i], V[i]) + dot(V[j], V[j]));
                            mx = max(mx, e);
                            if (e > 0)
                                ++touched;
                            bool used = old < (int)g.act.size() && g.act[old] == l;
                            if (used)
                                ++old;
                            if (e > 0 || (used && e > -.00016))
                                active.push_back(l);
                        }
                        g.act.swap(active);
                    }
                }
#pragma omp single
                {
                    printf("t=%d max=%.7g left=%ld seconds=%.3f\n", t, mx, touched,
                           omp_get_wtime() - wall);
                    fflush(stdout);
                    done = mx < tol * .4;
                }
                if (done)
                    break;
            }
        }
    }
}
static vector<Sub> serial;
// Retain the twelve complete lists between movable groups and the
// three sets of 6,318 anchors. Rebuild the remaining active lists.
extern "C" void refresh() {
    serial.clear();
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j) {
            auto &groups = tiles[i][j].subsets;
            groups.resize(12);
            for (auto &g : groups) {
                g.act.clear();
                if (g.c > .5)
                    for (int l = 0; l < int(g.data.size()); ++l)
                        g.act.push_back(l);
            }
        }
}

extern "C" void addclose(int mid, int end, const Link *p, int n, double angle, int fixed) {
    if (fixed) {
        for (int i = 0; i < K; ++i)
            tiles[i][i].subsets.push_back({{}, {}, angle});
        for (int k = 0; k < n; ++k) {
            auto e = p[k];
            int a = split(mid, end, e.i);
            tiles[a][a].subsets.back().data.push_back(e);
        }
    } else
        serial.push_back({vector<Link>(p, p + n), {}, angle});
}
extern "C" void polish(int n, const Row *Y, Row *V, const double *cap, const double *wt, int workers,
                       int steps, int freq, int last) {
    const double tol = last ? 1.2e-7 : 3.e-7, omega = 1.06;
    double mx = 0, wall = omp_get_wtime();
    long touched = 0;
    bool done = false;
    const Row zero = {};
    auto eval = [&](Link e, double c, bool adjust) {
        auto [i, j] = e;
        const Row &w = j < n ? V[j] : zero;
        double d = c - .5 + tol + dot(V[i], Y[j]) - .2498 * dot(V[i], V[i]);
        if (j < n)
            d += dot(w, Y[i]) + dot(V[i], w) - .2498 * dot(w, w);
        if (adjust && d > 0) {
            double wj = j < n ? wt[j] : 0.;
            double step = omega * d / ((1. - c * c) * (wt[i] + wj));
            if (wt[i] > 0)
                ax(V[i], Y[i], Y[j], step * wt[i], c);
            if (wj > 0)
                ax(V[j], Y[j], Y[i], step * wj, c);
        }
        return d;
    };
#pragma omp parallel num_threads(workers)
    {
        for (int t = 0; t <= steps; ++t) {
            if (t == 0 || t == 3 || t == 10 || t == 22 || t % freq == 0 || t == steps) {
#pragma omp single
                {
                    mx = 0;
                    touched = 0;
                    for (auto &g : serial)
                        for (auto e : g.data)
                            mx = max(mx, eval(e, g.c, false));
                }
#pragma omp for schedule(dynamic, 1) reduction(max : mx) reduction(+ : touched)
                for (int x = 0; x < K * K; ++x) {
                    for (auto &g : tiles[x / K][x % K].subsets) {
                        vector<int> active;
                        int old = 0;
                        for (int l = 0; l < int(g.data.size()); ++l) {
                            double e = eval(g.data[l], g.c, false);
                            mx = max(mx, e);
                            if (e > 0)
                                ++touched;
                            bool used = old < (int)g.act.size() && g.act[old] == l;
                            if (used)
                                ++old;
                            if (e > 0 || (used && e > (last ? -.000003 : -.00016)))
                                active.push_back(l);
                        }
                        g.act.swap(active);
                    }
                }
#pragma omp single
                {
                    printf("p=%d max=%.9g left=%ld seconds=%.3f\n", t, mx, touched,
                           omp_get_wtime() - wall);
                    fflush(stdout);
                    done = mx < tol * .40;
                }
                if (done || t == steps)
                    break;
            }
#pragma omp single
            {
                for (auto &g : serial)
                    for (auto e : g.data)
                        eval(e, g.c, true);
            }
            for (int s = 0; s < K; ++s) {
#pragma omp for schedule(dynamic, 1)
                for (int a = 0; a < K; ++a) {
                    for (auto &g : tiles[a][(a + s) % K].subsets) {
                        for (int l : g.act)
                            eval(g.data[l], g.c, true);
                    }
                }
            }
#pragma omp for
            for (int i = 0; i < n; ++i) {
                double d = dot(V[i], V[i]);
                if (d > cap[i] * cap[i]) {
                    double s = cap[i] / sqrt(d);
                    for (double &r : V[i].x)
                        r *= s;
                }
            }
        }
    }
}
// Select constraints for the second fit. The final replay checks all
// close pairs regardless of the result of this numerical filter.
struct Point {
    float x[48];
};
extern "C" void screen(const Link *p, int n, const Point *y, unsigned char *hit, int workers) {
#pragma omp parallel for num_threads(workers)
    for (int k = 0; k < n; ++k) {
        auto [i, j] = p[k];
        float z = 0;
#pragma omp simd reduction(+ : z)
        for (int l = 0; l < 48; ++l)
            z += y[i].x[l] * y[j].x[l];
        hit[k] = z > .497f;
    }
}
