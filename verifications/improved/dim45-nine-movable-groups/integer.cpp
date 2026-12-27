// Integral tests for anchors and final rays in dimension 45.
#include <algorithm>
#include <cstdint>
#include <omp.h>
#include <vector>

using namespace std;
using I = int64_t;
using Wide = __int128;
struct Pair {
    int i, j;
};
struct Anchor {
    int16_t x[48];
};
struct Ray {
    I x[45];
};

inline int dot(const Anchor &a, const Anchor &b) {
    int s = 0;
#pragma omp simd reduction(+ : s)
    for (int k = 0; k < 48; ++k)
        s += int(a.x[k]) * b.x[k];
    return s;
}

// |f| <= 127 and |x| <= 8000, so a signed 32-bit accumulator suffices.
// Return a shortfall indication instead of truncating the contact list.
extern "C" int collect(const Anchor *f, int n, const Anchor *x, int m, int threshold, int capacity,
                       Pair *out, int workers) {
    vector<vector<Pair>> rows(n);
#pragma omp parallel for num_threads(workers) schedule(dynamic, 32)
    for (int i = 0; i < n; i += 4) {
        int r = min(n - i, 4);
        for (int j = 0; j < m; ++j)
            for (int k = 0; k < r; ++k)
                if (dot(f[i + k], x[j]) >= threshold)
                    rows[i + k].push_back({i + k, j});
    }
    int count = 0;
    for (auto &row : rows) {
        if (row.size() > size_t(capacity - count))
            return -1;
        copy(row.begin(), row.end(), out + count);
        count += row.size();
    }
    return count;
}

// Roots are rounded down. |form| <= 10^13, |ray| <= 10^12.
// All products and sums here fit in a signed 128-bit accumulator.
extern "C" int check(const Pair *p, int n, const Ray *form, const Ray *ray, const I *roots,
                     const int *keep, int *fail, int workers) {
    int count = 0;
#pragma omp parallel for num_threads(workers) reduction(+ : count)
    for (int k = 0; k < n; ++k) {
        auto [i, j] = p[k];
        if (!keep[i] || !keep[j])
            continue;
        Wide z = 0;
        for (int l = 0; l < 45; ++l)
            z += Wide(form[i].x[l]) * ray[j].x[l];
        if (2 * z > Wide(roots[i]) * roots[j]) {
            fail[k] = 1;
            ++count;
        }
    }
    return count;
}

// Against fixed anchors the unscaled product fits in signed 64 bits.
// The scalar cutoff is floor(sqrt(norm * fixed_norm)).
extern "C" int fixed(const Pair *p, int n, const Ray *form, const Anchor *x, const I *limits,
                     const int *keep, int *fail, int workers) {
    int count = 0;
#pragma omp parallel for num_threads(workers) reduction(+ : count)
    for (int k = 0; k < n; ++k) {
        auto [i, j] = p[k];
        if (!keep[i])
            continue;
        I z = 0;
#pragma omp simd reduction(+ : z)
        for (int l = 0; l < 45; ++l)
            z += form[i].x[l] * x[j].x[l];
        if (2 * z > limits[i]) {
            fail[k] = 1;
            ++count;
        }
    }
    return count;
}
