// Integral tests in the projected P48q sections.
#include <cstdint>
using I = int64_t;
using Wide = __int128;

// |form| <= 10^14, |ray| <= 10^12. The integer roots at scale 10000 are rounded down.
extern "C" int mutual(int d, int n, int added, const I *form, const I *ray, const I *root, int workers) {
    int bad = 0;
#pragma omp parallel for schedule(dynamic, 32) num_threads(workers) reduction(+ : bad)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i && j < added; ++j) {
            Wide z = 0;
            for (int k = 0; k < d; ++k)
                z += Wide(form[d * i + k]) * ray[d * j + k];
            if (200000000 * z > Wide(root[i]) * root[j])
                ++bad;
        }
    }
    return bad;
}

// The verifier supplies an upper bound on the unscaled body product
// including the contribution of the heads in the threshold. Compare
// first using short forms with a proven error allowance.
extern "C" int family(int n, int m, const I *forms, const int16_t *small, const int16_t *body,
                      const I *limit, const I *coarse, int workers) {
    int bad = 0;
#pragma omp parallel for num_threads(workers) reduction(+ : bad)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < m; ++j) {
            const auto *x = body + 40 * j;
            int t = 0;
#pragma omp simd reduction(+ : t)
            for (int k = 0; k < 40; ++k)
                t += int(x[k]) * small[40 * i + k];
            if (t > coarse[i]) {
                I p = 0;
                for (int k = 0; k < 40; ++k)
                    p += x[k] * forms[40 * i + k];
                if (p > limit[i]) {
                    ++bad;
                    break;
                }
            }
        }
    }
    return bad;
}
