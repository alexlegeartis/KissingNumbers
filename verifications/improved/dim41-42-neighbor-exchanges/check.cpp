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

#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#include <algorithm>
#include <cstring>

// Pack the family by coordinate pairs. Each AVX2 lane then accumulates a
// complete 40-coordinate product for one body. The caller checks that the
// sum of the absolute values of the terms is strictly below 2^31.
static int tiled_family(int n, int m, const I *forms, const int16_t *small,
                        const int16_t *body, const I *limit, const I *coarse, int workers) {
    constexpr int width = 256;
    int bad = 0;
#pragma omp parallel for num_threads(workers) schedule(static) reduction(| : bad)
    for (int start = 0; start < m; start += width) {
        const int rows = std::min(width, m - start);
        alignas(32) int16_t panel[20][2 * width] = {};
        for (int k = 0; k < 20; ++k)
            for (int j = 0; j < rows; ++j)
                std::memcpy(&panel[k][2*j], body + (start+j)*40 + 2*k, 4);

        for (int i = 0; i < n; ++i) {
            for (int off = 0; off < rows; off += 64) {
                __m256i sums[8] = {};
                for (int k = 0; k < 20; ++k) {
                    int32_t pair;
                    std::memcpy(&pair, small + 40*i + 2*k, 4);
                    const auto h = _mm256_set1_epi32(pair);
                    for (int t = 0; t < 8; ++t) {
                        auto p = reinterpret_cast<const __m256i *>(&panel[k][2*off + 16*t]);
                        auto prod = _mm256_madd_epi16(_mm256_load_si256(p), h);
                        sums[t] = _mm256_add_epi32(sums[t], prod);
                    }
                }
                const auto c = _mm256_set1_epi32(static_cast<int32_t>(coarse[i]));
                for (int t = 0; t < 8; ++t) {
                    auto flags = _mm256_cmpgt_epi32(sums[t], c);
                    unsigned mask = _mm256_movemask_ps(_mm256_castsi256_ps(flags));
                    while (mask) {
                        int j = off + 8*t + __builtin_ctz(mask);
                        if (j >= rows) break;  // Ignore zero padding in the last tile.
                        I dot = 0;
                        for (int k = 0; k < 40; ++k)
                            dot += forms[40*i+k] * body[(start+j)*40+k];
                        if (dot > limit[i]) bad = 1;
                        mask &= mask - 1;
                    }
                }
            }
        }
    }
    return bad;
}
#endif

// The verifier supplies an upper bound on the unscaled body product
// including the contribution of the heads in the threshold. Compare
// first using short forms with a proven error allowance.
extern "C" int family(int n, int m, const I *forms, const int16_t *small, const int16_t *body,
                      const I *limit, const I *coarse, int workers) {
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
    // The total absolute sum is strictly below 2^31. Fall back to the
    // scalar comparison for thresholds outside the signed 32-bit range.
    if (m/workers >= 256 && *std::min_element(coarse,coarse+n)>=INT32_MIN &&
        *std::max_element(coarse,coarse+n)<=INT32_MAX)
        return tiled_family(n, m, forms, small, body, limit, coarse, workers);
#endif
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
