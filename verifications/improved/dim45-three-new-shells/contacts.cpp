// Integer routines for finding and checking contacts. Only project() uses
// floating point, to propose candidate directions for the integer checks.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

using I = int64_t;
using Wide = __int128;

extern "C" int contacts(int n, int m, const int16_t *a, const int16_t *b,
                        int threshold, int width, int *out, int *degree, int workers) {
    // |a| <= 100 and |b| <= 32767, so even 44 absolute products fit in int.
    int maximum = 0;
    #pragma omp parallel for num_threads(workers) reduction(max:maximum)
    for (int i = 0; i < n; ++i) {
        const auto *v = a + 44*i;
        int count = 0;
        for (int j = 0; j < m; ++j) {
            const auto *w = b + 44*j;
            int s = 0;
            #pragma omp simd reduction(+:s)
            for (int k = 0; k < 44; ++k)
                s += int(v[k])*int(w[k]);
            if (s >= threshold) {
                if (count < width) out[I(i)*width + count] = j;
                ++count;
            }
        }
        maximum = std::max(maximum, count);
        degree[i] = count;
    }
    return maximum;
}

extern "C" void check(int n, const I *forms, const I *roots, const int *rows,
                      const int *offsets, const int *columns, const int16_t *body,
                      I height, I root, int *keep, int workers) {
    // |forms| <= 10^12. The two products with the scale and the head,
    // and the product of the square roots, use signed 128-bit arithmetic.
    #pragma omp parallel for num_threads(workers)
    for (int i = 0; i < n; ++i) {
        int row = rows[i];
        const I *f = forms + 45*row;
        for (int j = offsets[i]; j < offsets[i+1]; ++j) {
            const auto *x = body + 44*columns[j];
            I s = 0;
            for (int k = 0; k < 44; ++k) s += f[k]*x[k];
            Wide twice = 2*(Wide(s)*1000000 + Wide(f[44])*height);
            if (twice > Wide(roots[row])*root) {
                keep[row] = 0;
                break;
            }
        }
    }
}

// Near each original unit vector use successive projections onto the
// tangent half-spaces, retaining a multiplier for each active constraint.
extern "C" void project(int n, const double *anchors, const double *points,
                        double *result, const int *offsets, const int *columns,
                        int workers) {
    constexpr double target = 0.4999996;
    #pragma omp parallel for schedule(dynamic,32) num_threads(workers)
    for (int i = 0; i < n; ++i) {
        auto a = anchors + 45*i;
        auto u = result + 45*i;
        std::copy(a, a+45, u);
        std::vector<double> mu(offsets[i+1]-offsets[i], 0.);
        for (int it = 0; it < 18000; ++it) {
            double maximum = 0;
            for (int j = offsets[i]; j < offsets[i+1]; ++j) {
                auto b = points + 45*columns[j];
                double v = 0;
                #pragma omp simd reduction(+:v)
                for (int k = 0; k < 45; ++k) v += u[k]*b[k];
                double &m = mu[j-offsets[i]];
                double diff = std::max(-m, (v-target)/.75);
                if (diff != 0.) {
                    m += diff;
                    #pragma omp simd
                    for (int k = 0; k < 45; ++k) u[k] -= diff*(b[k]-.5*a[k]);
                }
                maximum = std::max(maximum, std::abs(diff));
            }
            double length = 0;
            for (int k = 0; k < 45; ++k) length += u[k]*u[k];
            length = std::sqrt(length);
            for (int k = 0; k < 45; ++k) u[k] /= length;
            if (maximum < 1.e-9) break;
        }
    }
}
