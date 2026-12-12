#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
#include <cstdlib>

namespace {
constexpr int scale = 256;
#ifndef TAIL_SQUARED
#define TAIL_SQUARED 32
#endif
static_assert(TAIL_SQUARED == 32 || TAIL_SQUARED == 48);
constexpr int target = TAIL_SQUARED * scale * scale;
constexpr int extent = TAIL_SQUARED == 32 ? 6 : 7;
using Vec = std::array<int, 6>;

struct Box {
    Vec lo, hi;
};
struct Plane {
    Vec a;
    int rhs;
};
struct Test {
    int k;
    std::vector<Plane> planes;
    long long visits = 0;
    bool empty(Box box) {
        ++visits;
        int closest = 0, farthest = 0, axis = 0;
        for (int i = 0; i < k; ++i) {
            int l = box.lo[i], h = box.hi[i];
            if (l > 0 || h < 0) closest += std::min(l*l, h*h);
            farthest += std::max(l*l, h*h);
            if (h-l > box.hi[axis]-box.lo[axis]) axis = i;
        }
        if (closest > target || farthest < target) return true;
        for (const Plane &p : planes) {
            int least = 0;
            for (int i = 0; i < k; ++i)
                least += p.a[i] * (p.a[i] > 0 ? box.lo[i] : box.hi[i]);
            if (least > p.rhs) return true;
        }
        int width = box.hi[axis] - box.lo[axis];
        if (width <= 1) return false;
        int mid = box.lo[axis] + width/2;
        Box left = box;
        left.hi[axis] = mid;
        box.lo[axis] = mid;
        return empty(left) && empty(box);
    }
};
}

extern "C" int exclude(int k, int n, int rows, const int16_t *tails, const int16_t *bounds,
                       const int *opposite, int64_t *visits, int *types) {
    std::vector<Vec> u(n);
    std::vector<int> norm(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < k; ++j) {
            u[i][j] = tails[i*k + j];
            norm[i] += u[i][j] * u[i][j];
        }
    int open = 0;
    for (int m = 0; m < rows; m++) {
        const auto *h = bounds + m*n;
        bool bad = false;
        for (int i = 0; i < n; i++)
            if (opposite[i] >= 0 && h[i] + h[opposite[i]] < 0) {
                bad = true;
                break;
            }
        if (bad) {
            types[m] = 1;
            continue;
        }
        // Opposite bounds of zero impose a homogeneous equality.
        // Independence modulo a prime certifies independence over R.
        Vec basis[6] = {};
        int rank = 0;
        for (int i = 0; i < n && rank < k; i++)
            if (opposite[i] > i && h[i] == 0 && h[opposite[i]] == 0) {
                Vec v = u[i];
                for (int j = 0; j < k; j++) {
                    if (!v[j]) continue;
                    if (!basis[j][j]) {
                        basis[j] = v;
                        rank++;
                        break;
                    }
                    int f = v[j];
                    for (int s = j; s < k; s++)
                        v[s] = (basis[j][j] * v[s] - f * basis[j][s]) % 101;
                }
            }
        if (rank == k) {
            types[m] = 2;
            continue;
        }
        Test check{k};
        for (int i = 0; i < n; i++)
            if (h[i] < 0 || h[i]*h[i] < TAIL_SQUARED*norm[i])
                check.planes.push_back({u[i], h[i]*scale});
        Box box;
        box.lo.fill(-extent*scale);
        box.hi.fill(extent*scale);
        types[m] = check.empty(box) ? 3 : 0;
        visits[m] = check.visits;
        if (!types[m]) open++;
    }
    return open;
}
