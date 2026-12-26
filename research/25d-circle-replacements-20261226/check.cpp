// Integer test for circular replacements on a pair of equatorial sites.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int N = 194162, A = 3438, stride = (A+15)/16*16;
constexpr int squared[] = {12,16,20,24,32};
constexpr int spacing[] = {19,15,13,12,10};
constexpr int bound512[] = {8912,8992,9072,9120,9232};
constexpr int height_cap[] = {4,4,5,5,6};
using Mask = std::uint64_t;
std::int8_t sites[N][24];
std::int16_t anchors[A][25], grid[5][64][2], fine[5][512][2];
std::int16_t possible[5][stride];
std::vector<std::int16_t> dots;

bool has_triple(Mask live, int gap) {
    // For a fixed first cell choose the two
    // earliest successors. On failure jump to the earliest possible start.
    while (live) {
        const int a = __builtin_ctzll(live);
        if (a > 63-2*gap) return false;
        Mask next = live & (~Mask(0) << (a+gap));
        if (!next) return false;
        int b = __builtin_ctzll(next);
        if (b > 63-gap) return false;
        next &= ~Mask(0) << (b+gap);
        if (!next) return false;
        int c = __builtin_ctzll(next);
        if (c <= a+64-gap) return true;
        live &= ~Mask(0) << (c+gap-64);
    }
    return false;
}

Mask blockers(int p, int q, int height, int type) {
    const auto xy = _mm256_set1_epi32(
        int(std::uint32_t(std::uint16_t(p-q)) | (std::uint32_t(std::uint16_t(height)) << 16)));
    const auto bound = _mm256_set1_epi32((type == 0 ? 4096 : 2048) * (2*bound512[type]-p-q));
    Mask mask = 0;
    for (int k = 0; k < 64; k += 8) {
        auto z = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(grid[type][k]));
        auto dot = _mm256_madd_epi16(z, xy);
        int bits = _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(dot, bound)));
        mask |= Mask(bits) << k;
    }
    return mask;
}

// Revisit ambiguous pairs with a finer angular mesh. Scalar integer arithmetic
// keeps this independent of the bit-parallel blocker calculation.
bool refine(int i, int j, int type) {
    constexpr int gaps[] = {153,126,109,98,82};
    constexpr int target = 8544;
    int gap = gaps[type], scale = type == 0 ? 4096 : 2048;
    bool alive[512];
    std::fill_n(alive,512,true);
    auto* a = dots.data()+std::size_t(i)*stride;
    auto* b = dots.data()+std::size_t(j)*stride;
    for (int k = 0; k < A; ++k) {
        int p = a[k], q = b[k], h = anchors[k][24];
        int dist = 2*target-p-q;
        if (dist > 0 && std::int64_t(dist)*dist >
            std::int64_t(p-q)*(p-q)+4LL*squared[type]*h*h) continue;
        for (int l = 0; l < 512; ++l) {
            const auto* z = fine[type][l];
            if (z[0]*(p-q)+z[1]*h > scale*dist) alive[l] = false;
        }
    }
    for (int x = 0; x+2*gap < 512; ++x) if (alive[x]) {
        int y = x+gap;
        while (y < 512 && !alive[y]) ++y;
        int z = y+gap;
        while (z < 512 && !alive[z]) ++z;
        if (z < 512 && z-x <= 512-gap) return true;
    }
    return false;
}

bool survives(int i, int j, int type) {
    const int threshold = bound512[type];
    const auto* a = dots.data()+std::size_t(i)*stride;
    const auto* b = dots.data()+std::size_t(j)*stride;
    Mask live = ~Mask(0);
    for (int h = 0; h < stride; h += 16) {
        // Skip the test if even the loose upper bound is below threshold.
        auto p = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a+h));
        auto q = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b+h));
        auto t = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(possible[type]+h));
        unsigned m = _mm256_movemask_epi8(_mm256_cmpgt_epi16(_mm256_max_epi16(p,q),t));
        if (!m) continue;
        Mask before = live;
        while (m) {
            int k = h+__builtin_ctz(m)/2;
            m &= m-1;
            m &= m-1;
            int x = a[k], y = b[k], v = anchors[k][24];
            // Upper bound (x+y)/2 + hypot((x-y)/2, sqrt(r)*v).
            int gap = 2*threshold - x - y;
            if (gap > 0 && std::int64_t(gap)*gap >
                std::int64_t(x-y)*(x-y) + 4LL*squared[type]*v*v) continue;
            live &= ~blockers(x,y,v,type);
        }
        if (live != before && !has_triple(live,spacing[type])) return false;
    }
    return refine(i,j,type);
}

void prepare() {
    std::ifstream in("input", std::ios::binary);
    in.read(reinterpret_cast<char*>(sites), sizeof sites);
    in.read(reinterpret_cast<char*>(anchors), sizeof anchors);
    in.read(reinterpret_cast<char*>(grid), sizeof grid);
    in.read(reinterpret_cast<char*>(fine), sizeof fine);
    if (!in) throw std::runtime_error("input");
    for (int t = 0; t < 5; ++t)
        for (int k = 0; k < stride; ++k)
            possible[t][k] = k < A ? bound512[t]-height_cap[t]*std::abs(anchors[k][24]) : 30000;
    dots.resize(std::size_t(N)*stride);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        auto* row = dots.data()+std::size_t(i)*stride;
        for (int k = 0; k < A; ++k) {
            int d = 0;
            #pragma omp simd reduction(+:d)
            for (int h = 0; h < 24; ++h) d += int(sites[i][h])*anchors[k][h];
            row[k] = d;
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) throw std::runtime_error("first endpoint count");
    const int n = std::stoi(argv[1]);
    const int dot = argc == 3 ? std::stoi(argv[2]) : 100;
    prepare();
    long long total[5]{}, left[5]{}, contacts = 0;
    #pragma omp parallel for schedule(dynamic,8) reduction(+:total[:5],left[:5],contacts)
    for (int i = 0; i < n; ++i) {
        for (int j = i+1; j < N; ++j) {
            int d = 0;
            #pragma omp simd reduction(+:d)
            for (int h = 0; h < 24; ++h) d += int(sites[i][h])*sites[j][h];
            if (dot != 100 && dot != d) continue;
            if (d == 16) {
                ++contacts;
                continue;
            }
            int type = d == -32 ? 4 : 1 - d/8;
            if (type < 0 || type >= 5 || 32-d != 2*squared[type]) std::abort();
            ++total[type];
            if (survives(i,j,type)) {
                if (++left[type] <= 2) {
                    #pragma omp critical
                    std::cout << "candidate " << i << " " << j << " " << d << std::endl;
                }
            }
        }
    }
    long long count = contacts, remaining = 0;
    if (contacts) std::cout << "contact pairs " << contacts << std::endl;
    for (int t = 0; t < 5; ++t) if (total[t]) {
        std::cout << (n == N ? "full" : "sample") << "   dot " << 32-2*squared[t]
                  << "   pairs " << total[t] << "   remaining " << left[t] << std::endl;
        count += total[t];
        remaining += left[t];
    }
    if (dot == 100 && count != 1LL*n*(2*N-n-1)/2) throw std::runtime_error("pair count");
    return remaining ? 1 : 0;
}
