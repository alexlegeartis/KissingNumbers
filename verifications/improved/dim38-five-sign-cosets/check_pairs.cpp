// Independent all-pairs check for the signed byte file from export.py.
// Compile with -O3 -march=native -std=c++20 and optionally -fopenmp.
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint64_t;
struct Row {
    Mask support, negative;
};

// Groups are dense rows, octads, roots divided by two, and line rows.
// Signs on dense axes 36 and 37 have amplitude sqrt(2).
#ifndef LINE_POINTS
#define LINE_POINTS 640
#endif
constexpr int sizes[] = {262144, 3477*128, 2812, LINE_POINTS};
constexpr long long total = 710012 + LINE_POINTS;
constexpr int norms[] = {40, 8, 2, 19};
constexpr Mask body = (Mask(1) << 36) - 1;

int dot(Row a, Row b, Mask mask) {
    Mask both = a.support & b.support & mask;
    return std::popcount(both) - 2*std::popcount((a.negative ^ b.negative) & both);
}

// Is 2 * (x + sqrt(2)*y) <= sqrt(product)? Used only for dense vs sparse.
// For x <= 3 and y <= 0 the left hand side is at most 6. Otherwise
// x >= 1 and x + sqrt(2)*y is positive for the tested arguments.
bool allowed(int x, int y, int product) {
    if (x <= 3 && y <= 0) return true;
    int a = product - 4*x*x - 8*y*y;
    int b = 8*x*y;
    if (b >= 0) return a >= 0 && a*a >= 2*b*b;
    return a >= 0 || a*a <= 2*b*b;
}

template<bool dense, bool mixed>
long long violations(const std::vector<Row>& A, const std::vector<Row>& B, int product) {
    int bound[5] = {};
    for (int i = 0; i < 5; ++i) {
        if constexpr (mixed) {
            while (allowed(bound[i]+1, i-2, product)) ++bound[i];
        } else {
            while (4*(bound[i]+1)*(bound[i]+1) <= product) ++bound[i];
        }
    }
    long long bad = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(+:bad)
    for (int i = 0; i < int(A.size()); ++i) {
        int n = &A == &B ? i : int(B.size());
        for (int j = 0; j < n; ++j) {
            int value;
            if constexpr (dense) {
                Mask diff = A[i].negative ^ B[j].negative;
                value = 40 - 2*std::popcount(diff & body) - 4*std::popcount(diff & ~body);
            } else if constexpr (mixed) {
                int y = dot(A[i], B[j], ~body);
                bad += dot(A[i], B[j], body) > bound[y+2];
                continue;
            } else {
                value = dot(A[i], B[j], ~Mask(0));
            }
            bad += value > bound[2];
        }
    }
    return bad;
}

int main(int argc, char** argv) {
    if (argc != 2) throw std::runtime_error("expected the path to points38.bin");
    std::ifstream input(argv[1], std::ios::binary);
    std::vector<Row> rows[4];
    for (int k = 0; k < 4; ++k) {
        for (int j = 0; j < sizes[k]; ++j) {
            std::int8_t bytes[38];
            if (!input.read(reinterpret_cast<char*>(bytes), 38))
                throw std::runtime_error("missing or truncated input");
            Row r{};
            for (int i = 0; i < 38; ++i) {
                int v = bytes[i];
                if (!v) continue;
                if (std::abs(v) != (k == 2 ? 2 : 1))
                    throw std::runtime_error("wrong magnitude");
                r.support |= Mask(1) << i;
                if (v < 0) r.negative |= Mask(1) << i;
            }
            if (std::popcount(r.support) != (k == 0 ? 38 : norms[k]))
                throw std::runtime_error("wrong row weight");
            rows[k].push_back(r);
        }
    }
    if (input.peek() != std::char_traits<char>::eof()) throw std::runtime_error("trailing data");
    long long count = 0, bad = 0;
    for (int i = 0; i < 4; ++i) {
        for (int j = i; j < 4; ++j) {
            const auto &a = rows[i], &b = rows[j];
            int p = norms[i]*norms[j];
            long long errors = i > 0 ? violations<false, false>(a, b, p)
                             : j > 0 ? violations<false, true>(a, b, p)
                                     : violations<true, false>(a, b, p);
            long long n = i == j ? 1LL*a.size()*(a.size()-1)/2 : 1LL*a.size()*b.size();
            std::cout << i << " x " << j << "  pairs " << n << "  violations " << errors << std::endl;
            count += n;
            bad += errors;
        }
    }
    if (bad || count != total*(total-1)/2) return 1;
    std::cout << "PASS 38D  " << total << " rows  " << count << " pairs\n";
}
