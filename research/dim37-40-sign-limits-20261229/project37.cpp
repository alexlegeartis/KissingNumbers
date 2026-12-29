// Exhaust the 24-subsets of the first 32 axes. Input is prepared by tails37.py.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint32_t;
using Columns = std::array<unsigned, 32>;

struct Census {
    std::array<std::vector<Mask>, 32> octads;
    unsigned tested = 0;

    // The projected binary code has a point at distance >= 4 precisely when
    // some syndrome is not a sum of at most three columns.
    static bool deep(const Columns& columns, int dimension) {
        if (dimension != 7 && dimension != 8)
            throw std::runtime_error("unexpected quotient dimension");
        const int size = 1 << dimension;
        std::array<bool, 256> near{};
        std::array<int, 32> distinct{};
        int n = 0;
        for (int x : columns) {
            if (x >= size) throw std::runtime_error("syndrome out of range");
            if (!near[x]) distinct[n++] = x;
            near[x] = true;
        }
        // Each omitted coordinate now has column zero.
        if (!near[0]) throw std::runtime_error("missing zero column");
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < i; ++j)
                near[distinct[i] ^ distinct[j]] = true;
        for (int x = 1; x < size; ++x) {
            if (near[x]) continue;
            int i = 0;
            while (i < n && !near[x ^ distinct[i]]) ++i;
            if (i == n) return true;
        }
        return false;
    }

    // For tail entries above one, a singleton octad avoiding all omissions
    // must go. Also check the cases max > 2 and (2,1,1,1,1) directly.
    bool shortlist(Mask omitted) const {
        int smallest = 12;
        bool possible = false;
        for (int i = 1; i < 32; i <<= 1) {
            int singles = 0, above_two = 0;
            for (Mask body : octads[i]) {
                Mask hit = body & omitted;
                if ((hit & (hit - 1)) == 0) ++above_two;
                if (!hit && ++singles >= 12) break;
            }
            if (singles >= 12) continue;
            if (smallest + singles < 12) possible = true;
            if (singles < smallest) smallest = singles;
            int one_large = singles;
            for (int t = 1; t < 32 && (above_two < 12 || one_large < 12); ++t) {
                if (t == i || !(t & i)) continue;
                int other = t ^ i;
                bool pair = !(other & (other - 1));
                for (Mask body : octads[t]) {
                    if (!(body & omitted)) {
                        ++one_large;
                        if (pair) ++above_two;
                    }
                }
            }
            if (one_large < 12 || above_two < 12)
                throw std::runtime_error("uncovered tail with one large entry");
        }
        return possible;
    }

    void visit(const Columns& columns, int dim, int start, int left, Mask omitted) {
        if (!left) {
            ++tested;
            if (deep(columns, dim)) std::cout << "P " << omitted << '\n';
            if (shortlist(omitted)) std::cout << "M " << omitted << '\n';
            return;
        }
        for (int j = start; j <= 32 - left; ++j) {
            // Puncturing coordinate j quotients the syndrome space by its
            // column. Clear the lowest pivot bit and pack the remaining bits.
            unsigned x = columns[j];
            Columns next = columns;
            if (x) {
                unsigned bit = x & -x;
                for (auto& v : next) {
                    if (v & bit) v ^= x;
                    v = (v & (bit - 1)) | ((v >> 1) & ~(bit - 1));
                }
            }
            visit(next, dim - (x != 0), j + 1, left - 1, omitted | (Mask{1} << j));
        }
    }
};

int main() {
    Census census;
    Columns columns;
    for (auto& v : columns)
        if (!(std::cin >> v) || v >= (1u << 15)) return 1;
    for (int t = 0; t < 2624; ++t) {
        std::uint64_t w;
        if (!(std::cin >> w) || w >= (1ULL << 37)) return 1;
        census.octads[w >> 32].push_back(static_cast<Mask>(w));
    }
    census.visit(columns, 15, 0, 8, 0);
    if (census.tested != 10518300) return 1;
    std::cout << "N " << census.tested << '\n';
}
