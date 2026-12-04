// Enumerate signed integer rays in the eleven-dimensional kernel. The input
// rows have been divided by two, so each incumbent has squared norm 32.
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#ifdef __AVX512BW__
#include <immintrin.h>
#endif

constexpr int dimension = 11;
constexpr int lanes = 32;
using Row = std::array<short, dimension>;
struct alignas(64) Block {
    std::array<std::array<short, lanes>, dimension> columns{};
};

std::vector<Block> load_blocks(const char *file) {
    std::ifstream input(file);
    std::vector<Block> blocks;
    int count = 0;
    Row row;
    while (input >> row[0]) {
        for (int j = 1; j < dimension; ++j) input >> row[j];
        if (count % lanes == 0) blocks.emplace_back();
        for (int j = 0; j < dimension; ++j) {
            blocks.back().columns[j][count % lanes] = row[j];
        }
        ++count;
    }
    if (!count) throw std::runtime_error("empty point file");
    return blocks;
}

std::uint32_t conflicts(const Row &x, const Block &block, int threshold) {
#ifdef __AVX512BW__
    auto sums = _mm512_setzero_si512();
    for (int j = 0; j < dimension; ++j) {
        auto column = _mm512_load_si512(block.columns[j].data());
        sums = _mm512_add_epi16(sums, _mm512_mullo_epi16(_mm512_set1_epi16(x[j]), column));
    }
    return _mm512_cmpgt_epi16_mask(sums, _mm512_set1_epi16(threshold));
#else
    std::array<short, lanes> sums{};
    for (int j = 0; j < dimension; ++j) {
        for (int i = 0; i < lanes; ++i) sums[i] += x[j] * block.columns[j][i];
    }
    std::uint32_t mask = 0;
    for (int i = 0; i < lanes; ++i) {
        if (sums[i] > threshold) mask |= std::uint32_t{1} << i;
    }
    return mask;
#endif
}

struct Search {
    std::vector<Block> incumbent = load_blocks("kernel.txt");
    std::vector<Block> exterior = load_blocks("exterior.txt");
    std::ofstream output{"rays.txt"};
    Row x{};
    int deletion_budget, threshold;
    std::uint64_t total = 0;

    void check() {
        // Both point sets are antipodal. The driver restores the other sign.
        total += x[0] == 0 ? 1 : 2;
        int hits = 0;
        std::array<std::uint32_t, 15> masks{};
        for (int i = 0; i < static_cast<int>(incumbent.size()); ++i) {
            masks[i] = conflicts(x, incumbent[i], threshold);
            hits += __builtin_popcount(masks[i]);
            if (hits > deletion_budget) return;
        }
        for (const auto &block : exterior) {
            if (conflicts(x, block, threshold)) return;
        }
        for (int v : x) output << v << ' ';
        output << hits;
        for (int i = 0; i < static_cast<int>(incumbent.size()); ++i) {
            for (auto mask = masks[i]; mask; mask &= mask - 1) {
                output << ' ' << lanes * i + __builtin_ctz(mask);
            }
        }
        output << '\n';
    }

    void enumerate(int j, int remaining) {
        const int radius = static_cast<int>(std::sqrt(remaining));
        if (j == dimension - 1) {
            if (radius * radius != remaining) return;
            x[j] = radius;
            check();
            if (radius) { x[j] = -radius; check(); }
            return;
        }
        for (int t = j == 0 ? 0 : -radius; t <= radius; ++t) {
            x[j] = t;
            enumerate(j + 1, remaining - t * t);
        }
    }
};

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    Search search;
    search.deletion_budget = std::stoi(argv[1]);
    for (int n = 1; n <= 32; ++n) {
        search.threshold = static_cast<int>(std::sqrt(8 * n));
        search.enumerate(0, n);
    }
    std::cout << search.total << '\n';
}
