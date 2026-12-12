// C++17 checker for the common-neighbour graphs produced by planes.py.
// The entry at (i,j) in the byte matrix is one if the points conflict.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int words = 21;  // 1344 vertices in an induced graph, at most 1280 used
constexpr int capacity = words * 64;
using Bytes = std::vector<unsigned char>;

struct Mask {
    std::array<uint64_t, words> bits{};
    void set(int i) { bits[i/64] |= uint64_t(1) << (i%64); }
    void remove(int i) { bits[i/64] &= ~(uint64_t(1) << (i%64)); }
    int first(int n) const {
        for (int j = 0; j < n; ++j)
            if (bits[j]) return 64*j + __builtin_ctzll(bits[j]);
        return -1;
    }
};

struct Search {
    int width = 0;
    std::vector<int> original;
    std::vector<Mask> neighbour;
    std::array<int, 29> chosen{};
    uint64_t leaves = 0;
    std::vector<std::array<int, 30>> extensions;
    bool rotation;

    Search(const Bytes &blocked, int n, const std::vector<int> &seed)
        : rotation(seed.size() == 3) {
        auto conflict = [&](int i, int j) { return blocked[n*i+j] != 0; };
        for (int v = 0; v < n; ++v)
            if (std::none_of(seed.begin(), seed.end(), [&](int j) { return conflict(j, v); }))
                original.push_back(v);
        const int size = static_cast<int>(original.size());
        if (size > capacity) throw std::runtime_error("graph too large");
        width = (size+63)/64;
        std::vector<int> degree(n);
        for (int i : original)
            for (int j : original) degree[i] += !conflict(i,j);
        std::stable_sort(original.begin(), original.end(),
                         [&](int i, int j) { return degree[i] > degree[j]; });
        neighbour.resize(size);
        Mask all;
        for (int i = 0; i < size; ++i) {
            all.set(i);
            for (int j = 0; j < size; ++j)
                if (!conflict(original[i], original[j])) neighbour[i].set(j);
        }
        visit(all, rotation ? 8 : 29);
    }

    void leaf() {
        if (rotation) throw std::runtime_error("found eleven rotations");
        ++leaves;
        // Intersect full neighbourhoods again. This includes earlier vertices
        // removed by the search order, so every extension of the 33 is tested.
        Mask extra = neighbour[chosen[0]];
        for (size_t j = 1; j < chosen.size(); ++j)
            for (int k = 0; k < width; ++k)
                extra.bits[k] &= neighbour[chosen[j]].bits[k];
        if (extra.first(width) == -1) throw std::runtime_error("unextendible 33");
        int biggest = *std::max_element(chosen.begin(), chosen.end());
        for (int i; (i = extra.first(width)) >= 0;) {
            extra.remove(i);
            for (int k = 0; k < width; ++k)
                if (extra.bits[k] & neighbour[i].bits[k])
                    throw std::runtime_error("found 35 replacements");
            // Output each 34 once per seed, from the 33 missing its largest index.
            if (i > biggest) {
                std::array<int, 30> row;
                std::transform(chosen.begin(), chosen.end(), row.begin(),
                               [&](int v) { return original[v]; });
                row.back() = original[i];
                extensions.push_back(row);
            }
        }
    }

    void visit(Mask pool, int needed) {
        // Greedily colour by independent sets. A clique takes at most one
        // vertex per colour. Traverse the colours in reverse, so at each
        // branch the remaining prefix has no more than the current colour.
        Mask rest = pool;
        std::array<uint16_t, capacity> order;
        int colour = 0, count = 0;
        while (rest.first(width) >= 0) {
            ++colour;
            Mask available = rest;
            for (int i; (i = available.first(width)) >= 0;) {
                if (colour >= needed) order[count++] = i;
                rest.remove(i);
                available.remove(i);
                for (int k = 0; k < width; ++k)
                    available.bits[k] &= ~neighbour[i].bits[k];
            }
        }
        while (count) {
            int i = order[--count];
            chosen[needed-1] = i;
            pool.remove(i);
            if (needed == 1) {
                leaf();
            } else {
                Mask child;
                int size = 0;
                for (int k = 0; k < width; ++k) {
                    child.bits[k] = pool.bits[k] & neighbour[i].bits[k];
                    size += __builtin_popcountll(child.bits[k]);
                }
                if (size >= needed-1) visit(child, needed-1);
            }
        }
    }
};
}  // namespace

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::ifstream input(argv[1], std::ios::binary);
    std::ifstream seeds(argv[2]);
    std::ofstream output(argv[3]);
    int n, size, count;
    if (!(seeds >> n >> size >> count) || !((n == 1080 && size == 3) ||
          (n == 7560 && size == 4)) || count < 1) return 2;
    Bytes blocked(n*n);
    if (!input.read(reinterpret_cast<char *>(blocked.data()), n*n)) return 2;
    std::vector<std::vector<int>> rows(count, std::vector<int>(size));
    for (auto &row : rows)
        for (int &i : row) if (!(seeds >> i) || i < 0 || i >= n) return 2;
    std::vector<uint64_t> counts(count);
    std::vector<std::vector<std::array<int, 30>>> answers(count);
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < count; ++i) {
        Search s(blocked, n, rows[i]);
        counts[i] = s.leaves;
        answers[i] = std::move(s.extensions);
    }
    for (int i = 0; i < count; ++i) {
        std::cout << counts[i] << ' ' << answers[i].size() << '\n';
        for (const auto &row : answers[i]) {
            for (int j : rows[i]) output << j << ' ';
            for (int j : row) output << j << ' ';
            output << '\n';
        }
    }
    output.close();
    return !output;
}
