// Integer block sieve. The Python driver makes every support table from coordinates.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Byte = std::uint8_t;
using Mask = std::uint64_t;
using Tuple = std::array<int, 4>;
using Word = std::array<Byte, 4>;

constexpr int groups = 15, letters = 120;
struct Block {
    Byte norm;
    Byte pair[groups];       // support on each of the 15 two-heavy alphabets
    Byte root[letters];      // absolute products with individual root representatives
};
static_assert(sizeof(Block) == 136 && sizeof(int) == 4);

std::vector<Block> blocks;
using Inner = std::array<Byte, 1201>;
std::vector<Inner> inner;
std::vector<Tuple> edges;
std::vector<Word> words;
std::vector<int> shell[17];

bool compatible(int i, int j) {
    const auto &a = blocks[i], &b = blocks[j];
    for (int x = 0; x < groups; ++x)
        if (a.pair[x] + b.pair[x] > 16) return false;
    return true;
}

bool blocked(const Tuple &u) {
    const auto &a = blocks[u[0]], &b = blocks[u[1]];
    const auto &c = blocks[u[2]], &d = blocks[u[3]];
    for (const auto &w : words)
        if (a.root[w[0]] + b.root[w[1]] + c.root[w[2]] + d.root[w[3]] > 16)
            return true;
    return false;
}

struct Filter {
    int width;
    std::vector<Mask> pair;
    std::vector<Mask> limit[letters][8];

    void build(const std::vector<int> &ids) {
        width = (ids.size() + 63) / 64;
        pair.resize(blocks.size() * width);
        for (auto &row : limit) for (auto &bits : row) bits.resize(width);
        for (int j = 0; j < int(ids.size()); ++j) {
            for (int p = 0; p < letters; ++p)
                for (int m = blocks[ids[j]].root[p]; m < 8; ++m)
                    limit[p][m][j / 64] |= Mask(1) << (j % 64);
        }
        #pragma omp parallel for schedule(dynamic, 32)
        for (int i = 0; i < int(blocks.size()); ++i) {
            if (blocks[i].norm < 6) continue;
            for (int j = 0; j < int(ids.size()); ++j)
                if (compatible(i, ids[j]))
                    pair[i * width + j / 64] |= Mask(1) << (j % 64);
        }
    }
};

Filter filters[11];

// Intersect the two pair masks for a possible third block of norm t.
// Each preselected three-block product with a root here bounds one more
// support value. The final pass in Python tests every anchor again.
void extend(int a, int b, int t, std::vector<int> &out, const std::vector<Tuple> &targets) {
    out.clear();
    const Filter &f = filters[t];
    constexpr int capacity = 192;
    if (f.width > capacity) throw std::logic_error("unexpected shell size");
    Mask bits[capacity];
    int used[capacity], n = 0;
    for (int w = 0; w < f.width; ++w) {
        bits[w] = f.pair[a * f.width + w] & f.pair[b * f.width + w];
        if (bits[w]) used[n++] = w;
    }
    if (!n) return;
    int peak[letters] = {};
    for (const Tuple &edge : targets) {
        int p = edge[2];
        peak[p] = std::max(peak[p], inner[a][edge[0]] + inner[b][edge[1]]);
    }
    for (int p = 0; p < letters && n; ++p) {
        if (peak[p] <= 8) continue;  // remaining support is at most 8
        if (peak[p] > 16) return;
        const auto &cap = f.limit[p][16 - peak[p]];
        int left = 0;
        for (int s = 0; s < n; ++s) {
            int w = used[s];
            bits[w] &= cap[w];
            if (bits[w]) used[left++] = w;
        }
        n = left;
    }
    for (int s = 0; s < n; ++s) {
        int w = used[s];
        for (Mask m = bits[w]; m; m &= m - 1) {
            out.push_back(shell[t][64 * w + __builtin_ctzll(m)]);
        }
    }
}

// Place the largest block(s) at 0,j in a temporarily rotated tuple.
// Keep constraints with a root at k and zero at l.
std::vector<Tuple> projections(int j, int k, int l, int rotation) {
    std::vector<Tuple> result;
    for (auto e : edges) {
        std::rotate(e.begin(), e.begin() + rotation, e.end());
        if (!e[l] && e[k] >= 1 && e[k] <= letters)
            result.push_back({e[0], e[j], e[k] - 1, 0});
    }
    return result;
}

void enumerate(int x, int y, int z, int w, int j, int k, int l, int rotation) {
    auto front = projections(j, k, l, rotation);
    auto back = projections(j, l, k, rotation);
    #pragma omp parallel
    {
        std::vector<int> first, second;
        std::vector<Tuple> output;
        #pragma omp for schedule(dynamic, 1)
        for (int a : shell[x]) for (int b : shell[y]) {
            if (!compatible(a, b)) continue;
            extend(a, b, z, first, front);
            if (first.empty()) continue;
            extend(a, b, w, second, back);
            if (second.empty()) continue;
            Tuple u;
            u[0] = a;
            u[j] = b;
            for (int c : first) for (int d : second) {
                if (!compatible(c, d)) continue;
                u[k] = c;
                u[l] = d;
                Tuple v;
                for (int i = 0; i < 4; ++i) v[(i + rotation) % 4] = u[i];
                if (!blocked(v)) output.push_back(v);
            }
        }
        #pragma omp critical
        if (!output.empty())
            std::cout.write(reinterpret_cast<const char *>(output.data()),
                            output.size() * sizeof(Tuple));
    }
}

template<class T>
void read(std::ifstream &f, std::vector<T> &rows) {
    f.read(reinterpret_cast<char *>(rows.data()), rows.size() * sizeof(T));
}

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    std::ifstream f(argv[1], std::ios::binary);
    blocks.resize(73937);
    words.resize(2450);
    std::int32_t count;
    f.read(reinterpret_cast<char *>(&count), sizeof(count));
    if (!f || count <= 0 || count > 44160) return 2;
    read(f, blocks);
    read(f, words);
    inner.resize(blocks.size());
    edges.resize(count);
    read(f, inner);
    read(f, edges);
    if (!f || f.peek() != EOF) return 2;
    for (auto e : edges) for (int id : e) if (id < 0 || id >= 1201) return 3;
    for (auto w : words) for (int id : w) if (id >= letters) return 3;
    for (const auto &b : blocks) if (b.norm > 16) return 3;
    for (int i = 0; i < int(blocks.size()); ++i) shell[blocks[i].norm].push_back(i);
    for (int t = 0; t <= 10; ++t) filters[t].build(shell[t]);
    // x >= y >= z >= w, sum 32 and x <= 16 imply y >= 6 and z <= 10.
    for (int x = 8; x <= 16; ++x) for (int y = 6; y <= x; ++y) {
        if (x + 3 * y < 32 || x + y > 32) continue;
        bool possible = false;
        for (int a : shell[x]) {
            for (int b : shell[y]) if (compatible(a, b)) {
                possible = true;
                break;
            }
            if (possible) break;
        }
        if (!possible) continue;
        for (int z = 0; z <= y && x + y + z <= 32; ++z) {
            int w = 32 - x - y - z;
            if (w > z) continue;
            std::array<int, 3> perm = {1, 2, 3};
            do {
                auto [j, k, l] = perm;
                if ((y == z && j > k) || (z == w && k > l)) continue;
                for (int rotation = 0; rotation < (x == 8 ? 1 : 4); ++rotation)
                    enumerate(x, y, z, w, j, k, l, rotation);
            } while (std::next_permutation(perm.begin(), perm.end()));
        }
    }
    std::cout.flush();
    return std::cout ? 0 : 3;
}
