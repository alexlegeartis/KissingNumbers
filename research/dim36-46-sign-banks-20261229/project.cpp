// Exact projections of a binary length-32 sign code. Input = quotient columns.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = std::uint32_t;
using Wide = std::uint64_t;
using Row = std::array<int, 32>;

Row read_row(int rank) {
    Row a;
    for (auto &x : a)
        if (!(std::cin >> x) || x < 0 || x >= (1 << rank))
            throw std::runtime_error("bad column");
    return a;
}

// The sets at depth j consist of syndromes still far after j deletions.
// Intersect the current set with its XOR translate for each next deletion.
struct FarSets {
    Row a;
    std::array<std::vector<int>, 9> ids{};
    std::array<std::vector<unsigned char>, 9> member{};
    std::array<int, 9> count{};
    int limit = 0;

    void visit(int level, int start, Mask mask) {
        ++count[level];
        if (level == limit) {
            if (level == 8) std::cout << mask << '\n';
            return;
        }
        auto &next = ids[level+1];
        auto &flags = member[level+1];
        for (int j = start; j < 32; ++j) {
            next.clear();
            for (int x : ids[level]) {
                if (member[level][x ^ a[j]]) {
                    next.push_back(x);
                    flags[x] = 1;
                }
            }
            if (!next.empty()) visit(level+1, j+1, mask | (Mask(1) << j));
            for (int x : next) flags[x] = 0;
        }
    }

    void test(int rank, int threshold, int stop) {
        limit = stop;
        std::vector<int> d(1 << rank, 33);
        d[0] = 0;
        for (int x : a)
            for (int j = 0; j < (1 << rank); ++j)
                d[j] = std::min(d[j], d[j ^ x] + 1);
        for (auto &v : member) v.assign(d.size(), 0);
        for (int j = 0; j < (1 << rank); ++j)
            if (d[j] >= threshold) {
                member[0][j] = 1;
                ids[0].push_back(j);
            }
        if (!ids[0].empty()) visit(0, 0, 0);
        if (*std::max_element(d.begin(), d.end()) != 6 || (stop < 8 && count[stop]))
            throw std::runtime_error("unexpected radius or deletion");
        if (stop == 8 && count[8] != 88) throw std::runtime_error("eight-deletions");
    }
};

// For larger deletions work in the smaller quotient itself.
struct Projection {
    Row a;
    int rank = 15;

    void erase(int j) {
        int p = a[j];
        if (!p) return;
        int bit = p & -p;
        for (auto &x : a) {
            if (x & bit) x ^= p;
            x = (x & (bit-1)) | ((x >> 1) & -bit);
        }
        --rank;
    }

    bool possible(int need) const {
        // Mark sums of strictly fewer than 'need' distinct columns.
        std::array<unsigned char, 1 << 15> seen;
        std::fill_n(seen.begin(), 1 << rank, 0);
        seen[0] = 1;
        int left = (1 << rank) - 1;
        auto mark = [&](int x) {
            left -= !seen[x];
            seen[x] = 1;
        };
        for (int i = 0; i < 32 && left; ++i) {
            if (!a[i] || need < 2) continue;
            mark(a[i]);
            if (need < 3) continue;
            for (int j = 0; j < i && left; ++j) {
                int y = a[i] ^ a[j];
                mark(y);
                if (need == 4)
                    for (int k = 0; k < j; ++k) mark(y ^ a[k]);
            }
        }
        return left > 0;
    }
};

struct Search {
    std::array<int, 4> count{};
    int cap;
    int tests = 0, wins = 0;

    void visit(const Projection &p, int start, int left, Mask mask) {
        if (!left) {
            ++tests;
            if (p.possible(3)) {
                ++wins;
                std::cout << mask << '\n';
            }
            return;
        }
        for (int j = start; j <= 32-left; ++j) {
            if ((4-j/8)*cap-count[j/8] < left) break;
            if (count[j/8] == cap) continue;
            Projection next = p;
            next.erase(j);
            ++count[j/8];
            visit(next, j+1, left-1, mask | (Mask(1) << j));
            --count[j/8];
        }
    }
};

void filter() {
    std::array<Row, 5> rows;
    for (auto &row : rows) row = read_row(15);
    Wide mask;
    while (std::cin >> mask) {
        bool ok = true;
        for (int i = 0; i < 5 && ok; ++i) {
            // Compress the four octets outside bank i's zero octet.
            Wide low = (Wide(1) << (8*i))-1;
            Mask omitted = (mask & low) | ((mask >> 8) & ~low);
            int size = __builtin_popcount(omitted);
            if (size < 8 || size > 14) throw std::runtime_error("omission size");
            Projection p{rows[i]};
            for (Mask m = omitted; m; m &= m-1) p.erase(__builtin_ctz(m));
            ok = p.possible((17-size)/2);
        }
        if (ok) std::cout << mask << '\n';
    }
    if (!std::cin.eof()) throw std::runtime_error("mask stream");
}

int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc != 2) return 1;
    std::string mode(argv[1]);
    if (mode == "filter") {
        filter();
    } else if (mode == "small" || mode == "rm") {
        int rank = mode == "rm" ? 16 : 15;
        Row a = read_row(rank);
        FarSets{a}.test(rank, 6, 1);
        FarSets{a}.test(rank, 5, 5);
        if (rank == 15) FarSets{a}.test(rank, 4, 8);
    } else if (mode == "large") {
        Projection p{read_row(15)};
        Search ten{}, eleven{};
        ten.cap = 6;
        eleven.cap = 3;
        ten.visit(p, 0, 10, 0);
        eleven.visit(p, 0, 11, 0);
        if (ten.tests != 64446368 || ten.wins != 43280 ||
            eleven.tests != 19668992 || eleven.wins != 0)
            throw std::runtime_error("larger projections");
    } else return 1;
}
