// Exhaust the quadratic translates and the support intersections independently.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
int wt(Word x) { return __builtin_popcountll(x); }
void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid input or distance");
}

int main() {
    std::vector<Word> rm{0}, cubic;
    for (unsigned m = 0; m < 64; ++m) {
        Word x = 0;
        for (unsigned j = 0; j < 64; ++j)
            if ((j & m) == m) x |= Word(1) << j;
        if (wt(m) <= 2) {
            auto n = rm.size();
            for (std::size_t j = 0; j < n; ++j) rm.push_back(rm[j] ^ x);
        } else if (wt(m) == 3) cubic.push_back(x);
    }
    require(rm.size() == (1 << 22) && cubic.size() == 20);
    unsigned n;
    std::cin >> n;
    for (unsigned i = 0; i < n; ++i) {
        unsigned label, bound;
        std::cin >> label >> bound;
        require(label < (1 << 20));
        Word x = 0;
        for (int j = 0; j < 20; ++j)
            if ((label >> j) & 1) x ^= cubic[j];
        int dist = 64;
        for (std::size_t j = (label == 0); j < rm.size(); ++j)
            dist = std::min(dist, wt(x ^ rm[j]));
        require(dist >= int(bound));
    }
    std::uint64_t comparisons = 0;
    unsigned tasks;
    std::cin >> tasks;
    for (unsigned task = 0; task < tasks; ++task) {
        unsigned a, b, limit, maxOverlap, expected;
        std::cin >> a >> b >> limit >> maxOverlap >> expected;
        std::vector<Word> x(a), y(b);
        for (auto &v : x) std::cin >> v;
        for (auto &v : y) std::cin >> v;
        auto &other = b ? y : x;
        std::uint64_t total = 0;
        for (unsigned i = 0; i < a; ++i) {
            unsigned stop = b ? b : i;
            comparisons += stop;
            for (unsigned j = 0; j < stop; ++j) {
                unsigned k = wt(x[i] & other[j]);
                require(k <= maxOverlap);
                total += (k > limit);
            }
        }
        // Python checked that the supplied guards are on distinct actual
        // dangerous pairs. Equality of the counts proves completeness.
        require(total == expected);
    }
    require(bool(std::cin));
    std::cout << n << " quadratic cosets, " << comparisons
              << " support comparisons in " << tasks << " tests\n";
}
