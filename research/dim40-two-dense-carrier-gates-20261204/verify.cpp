#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using Word = std::uint64_t;

void check(bool ok) {
    if (!ok) std::abort();
}

std::vector<Word> echelon(const std::vector<Word>& rows, int n) {
    std::vector<Word> pivot(n);
    for (Word x : rows) {
        while (x) {
            const int j = std::bit_width(x) - 1;
            if (pivot[j]) x ^= pivot[j];
            else {
                pivot[j] = x;
                break;
            }
        }
    }
    return pivot;
}

int dimension(const std::vector<Word>& pivot) {
    return std::count_if(pivot.begin(), pivot.end(), [](Word x) { return x != 0; });
}

std::array<int, 41> covering_histogram(
    int n, const std::vector<Word>& kernel, const std::vector<Word>& offsets
) {
    const auto pivot = echelon(kernel, n);
    check(dimension(pivot) == static_cast<int>(kernel.size()));
    const auto syndrome = [&](Word x) {
        for (int j = n - 1; j >= 0; --j) {
            if ((x >> j & 1) && pivot[j]) x ^= pivot[j];
        }
        unsigned out = 0, k = 0;
        for (int j = 0; j < n; ++j) {
            if (!pivot[j]) {
                out |= unsigned(x >> j & 1) << k;
                ++k;
            }
        }
        return out;
    };
    const unsigned size = 1U << (n - kernel.size());
    std::vector<std::uint8_t> d(size, 40);
    for (Word u : offsets) {
        const auto key = syndrome(u);
        check(d[key] != 0);
        d[key] = 0;
    }
    for (int j = 0; j < n; ++j) {
        const unsigned a = syndrome(Word(1) << j);
        if (!a) continue;
        const unsigned bit = 1U << (std::bit_width(a) - 1);
        for (unsigned block = 0; block < size; block += 2 * bit) {
            for (unsigned x = block; x < block + bit; ++x) {
                unsigned y = x ^ a;
                const int dx = d[x], dy = d[y];
                d[x] = std::min(dx, dy + 1);
                d[y] = std::min(dy, dx + 1);
            }
        }
    }
    std::array<int, 41> hist{};
    for (auto v : d) ++hist[v];
    return hist;
}

int minimum_weight(const std::vector<Word>& basis) {
    std::vector<Word> span{0};
    int best = 64;
    for (Word x : basis) {
        const unsigned count = span.size();
        for (unsigned i = 0; i < count; ++i) {
            const Word y = x ^ span[i];
            best = std::min(best, std::popcount(y));
            span.push_back(y);
        }
    }
    return best;
}

int main() {
    // Carder's QR48 mother from nonzero quadratic residues modulo 47.
    Word qr = 0;
    for (int j = 1; j < 47; ++j) qr |= Word(1) << ((j*j) % 47);
    std::vector<Word> rows;
    constexpr Word mask = (Word(1) << 47) - 1;
    for (int j = 0; j < 47; ++j) {
        const Word w = ((qr << j) | (qr >> (47 - j))) & mask;
        rows.push_back(w | (Word(std::popcount(w) % 2) << 47));
    }
    rows = echelon(rows, 48);
    std::erase(rows, Word(0));
    check(rows.size() == 24);
    std::vector<Word> heads;
    for (int i = 0; i < 8; ++i) {
        auto it = std::find_if(rows.begin(), rows.end(), [i](Word x) { return x >> i & 1; });
        check(it != rows.end());
        const Word x = *it;
        rows.erase(it);
        for (auto& y : rows) if (y >> i & 1) y ^= x;
        for (auto& y : heads) if (y >> i & 1) y ^= x;
        heads.push_back(x);
    }
    check(rows.size() == 16);
    for (auto& x : rows) {
        check((x & 255) == 0);
        x >>= 8;
    }
    std::vector<Word> offsets{0};
    for (int i = 0; i < 8; ++i) {
        check((heads[i] & 255) == (Word(1) << i));
        offsets.push_back(heads[i] >> 8);
    }
    const auto qr_hist = covering_histogram(40, rows, offsets);
    check(qr_hist == std::array<int, 41>{9, 360, 7020, 88920, 822510, 4637690,
                                         8661332, 2557961, 1386, 28});

    // The pinned [36,16,10] Grassl carrier used in 38D and 39D.
    const std::vector<Word> grassl{
        22107734017, 40657289218, 44821725188, 33731903496,
        63733579792, 40410611744, 58870480960, 37175705728,
        26757562624, 23359209984, 63939019776, 732710912,
        50480025600, 43911241728, 66115174400, 14182383616,
    };
    // These rank and distance checks also guard against a mistyped generator.
    check(dimension(echelon(grassl, 36)) == 16 && minimum_weight(grassl) == 10);
    const auto grassl_hist = covering_histogram(36, grassl, {0});
    check(grassl_hist == std::array<int, 41>{1, 36, 630, 7140, 58905, 299858,
                                             462971, 217254, 1781});
    std::cout << "QR48 projection radius 9. Grassl carrier radius 8. Both histograms pass.\n";
}
