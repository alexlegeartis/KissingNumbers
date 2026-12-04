#include "../40_48_affine_exchanges_20261122/qr_shortening.hpp"
#include <cstdint>
#include <cstdlib>
#include <omp.h>

namespace {
constexpr unsigned all_tags = 511;
constexpr Word original_cut = 255;
int choose[41][10];
std::array<std::vector<uint16_t>, 8> cover;
std::vector<Word> dodecads, weight16;

unsigned relevant_tags(Word w) {
    unsigned m = w & original_cut;
    int k = std::popcount(m);
    return k == 0 ? all_tags : k <= 2 ? (m << 1) | (k == 1) : 0;
}

void mark_subsets(int size, const int* coordinates, int prefix,
                  int left, int rank, unsigned tags) {
    if (!left) {
        cover[size][rank] |= tags;
        return;
    }
    for (int j = left - 1; j < prefix; ++j)
        mark_subsets(size, coordinates, j, left - 1,
                     rank + choose[coordinates[j]][left], tags);
}

void build_cover(int total_overlap) {
    for (int r = total_overlap - 2; r <= total_overlap; ++r)
        cover[r].assign(choose[40][r], 0);
    for (Word w : dodecads) {
        int coordinates[12], n = 0;
        for (Word v = w >> 8; v; v &= v - 1)
            coordinates[n++] = std::countr_zero(v);
        int r = total_overlap - (12 - n);
        mark_subsets(r, coordinates, n, r, 0, relevant_tags(w));
    }
}

template<int remaining>
void gather(int size, int prefix, const int* coordinates,
            int rank, unsigned& tags) {
    if constexpr (!remaining) {
        tags |= cover[size][rank];
    } else {
        for (int j = remaining - 1; j < prefix && tags != all_tags; ++j)
            gather<remaining - 1>(size, j, coordinates,
                rank + choose[coordinates[j]][remaining], tags);
    }
}

struct Exception {
    Word head;
    unsigned missing;
    bool operator<(const Exception& b) const { return head < b.head; }
};

std::vector<Exception> enumerate(int h, int max_d, int threads) {
    uint64_t count = 0;
    std::vector<Exception> open;
    #pragma omp parallel for reduction(+:count) num_threads(threads) schedule(dynamic,1)
    for (int top = h - 1; top < 40; ++top) {
        std::vector<Exception> found;
        Word v = bit(h - 1) - 1, lim = bit(top);
        while (v < lim) {
            Word head = v | lim;
            int coordinates[9], n = 0;
            for (Word z = head; z; z &= z - 1)
                coordinates[n++] = std::countr_zero(z);
            unsigned tags = 0;
            if (max_d == 6) {
                gather<4>(4, h, coordinates, 0, tags);
                if (tags != all_tags) gather<5>(5, h, coordinates, 0, tags);
                if (tags != all_tags) gather<6>(6, h, coordinates, 0, tags);
            } else {
                gather<5>(5, h, coordinates, 0, tags);
                if (tags != all_tags) gather<6>(6, h, coordinates, 0, tags);
                if (tags != all_tags) gather<7>(7, h, coordinates, 0, tags);
            }
            if (tags != all_tags) found.push_back({head, all_tags ^ tags});
            ++count;
            Word lo = v & -v, hi = v + lo;
            v = hi + (((hi ^ v) / lo) >> 2);
        }
        #pragma omp critical
        open.insert(open.end(), found.begin(), found.end());
    }
    assert(count == uint64_t(choose[40][h]));
    std::sort(open.begin(), open.end());
    std::cout << "head width " << h << ", subsets " << count
              << ", exceptions " << open.size() << '\n';
    return open;
}

void check_frame(Exception e, int expected_n, int expected_diag_bound) {
    assert(std::has_single_bit(e.missing));
    std::array<bool, 256> seen{};
    for (const auto* shell : {&dodecads, &weight16})
        for (Word w : *shell) {
            if (!(relevant_tags(w) & e.missing)) continue;
            Word H = e.head << 8;
            if (std::popcount(w & ~(H | original_cut)) != 6) continue;
            seen[_pext_u64(w, H)] = true;
        }
    int g[8][8]{}, n = 0;
    for (unsigned q = 0; q < seen.size(); ++q) {
        if (!seen[q]) continue;
        ++n;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                g[i][j] += ((q >> i ^ q >> j) & 1) ? -1 : 1;
    }
    int lower = n;
    for (int i = 0; i < 8; ++i) {
        int s = g[i][i];
        for (int j = 0; j < 8; ++j)
            if (i != j) s -= std::abs(g[i][j]);
        lower = std::min(lower, s);
    }
    assert(n == expected_n && lower == expected_diag_bound);
    // For 0 < rho <= 4, (sqrt(10(32+rho^2))-20)/rho is increasing,
    // with terminal value strictly below 23/48.
    assert(400 > 320); // Derivative sign after squaring.
    assert(480 * 144 < 263 * 263);
    assert(lower * 48 * 48 > n * 23 * 23);
    std::cout << "head mask " << e.head << ", tag " << std::countr_zero(e.missing)
              << ", distance-six patterns " << n
              << ", frame lower bound " << lower << '\n';
}
}

int main(int argc, char** argv) {
    const int threads = argc >= 2 ? std::atoi(argv[1]) : 1;
    assert(threads > 0);
    Code qr;
    std::vector<Word> basis;
    for (Word w : qr.pivots) if (w) basis.push_back(w);
    Word w = 0;
    int all = 0;
    for (int i = 1; i < (1 << 24); ++i) {
        w ^= basis[std::countr_zero(unsigned(i))];
        int k = std::popcount(w);
        if (k == 12) {
            ++all;
            if (relevant_tags(w)) dodecads.push_back(w);
        }
        if (k == 16 && relevant_tags(w)) weight16.push_back(w);
    }
    assert(all == 17296);
    for (int i = 0; i <= 40; ++i) {
        choose[i][0] = 1;
        for (int j = 1; j <= 9 && i; ++j)
            choose[i][j] = choose[i-1][j] + choose[i-1][j-1];
    }
    // Squared head-radius caps are 14, 221/20, 16, and 13.
    // Products b-2d on the body alone are strictly outside the angle bound.
    assert(10*(34+14) < 22*22);
    assert(200*33 + 10*221 < 20*21*21);
    assert(10*(32+16) < 22*22);
    assert(10*(31+13) < 21*21);
    build_cover(6);
    assert(enumerate(6, 6, threads).empty());
    assert(enumerate(7, 6, threads).empty());
    build_cover(7);
    auto eight = enumerate(8, 5, threads);
    assert(eight.size() == 2 && eight[0].head == 4345300358ULL
        && eight[0].missing == 32 && eight[1].head == 88055231040ULL
        && eight[1].missing == 1);
    check_frame(eight[0], 111, 26);
    check_frame(eight[1], 63, 32);
    assert(enumerate(9, 5, threads).empty());
    std::cout << "All four antipodal exchange gates pass.\n";
}
