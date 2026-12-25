// Punctured covering radii for the binary sign layers in checks.txt.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint64_t;
static void check(bool b) {
    if (!b) throw std::runtime_error("certificate check failed");
}

struct Code {
    int n, size, balanced = 0;
    std::vector<int> col;
    std::vector<unsigned char> dist;
    std::array<int, 6> offset{};
    std::array<int, 4096> cube{};
    int threshold = 0, depth = 0;
    long long survivors = 0;

    explicit Code(int width) : n(width), size(1 << (n == 36 ? 20 : n == 32 ? 15 : 12)),
                               col(n), dist(size, 100) {
        check(n == 24 || n == 32 || n == 36);
        dist[0] = 0;
        for (int &c : col) {
            check(bool(std::cin >> c) && 0 < c && c < size);
            auto prev = dist;
            for (int s = 0; s < size; ++s)
                if (prev[s ^ c] + 1 < dist[s]) dist[s] = prev[s ^ c] + 1;
        }
        if (n == 36) {
            for (int &o : offset) check(bool(std::cin >> o) && 0 <= o && o < size);
            check(offset[0] == 0);
        } else {
            check(bool(std::cin >> balanced) && (balanced == 0 || balanced == 1));
        }
        const int radius = *std::max_element(dist.begin(), dist.end());
        check(radius == (n == 36 ? 8 : n == 32 ? 6 : 4));
    }

    // cube lists s plus the span of columns erased so far, with multiplicity.
    void visit(int k, Mask available) {
        const int length = 1 << k;
        if (k == depth) {
            ++survivors;
            check(n == 36 && depth == 7 && threshold == 6);
            // Any further erasure would have to decrease distance below 6.
            Mask extra = (Mask(1) << n) - 1;
            int closest = 99;
            for (int j = 0; j < length; ++j) {
                for (int o : offset)
                    closest = std::min(closest, int(dist[cube[j] ^ o]));
                if (dist[cube[j]] != 6) continue;
                for (Mask t = extra; t; t &= t - 1) {
                    int i = std::countr_zero(t);
                    if (dist[cube[j] ^ col[i]] < 6) extra &= ~(Mask(1) << i);
                }
            }
            check(std::popcount(extra) == 7 && closest <= 3);
            return;
        }
        while (std::popcount(available) >= depth - k) {
            int i = std::countr_zero(available);
            available &= available - 1;
            // In the balanced scan choose exactly three columns per block.
            if (depth == 12 && i / 8 != k / 3) {
                if (i / 8 > k / 3) break;
                continue;
            }
            int j = 0;
            for (; j < length; ++j) {
                int s = cube[j] ^ col[i];
                if (dist[s] < threshold) break;
                cube[length + j] = s;
            }
            if (j != length) continue;
            Mask next = available;
            if (k + 1 < depth) {
                for (j = length; j < 2 * length; ++j) {
                    if (dist[cube[j]] != threshold) continue;
                    for (Mask t = next; t; t &= t - 1) {
                        int h = std::countr_zero(t);
                        if (dist[cube[j] ^ col[h]] < threshold)
                            next &= ~(Mask(1) << h);
                    }
                }
            }
            visit(k + 1, next);
        }
    }

    void scan(int r, int erased) {
        threshold = r;
        depth = erased;
        survivors = 0;
        for (int s = 0; s < size; ++s) {
            // A projected covering radius >= r implies a projected distance
            // exactly r along a shortest path to the projected code.
            if (dist[s] != r) continue;
            cube[0] = s;
            Mask available = 0;
            for (int j = 0; j < n; ++j)
                if (dist[s ^ col[j]] >= r) available |= Mask(1) << j;
            visit(0, available);
        }
        if (n == 36 && erased == 7) check(survivors == 1468);
        else check(survivors == 0);
        std::cout << " " << erased << "/" << r << "/" << survivors;
    }
};

int main() {
    int n, count[37]{}, selected = 0;
    while (std::cin >> n) {
        Code c(n);
        std::cout << n << "D code " << ++count[n] << " (erased/threshold/survivors)";
        if (n == 24) {
            c.scan(4, 1);
            c.scan(3, 5);
            c.scan(2, 9);
        } else if (n == 32) {
            c.scan(6, 1);
            c.scan(5, 4);
            c.scan(4, 9);
            if (c.balanced) { ++selected; c.scan(3, 12); }
        } else {
            c.scan(8, 1);
            c.scan(7, 4);
            c.scan(6, 7);
        }
        std::cout << std::endl;
    }
    check(std::cin.eof() && count[24] == 1 && count[32] == 6 && count[36] == 1 && selected == 1);
}
