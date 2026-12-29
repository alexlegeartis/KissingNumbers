// Check additional signed triples by direct Leech products.
// The Python driver verifies labels, normalizations and threshold matrices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled
#endif

using namespace std;
using Byte = uint8_t;
using Id = int32_t;
constexpr int NL = 4096 * 24;
constexpr int WIDTH = 13824;
constexpr int SHIFTS = 338;
constexpr int WORDS = NL / 64;
struct Line {
    int8_t a[24];
    int product(const Line &other) const {
        int p = 0;
        for (int j = 0; j < 24; ++j)
            p += int(a[j]) * int(other.a[j]);
        return abs(p); // eight times the absolute Leech product
    }
};
using Triple = array<Id, 3>;
struct Row {
    Triple roots;
    Id tail;
};
struct Pair {
    Id i, j;
    const Line *x, *y;
};
struct Positions {
    Id first, second, i, j;
};
static_assert(sizeof(Line) == 24 && sizeof(Row) == 16 && sizeof(Positions) == 16);

template <class T> void read_all(ifstream &f, T *p, size_t n) {
    if (!f.read(reinterpret_cast<char *>(p), n * sizeof(T)))
        throw runtime_error("truncated replay input");
}
template <class T> vector<T> read_list(ifstream &f, size_t n) {
    vector<T> v(n);
    read_all(f, v.data(), n);
    return v;
}

vector<Line> root, six, eight;
vector<Triple> base;
vector<Positions> layout;
vector<Id> phase, first6, first4;
using Bits = array<uint64_t, WORDS>;
vector<Bits> twos;
void init(ifstream &f) {
    root = read_list<Line>(f, NL);
    six = read_list<Line>(f, 3 * 4096);
    eight = read_list<Line>(f, 3 * 4096 * 24);
    base = read_list<Triple>(f, SHIFTS * WIDTH);
    layout = read_list<Positions>(f, 6);
    phase = read_list<Id>(f, SHIFTS);
    first6 = read_list<Id>(f, 3 * 1024);
    first4 = read_list<Id>(f, 6 * 24);
    for (auto v : base)
        for (int r : v)
            assert(24 <= r && r < NL);
    for (auto x : phase)
        assert(0 <= x && x < 4096);
    for (auto x : first6)
        assert(0 <= x && x < 4096);
    for (int j = 0; j < 72; j++)
        assert(0 <= first4[j] && first4[j] < 4096);
    for (auto a : layout)
        for (int k : {a.first, a.second, a.i, a.j})
            assert(0 <= k && k < 3);

    // Every distinct pair of Leech root lines has absolute product at most two.
    // Store the equality case as bits so that no tolerance is needed.
    twos.resize(NL);
#pragma omp parallel for schedule(static)
    for (int i = 24; i < NL; i++) {
        for (int q = 0; q < WORDS; q++) {
            uint64_t word = 0;
            for (int k = 0; k < 64; k++) {
                int j = 64 * q + k;
                int p = root[i].product(root[j]);
                assert(p <= 16 || (i == j && p == 32));
                if (p == 16)
                    word |= uint64_t(1) << k;
            }
            twos[i][q] = word;
        }
    }
}

inline bool hit(const Bits &v, int j) {
    return (v[j / 64] >> (j % 64)) & 1;
}
inline int value(const Triple &a, const Triple &b) {
    int total = 0;
    for (int k = 0; k < 3; k++)
        total += root[a[k]].product(root[b[k]]);
    return total;
}

void dimension(ifstream &f, int d, int n, int m, int count) {
    assert(n > 0 && n <= 1200 && m > 0 && m < 20000 && count > 0 && count <= 3000000);
    auto address = read_list<Id>(f, n);
    auto t = read_list<Byte>(f, n * WIDTH);
    auto a = read_list<Byte>(f, n * 3072);
    auto b = read_list<Byte>(f, n * 3456);
    auto extra = read_list<Row>(f, count);
    auto limits = read_list<Byte>(f, size_t(m) * (n + m));
    vector<vector<Triple>> groups(n + m);
    vector<vector<Pair>> other(n);
    for (int l = 0; l < n; l++) {
        int p = address[l] % SHIFTS, c = address[l] / SHIFTS;
        assert(0 <= address[l] && address[l] < 3 * SHIFTS);
        for (int v = 0; v < WIDTH; v++)
            if (t[l * WIDTH + v]) {
                auto row = base[p * WIDTH + v];
                rotate(row.begin(), row.begin() + c, row.end());
                groups[l].push_back(row);
            }
        // Each occupied sign mask needs only one comparison. The new
        // triples contain all signs, so the worst product is the sum
        // of absolute block products, regardless of the older signs.
        auto take = [&](Positions z, const Line *x, const Line *y) {
            other[l].push_back({(z.i + 3 - c) % 3, (z.j + 3 - c) % 3, x, y});
        };
        for (int j = 0; j < 3072; j++)
            if (a[l * 3072 + j]) {
                auto z = layout[j / 1024];
                int u = first6[j];
                take(z, &six[z.first * 4096 + u], &six[z.second * 4096 + (u ^ phase[p])]);
            }
        for (int j = 0; j < 3456; j++)
            if (b[l * 3456 + j]) {
                auto z = layout[j / 576];
                int line = (j / 24) % 24;
                int u = first4[z.first * 24 + line];
                int oldroot = first4[72 + z.first * 24 + line];
                assert(24 <= oldroot && oldroot < NL);
                take(z, &root[oldroot], &eight[(z.second * 4096 + (u ^ phase[p])) * 24 + j % 24]);
            }
    }
    for (auto &row : extra) {
        assert(0 <= row.tail && row.tail < m);
        for (int x : row.roots)
            assert(24 <= x && x < NL);
        groups[n + row.tail].push_back(row.roots);
    }
    // A product above six requires at least one common line. Match
    // such lines first, including across different profiles of shifts.
    struct Ref {
        int g, j;
    };
    vector<vector<Ref>> matches(3 * NL);
    for (int g = 0; g < n + m; g++)
        for (int j = 0; j < int(groups[g].size()); j++)
            for (int k = 0; k < 3; k++)
                matches[k * NL + groups[g][j][k]].push_back({g, j});

#pragma omp parallel for schedule(dynamic, 1)
    for (int u = 0; u < m; u++) {
        if (groups[n + u].empty())
            continue;
        auto limit = limits.data() + size_t(u) * (n + m);
        for (int v = 0; v < n + m; v++) {
            assert(limit[v] >= 4 && limit[v] <= 12);
            if (v < n)
                assert(limit[v] >= 5);
        }
        for (int i = 0; i < int(groups[n + u].size()); i++) {
            const auto &x = groups[n + u][i];
            for (int k = 0; k < 3; k++)
                for (auto r : matches[k * NL + x[k]]) {
                    if (r.g == n + u && i == r.j)
                        continue;
                    assert(value(x, groups[r.g][r.j]) <= 8 * limit[r.g]);
                }
        }
        for (int v = 0; v < n + m; v++) {
            if (limit[v] >= 6 || v > n + u)
                continue;
            for (int i = 0; i < int(groups[n + u].size()); i++) {
                const auto &x = groups[n + u][i];
                if (limit[v] == 5) {
                    const Bits &p = twos[x[0]], &q = twos[x[1]], &r = twos[x[2]];
                    for (const auto &y : groups[v]) {
                        assert(!(hit(p, y[0]) && hit(q, y[1]) && hit(r, y[2])));
                    }
                } else {
                    for (int j = 0; j < int(groups[v].size()); j++) {
                        if (v == n + u && i == j)
                            continue;
                        assert(value(x, groups[v][j]) <= 8 * limit[v]);
                    }
                }
                // Outside K a root has product at most 2 with the
                // old norm-four component. The bounds for 6 and 8
                // are 3 and 4 by the Leech minimum. Hence only a
                // limit of 5 can obstruct a two-block comparison.
                if (v < n)
                    for (auto &h : other[v]) {
                        assert(root[x[h.i]].product(*h.x) + root[x[h.j]].product(*h.y) <= 40);
                    }
            }
        }
    }
    cout << d << "D  " << count << " additional triples, " << 8LL * count << " points checked"
         << endl;
}

int main(int argc, char **argv) {
    assert(argc == 2);
    ifstream f(argv[1], ios::binary);
    init(f);
    size_t done = 0;
    while (f.peek() != EOF) {
        Id h[4];
        read_all(f, h, 4);
        dimension(f, h[0], h[1], h[2], h[3]);
        ++done;
    }
    assert(done);
}
