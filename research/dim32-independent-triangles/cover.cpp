// Enumerate the surviving sign orbits with four nonzero blocks.
// completion.py supplies exact local maxima, products, and feasible norm patterns.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::array<std::int32_t, 4>;
using Bits = std::uint64_t;
struct Row {
    std::uint8_t norm, flat[15], score[1201];
};
static_assert(sizeof(Row) == 1217 && sizeof(Word) == 16);
std::vector<Row> rows(94321);
std::vector<int> by_norm[9];
std::vector<Word> missing[4], roots;

bool pair_ok(const Row& a, const Row& b) {
    for (int s = 0; s < 15; ++s)
        if (a.flat[s] + b.flat[s] > 8) return false;
    return true;
}

struct Filter {
    int width, norm;
    std::vector<Bits> neighbors, caps;
    int maximum[1201] = {};

    // Bit b is set if the b-th local vector of this norm has score <= h at ray p.
    const Bits* cap(int p, int h) const {
        return caps.data() + (7*p + h)*width;
    }

    void init(int t) {
        norm = t;
        const int count = by_norm[t].size();
        width = (count + 63)/64;
        caps.resize(1201*7*width);
        neighbors.resize(rows.size()*width);
        for (int p = 1; p <= 1200; ++p) {
            for (int b = 0; b < count; ++b) {
                int value = rows[by_norm[t][b]].score[p];
                if (value > 6) throw std::runtime_error("local score");
                maximum[p] = std::max(maximum[p], value);
                for (int h = value; h <= 6; ++h)
                    caps[(7*p + h)*width + b/64] |= Bits{1} << (b%64);
            }
        }
        // Each of the two largest norms is at least 3 in the input patterns.
        #pragma omp parallel for schedule(dynamic,32)
        for (int a = 0; a < static_cast<int>(rows.size()); ++a) {
            if (rows[a].norm < 3) continue;
            for (int b = 0; b < count; ++b)
                if (pair_ok(rows[a], rows[by_norm[t][b]]))
                    neighbors[a*width + b/64] |= Bits{1} << (b%64);
        }
    }
};
Filter filters[6];

struct Triple {
    int a, b, c;
};

// With a and b fixed, the products omitting the fourth position each give
// just one upper limit on the local score in the third position.
struct Extension {
    const Filter& filter;
    std::vector<Triple> constraints;
    std::vector<Bits> bits;
    std::vector<int> active, result;

    Extension(int i, int j, int k, int omitted, int t)
        : filter(filters[t]), bits(filter.width), active(filter.width) {
        for (auto v : missing[omitted]) constraints.push_back({v[i], v[j], v[k]});
    }

    void find(int a, int b) {
        result.clear();
        int count = 0;
        const auto first = filter.neighbors.data() + filter.width*a;
        const auto second = filter.neighbors.data() + filter.width*b;
        for (int r = 0; r < filter.width; ++r) {
            bits[r] = first[r] & second[r];
            if (bits[r]) active[count++] = r;
        }
        for (auto e : constraints) {
            int h = 8 - rows[a].score[e.a] - rows[b].score[e.b];
            if (h >= filter.maximum[e.c]) continue;
            if (h < 0) return;
            const auto mask = filter.cap(e.c, h);
            int next = 0;
            for (int r = 0; r < count; ++r) {
                int s = active[r];
                bits[s] &= mask[s];
                if (bits[s]) active[next++] = s;
            }
            count = next;
            if (!count) return;
        }
        for (int r = 0; r < count; ++r) {
            int s = active[r];
            for (Bits q = bits[s]; q; q &= q-1)
                result.push_back(by_norm[filter.norm][64*s + __builtin_ctzll(q)]);
        }
    }
};

bool blocked(const Word& t, const std::vector<Word>& products) {
    const auto a = rows[t[0]].score, b = rows[t[1]].score;
    const auto c = rows[t[2]].score, d = rows[t[3]].score;
    for (auto v : products)
        if (a[v[0]] + b[v[1]] + c[v[2]] + d[v[3]] > 8) return true;
    return false;
}

void search(const Word& shape, std::ofstream& output) {
    Word order = {0, 1, 2, 3};
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
        return shape[a] > shape[b];
    });
    const auto [i, j, k, l] = order;
    if (shape[j] < 3 || shape[k] > 5 || shape[l] < 1)
        throw std::runtime_error("unexpected norm pattern");
    #pragma omp parallel
    {
        Extension left(i, j, k, l, shape[k]), right(i, j, l, k, shape[l]);
        std::vector<Word> survivors;
        #pragma omp for schedule(dynamic,4)
        for (int a : by_norm[shape[i]]) {
            for (int b : by_norm[shape[j]]) {
                if (!pair_ok(rows[a], rows[b])) continue;
                left.find(a, b);
                if (left.result.empty()) continue;
                right.find(a, b);
                for (int u : left.result) for (int v : right.result) {
                    if (!pair_ok(rows[u], rows[v])) continue;
                    Word t;
                    t[i] = a;
                    t[j] = b;
                    t[k] = u;
                    t[l] = v;
                    if (blocked(t, missing[i]) || blocked(t, missing[j])) continue;
                    if (!blocked(t, roots)) survivors.push_back(t);
                }
            }
        }
        #pragma omp critical
        {
            if (!survivors.empty())
                output.write(reinterpret_cast<const char*>(survivors.data()), 16*survivors.size());
        }
    }
}

template<typename T>
void read(std::ifstream& in, T* p, std::size_t n) {
    if (!in.read(reinterpret_cast<char*>(p), sizeof(T)*n)) throw std::runtime_error("short input");
}

int main(int argc, char** argv) {
    if (argc != 3) throw std::runtime_error("usage: cover input output");
    std::ifstream in(argv[1], std::ios::binary);
    std::ofstream out(argv[2], std::ios::binary);
    std::int32_t sizes[3];
    read(in, sizes, 3);
    read(in, rows.data(), rows.size());
    for (int a = 0; a < static_cast<int>(rows.size()); ++a)
        by_norm[rows[a].norm].push_back(a);
    for (int r = 0; r < sizes[0]; ++r) {
        Word v;
        read(in, &v, 1);
        auto empty = std::find(v.begin(), v.end(), 0);
        if (empty == v.end()) throw std::runtime_error("triangle support");
        missing[empty - v.begin()].push_back(v);
    }
    roots.resize(sizes[1]);
    read(in, roots.data(), roots.size());
    std::vector<Word> shapes(sizes[2]);
    read(in, shapes.data(), shapes.size());
    if (in.peek() != -1) throw std::runtime_error("trailing data");
    for (int t = 1; t <= 5; ++t) filters[t].init(t);
    for (auto shape : shapes) search(shape, out);
    out.close();
    if (!out) throw std::runtime_error("output error");
}
