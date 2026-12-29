// Exhaustive integer comparison of the exported points. No block assumptions.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Point {
    std::array<std::int8_t, 32> body;
    int a, b, c, u, v, w, radical;
};

static int rational(const Point& p, const Point& q) {
    int value = 0;
    for (int i = 0; i < 32; ++i) value += p.body[i] * q.body[i];
    return value + p.u*q.a + p.v*q.b + p.w*q.c;
}

// Test r + s sqrt(2) <= 16. The int8 input keeps the squares within int64.
static bool separated(int r, int s) {
    const std::int64_t gap = 16 - r;
    if (s == 0) return gap >= 0;
    if (s > 0) return gap >= 0 && gap*gap >= 2LL*s*s;
    return gap >= 0 || gap*gap <= 2LL*s*s;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: check_pairs DIMENSION COUNT FILE\n";
        return 2;
    }
    const int d = std::stoi(argv[1]), n = std::stoi(argv[2]);
    if ((d != 31 && d != 34 && d != 35) || n < 2) throw std::runtime_error("invalid arguments");
    std::ifstream input(argv[3], std::ios::binary);
    std::vector<Point> rows(n);
    for (auto& p : rows) {
        std::int8_t tail[3]{};
        input.read(reinterpret_cast<char*>(p.body.data()), d == 31 ? 31 : 32);
        if (d == 31) p.body[31] = p.body[30];
        else input.read(reinterpret_cast<char*>(tail), 3);
        if (!input) throw std::runtime_error("short file");
        p.a = tail[0];
        p.b = tail[1];
        p.c = tail[2];
        p.u = d == 35 ? p.a : 8*p.a + 4*p.b;
        p.v = d == 35 ? p.b : 4*p.a + 8*p.b;
        p.w = d == 35 ? p.c : 16*p.c;
        p.radical = d == 35 ? 0 : 4*(2*p.a + p.b);
        if (rational(p,p) != 32 || p.radical*p.c != 0)
            throw std::runtime_error("wrong squared norm");
    }
    if (input.peek() != std::char_traits<char>::eof()) throw std::runtime_error("long file");
    long long close = 0, contacts = 0, antipodes = 0;
    #pragma omp parallel for schedule(dynamic,32) reduction(+:close,contacts,antipodes)
    for (int i = 1; i < n; ++i) {
        const Point& p = rows[i];
        for (int j = 0; j < i; ++j) {
            const Point& q = rows[j];
            const int r = rational(p,q);
            const int s = p.radical*q.c + q.radical*p.c;
            close += !separated(r,s);
            contacts += r == 16 && s == 0;
            antipodes += r == -32 && s == 0;
        }
    }
    if (close || !contacts || 2*antipodes != n)
        throw std::runtime_error("separation, contacts or antipodes");
    std::cout << "PASS  " << d << "D  " << n << " points  " << 1LL*n*(n-1)/2
              << " pairs  maximum dot 16  " << contacts << " contacts  "
              << antipodes << " antipodes\n";
}
