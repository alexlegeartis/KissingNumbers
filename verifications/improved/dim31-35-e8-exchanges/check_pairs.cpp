// Exhaustive check of the signed-byte exports. No product or symmetry assumptions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Point {
    std::array<std::int8_t, 32> body{};
    int a, b, c, u, v;
};

static int dot(const Point& p, const Point& q) {
    int sum = 0;
    for (int i = 0; i < 32; ++i) sum += p.body[i] * q.body[i];
    return sum + p.u*q.a + p.v*q.b + p.c*q.c;
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: check_pairs DIMENSION COUNT FILE\n";
        return 2;
    }
    const int d = std::stoi(argv[1]), n = std::stoi(argv[2]);
    if (d < 31 || d > 35 || n < 2) throw std::runtime_error("invalid arguments");
    std::ifstream input(argv[3], std::ios::binary);
    std::vector<Point> rows(n);
    for (auto& p : rows) {
        std::int8_t tail[3]{};
        input.read(reinterpret_cast<char*>(p.body.data()), std::min(d, 32));
        if (d == 31) p.body[31] = p.body[30];
        if (d > 32) input.read(reinterpret_cast<char*>(tail), d - 32);
        p.a = tail[0];
        p.b = tail[1];
        p.c = tail[2];
        p.u = d == 35 ? p.a : 8*p.a + 4*p.b;
        p.v = d == 35 ? p.b : 4*p.a + 8*p.b;
        if (!input || dot(p, p) != 32) throw std::runtime_error("short file or wrong norm");
    }
    if (input.peek() != std::char_traits<char>::eof()) throw std::runtime_error("long file");
    int maximum = -32;
    long long contacts = 0, antipodes = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(max:maximum) reduction(+:contacts,antipodes)
    for (int i = 1; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            const int v = dot(rows[i], rows[j]);
            maximum = std::max(maximum, v);
            contacts += v == 16;
            antipodes += v == -32;
        }
    }
    if (maximum != 16 || 2*antipodes != n) throw std::runtime_error("separation or antipodes");
    std::cout << "PASS  " << d << "D  " << n << " points  " << 1LL*n*(n-1)/2
              << " pairs  maximum dot " << maximum << "  " << contacts << " contacts  "
              << antipodes << " antipodes\n";
}
