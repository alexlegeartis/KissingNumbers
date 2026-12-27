// Verify the exported signed-byte coordinates with no knowledge of the construction.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Point = std::array<std::int8_t, 32>;

int dot(const Point& a, const Point& b) {
    int s = 0;
    for (int k = 0; k < 32; ++k) s += a[k] * b[k];
    return s;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: check_pairs d32.bin\n";
        return 2;
    }
    constexpr int n = 430848;
    std::ifstream input(argv[1], std::ios::binary);
    std::vector<Point> v(n);
    for (auto& p : v) {
        if (!input.read(reinterpret_cast<char*>(p.data()), 32))
            throw std::runtime_error("missing or incomplete coordinate file");
        if (dot(p, p) != 32) throw std::runtime_error("incorrect squared norm");
    }
    if (input.peek() != std::char_traits<char>::eof())
        throw std::runtime_error("unexpected trailing data");

    int largest = -32;
    long long contacts = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(max:largest) reduction(+:contacts)
    for (int i = 1; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            const int s = dot(v[i], v[j]);
            largest = std::max(largest, s);
            contacts += (s == 16);
        }
    }
    if (largest > 16) throw std::runtime_error("pair exceeds the angle bound");
    std::cout << "PASS 32D  " << n << " points  " << 1LL*n*(n-1)/2
              << " pairs  maximum dot " << largest << "  " << contacts << " contacts\n";
}
