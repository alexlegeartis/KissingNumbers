// Verify the exported coordinates directly in the ordinary Euclidean metric.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Point { std::int8_t x[32]{}; };

int dot(const Point& a, const Point& b) {
    int value = 0;
    for (int j = 0; j < 32; ++j) value += a.x[j] * b.x[j];
    return value;
}

int main(int argc, char** argv) {
    const bool variant = argc == 3 && std::string(argv[1]) == "--variant";
    if (argc != 2 && !variant) {
        std::cerr << "Usage: check_pairs [--variant] FILE\n";
        return 2;
    }
    constexpr int n = 232936;
    std::ifstream input(argv[argc-1], std::ios::binary);
    std::vector<Point> v(n);
    for (auto& p : v) {
        if (!input.read(reinterpret_cast<char*>(p.x), 29))
            throw std::runtime_error("missing or incomplete point file");
        if (dot(p, p) != 128) throw std::runtime_error("incorrect squared norm");
    }
    if (input.peek() != std::char_traits<char>::eof())
        throw std::runtime_error("unexpected trailing data");
    int largest = -128;
    long long contacts = 0, antipodes = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(max:largest) reduction(+:contacts,antipodes)
    for (int i = 1; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            const int s = dot(v[i], v[j]);
            if (s > largest) largest = s;
            contacts += (s == 64);
            antipodes += (s == -128);
        }
    }
    if (largest != 64 || (!variant && (contacts != 395142688 || 2*antipodes != n)))
        throw std::runtime_error("pair statistics differ");
    std::cout << "PASS 29D  " << n << " points  " << 1LL*n*(n-1)/2
              << " pairs  maximum dot " << largest << "  " << contacts << " contacts  "
              << antipodes << " antipodal pairs\n";
}
