// Verify the exported coordinates directly in the metric diag(1,...,1,2).
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

struct Point { std::int8_t x[32]{}; };

int dot(const Point& a, const Point& b) {
    int value = 0;
    for (int j = 0; j < 32; ++j) value += a.x[j] * b.x[j];
    return value;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Provide the point file as a single argument\n";
        return 2;
    }
    constexpr int n = 277590;
    std::ifstream input(argv[1], std::ios::binary);
    std::vector<Point> v(n);
    for (auto& p : v) {
        if (!input.read(reinterpret_cast<char*>(p.x), 31))
            throw std::runtime_error("missing or incomplete point file");
        p.x[31] = p.x[30];
        if (dot(p, p) != 32) throw std::runtime_error("incorrect squared norm");
    }
    if (input.peek() != std::char_traits<char>::eof())
        throw std::runtime_error("unexpected trailing data");
    int largest = -32;
    long long contacts = 0, antipodes = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(max:largest) reduction(+:contacts,antipodes)
    for (int i = 1; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            const int s = dot(v[i], v[j]);
            if (s > largest) largest = s;
            contacts += (s == 16);
            antipodes += (s == -32);
        }
    }
    if (largest != 16 || contacts != 379985816 || 2*antipodes != n)
        throw std::runtime_error("pair statistics differ");
    std::cout << "PASS 31D  " << n << " points  " << 1LL*n*(n-1)/2
              << " pairs  maximum dot " << largest << "  " << contacts << " contacts  "
              << antipodes << " antipodal pairs\n";
}
