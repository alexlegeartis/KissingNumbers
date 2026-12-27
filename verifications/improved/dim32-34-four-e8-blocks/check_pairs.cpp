// Optional direct check of verify.py --export output, independent of the block structure.
// Compile with a C++17 compiler. OpenMP is optional.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Point {
    std::int8_t x[34]{};
};

int dot(const Point& a, const Point& b) {
    int s = 0;
    for (int i = 0; i < 32; ++i) s += a.x[i] * b.x[i];
    return s + a.x[32] * (8*b.x[32] + 4*b.x[33])
             + a.x[33] * (4*b.x[32] + 8*b.x[33]);
}

void check(const std::string& directory, int dim, int n) {
    std::ifstream input(directory + "/d" + std::to_string(dim) + ".bin", std::ios::binary);
    std::vector<Point> v(n);
    for (auto& p : v) {
        if (!input.read(reinterpret_cast<char*>(p.x), dim))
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
            if (s > largest) largest = s;
            contacts += (s == 16);
        }
    }
    if (largest > 16) throw std::runtime_error("pair exceeds the angle bound");
    std::cout << "PASS " << dim << "D  " << n << " points  " << 1LL*n*(n-1)/2
              << " pairs  maximum dot " << largest << "  " << contacts << " contacts"
              << std::endl;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: check_pairs EXPORT_DIRECTORY\n";
        return 2;
    }
    check(argv[1], 32, 420544);
    check(argv[1], 33, 423042);
    check(argv[1], 34, 426054);
}
