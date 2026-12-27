// Verify the exported signed-byte coordinates. No orbit or packet data are used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Path = std::filesystem::path;
using Row = std::array<std::int8_t, 40>;
using Gram = std::array<std::array<int, 40>, 40>;

void read_block(Gram &g, const Path &path, int first, int size) {
    std::ifstream input(path);
    for (int i = first; i < first + size; ++i) {
        for (int j = first; j < first + size; ++j) {
            int &x = g[i][j];
            if (!(input >> x) || x < -8 || x > 8) throw std::runtime_error("invalid Gram entry");
            if (j < i && x != g[j][i]) throw std::runtime_error("asymmetric Gram matrix");
        }
    }
    input >> std::ws;
    if (!input.eof()) throw std::runtime_error("trailing Gram data");
}

int dot(const Row &a, const Row &b) {
    int value = 0;
    for (int j = 0; j < 40; ++j) value += int(a[j]) * b[j];
    return value;
}

struct Result {
    std::vector<Row> rows;
    long long contacts = 0;
    int maximum = -32;
};

Result check(const Path &path, int d, int n, int norm, const Gram &g, const Result &base) {
    std::ifstream input(path, std::ios::binary);
    std::vector<Row> rows(n), dual(n);
    const int prefix = static_cast<int>(base.rows.size());
    for (int i = 0; i < n; ++i) {
        if (!input.read(reinterpret_cast<char *>(rows[i].data()), d))
            throw std::runtime_error("short file");
        if (i < prefix && rows[i] != base.rows[i]) throw std::runtime_error("base mismatch");
        for (int j = 0; j < d; ++j) {
            int value = 0;
            for (int k = 0; k < d; ++k) value += rows[i][k] * g[k][j];
            if (value < -128 || value > 127) throw std::runtime_error("dual overflow");
            dual[i][j] = value;
        }
        if (dot(rows[i], dual[i]) != norm) throw std::runtime_error("incorrect squared norm");
    }
    if (input.peek() != std::char_traits<char>::eof()) throw std::runtime_error("long file");
    int maximum = base.maximum;
    long long contacts = base.contacts;
    #pragma omp parallel for schedule(dynamic, 32) reduction(max:maximum) reduction(+:contacts)
    for (int i = prefix; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            const int v = dot(dual[i], rows[j]);
            maximum = std::max(maximum, v);
            contacts += (2 * v == norm);
        }
    }
    if (2 * maximum > norm) throw std::runtime_error("pair exceeds angle bound");
    std::cout << "PASS  " << path.filename().string() << "  " << n << " points  "
              << 1LL * n * (n - 1) / 2 << " pairs  maximum dot " << maximum
              << "  " << contacts << " contacts" << std::endl;
    return {std::move(rows), contacts, maximum};
}

int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "usage: check_pairs points_directory\n";
        return 2;
    }
    const Path dir(argv[1]);
    Gram euclidean{}, g{};
    for (int j = 0; j < 36; ++j) euclidean[j][j] = 1;
    check(dir / "d36.bin", 36, 533592, 32, euclidean, {});
    for (int i = 0; i < 36; i += 12) read_block(g, dir / "gram12.txt", i, 12);
    const auto base = check(dir / "ct36.bin", 36, 508194, 12, g, {});
    const int sizes[] = {511866, 518766, 527588, 541932};
    for (int d = 37; d <= 40; ++d) {
        const auto suffix = std::to_string(d);
        read_block(g, dir / ("tail" + suffix + ".txt"), 36, d - 36);
        check(dir / ("ct" + suffix + ".bin"), d, sizes[d - 37], 12, g, base);
    }
}
