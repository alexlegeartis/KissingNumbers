#include <string>
// Read just the Euclidean coordinates and test every unordered pair.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Point = std::array<std::int8_t, 36>;

static int dot(const Point &p, const Point &q) {
  int sum = 0;
  for (int k = 0; k < 36; ++k)
    sum += int(p[k]) * q[k];
  return sum;
}

int main(int argc, char **argv) {
  if (argc != 2 && argc != 3) {
    std::cerr << "usage: check_pairs d36.bin [count]\n";
    return 2;
  }
  const int n = (argc == 3 ? std::stoi(argv[2]) : 547720);
  if (n != 547720 && n != 547544)
    return 2;
  std::ifstream input(argv[1], std::ios::binary);
  std::vector<Point> rows(n);
  for (auto &p : rows) {
    input.read(reinterpret_cast<char *>(p.data()), 36);
    if (!input || dot(p, p) != 32)
      throw std::runtime_error("short file or wrong norm");
  }
  if (input.peek() != std::char_traits<char>::eof())
    throw std::runtime_error("long file");
  int maximum = -32;
  long long contacts = 0, antipodes = 0;
#pragma omp parallel for schedule(dynamic, 32) reduction(max : maximum)        \
    reduction(+ : contacts, antipodes)
  for (int i = 1; i < n; ++i) {
    for (int j = 0; j < i; ++j) {
      const int v = dot(rows[i], rows[j]);
      maximum = std::max(maximum, v);
      contacts += v == 16;
      antipodes += v == -32;
    }
  }
  if (maximum != 16 || 2 * antipodes != n)
    throw std::runtime_error("separation or antipodes");
  std::cout << "PASS  36D  " << n << " points  " << 1LL * n * (n - 1) / 2
            << " pairs  maximum dot " << maximum << "  " << contacts
            << " contacts  " << antipodes << " antipodes\n";
}
