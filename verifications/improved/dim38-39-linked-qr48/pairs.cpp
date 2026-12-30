// Adapted from dim38-39-dodecad/check_pairs.cpp (see LICENSE).
// Verify the exported coordinates alone. Each group has a common scale
// and tail. A set of masks encodes the remaining signed coordinates.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = uint64_t;
using Count = int64_t;
using Tail = std::array<int, 3>;
struct Row {
  Mask support, minus;
};
struct Group {
  int scale, norm;
  Tail tail;
  std::vector<Row> rows;
};

static inline int size(Mask x) { return __builtin_popcountll(x); }
static void require(bool test) {
  if (!test)
    throw std::runtime_error("invalid input or angle");
}

using I = __int128_t;
struct Q {
  I a, b;
  Q operator+(Q v) const { return {a + v.a, b + v.b}; }
  Q operator-(Q v) const { return {a - v.a, b - v.b}; }
  Q operator*(Q v) const {
    return {a * v.a + 170 * b * v.b, a * v.b + v.a * b};
  }
  int sign() const {
    if (a < 0)
      return -Q{-a, -b}.sign();
    if (b >= 0)
      return a != 0 || b != 0;
    I z = a * a - 170 * b * b;
    return (z > 0) - (z < 0);
  }
};
Q factor(const Group &g) { return g.norm == 180 ? Q{14, -1} : Q{13, 0}; }
Q length(const Group &g) {
  if (g.norm != 180)
    return Q{169 * g.norm, 0};
  return Q{169 * 180, 0} + Q{27, 0} * factor(g) * factor(g);
}
static void check(const std::string &dir, int d, Count expected) {
  const int s = d == 38 ? 5 : 3;
  std::ifstream in(dir + "/d" + std::to_string(d) + ".bin", std::ios::binary);
  require(in.good());
  using Key = std::pair<std::pair<int, int>, Tail>;
  std::map<Key, Group> groups;
  for (Count i = 0; i < expected; ++i) {
    int8_t a[39];
    in.read(reinterpret_cast<char *>(a), d);
    require(in.good());
    int norm = 0;
    for (int j = 0; j < d; ++j)
      norm += a[j] * a[j];
    if (d == 39 && i >= 1016212) {
      require(norm == 207 &&
              a[36] * a[36] + a[37] * a[37] + a[38] * a[38] == 27);
      norm = 180; // encoded type flag
    } else
      require(norm == 8 * s * s || norm == 40 * s * s);
    int k = 0;
    for (int j = 0; j < 36; ++j)
      k += a[j] != 0;
    int scale = norm == 8 * s * s && k <= 2 ? 2 * s : s;
    Mask support = 0, minus = 0;
    for (int j = 0; j < 36; ++j) {
      require(!a[j] || a[j] == scale || a[j] == -scale);
      if (a[j])
        support |= Mask(1) << j;
      if (a[j] < 0)
        minus |= Mask(1) << j;
    }
    Tail tail = {a[36], a[37], d == 39 ? int(a[38]) : 0};
    auto &g = groups[{{scale, norm}, tail}];
    if (g.rows.empty())
      g = Group{scale, norm, tail, {}};
    require(norm == g.norm);
    g.rows.push_back({support, minus});
  }
  require(in.peek() == EOF && !in.bad());

  Count pairs = 0, contacts = 0;
  for (auto i = groups.begin(); i != groups.end(); ++i) {
    const Group &x = i->second;
    for (auto j = groups.begin(); j != std::next(i); ++j) {
      const Group &y = j->second;
      int extra = 0;
      for (int t = 0; t < 3; ++t)
        extra += x.tail[t] * y.tail[t];
      const int unit = x.scale * y.scale;
      // Reduce the exact comparison once for this group pair.
      const Q target = length(x) * length(y);
      const Q tail = Q{extra, 0} * factor(x) * factor(y);
      auto compare = [&](int t) {
        Q p = tail + Q{169 * unit * t, 0};
        return p.sign() <= 0 ? -1 : (Q{4, 0} * p * p - target).sign();
      };
      int top = 36;
      while (top >= -36 && compare(top) > 0)
        --top;
      bool tight = top >= -36 && compare(top) == 0;
      Count tested = 0, equal = 0, bad = 0;
      const bool same = i == j;
      const int n = int(x.rows.size()), m = int(y.rows.size());
#pragma omp parallel for schedule(static, 32)                                  \
    reduction(+ : tested, equal, bad) if (Count(n) * m > 4000000)
      for (int a = 0; a < n; ++a) {
        const auto u = x.rows[a];
        const int end = same ? a : m;
        for (int b = 0; b < end; ++b) {
          const auto v = y.rows[b];
          Mask both = u.support & v.support;
          int dot = size(both) - 2 * size(both & (u.minus ^ v.minus));
          bad += dot > top;
          equal += dot == top;
        }
        tested += end;
      }
      require(bad == 0);
      pairs += tested;
      if (tight)
        contacts += equal;
    }
  }
  require(pairs == expected * (expected - 1) / 2);
  std::cout << d << "D PASS points " << expected << " pairs " << pairs
            << " contacts " << contacts << std::endl;
}

int main(int argc, char **argv) {
  if (argc != 2)
    return 1;
  check(argv[1], 38, 775548);
  check(argv[1], 39, 1017236);
}
