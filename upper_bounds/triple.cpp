// Upper Bernstein ordinates for a symmetric polynomial in three variables.
// All ordinates are rounded up to a common dyadic lattice by the caller.
// No floating-point arithmetic. Compile with c++ -O3 -std=c++17.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using I = __int128_t;
// Nonnegative operands, exact product in four big-endian words.
std::array<uint64_t, 4> mul(I x, I y) {
  using U = __uint128_t;
  U a = x >> 64, b = uint64_t(x), c = y >> 64, d0 = uint64_t(y);
  U z = b * d0, t = a * d0 + (z >> 64), s = b * c + uint64_t(t),
    r = a * c + (t >> 64) + (s >> 64);
  return {uint64_t(r >> 64), uint64_t(r), uint64_t(s), uint64_t(z)};
}
using Poly = std::vector<I>;
constexpr I unit = I(1) << 32;
struct Range {
  I a, b;
};
using Box = std::array<Range, 3>;
int d, h;
long visits = 0, multipliers = 0;
bool separated(const Poly& p, const Box& box) {
  // Bernstein coefficients of Delta = 1 + 2uvw - u^2 - v^2 - w^2,
  // multiplied by (d-1)*(unit*d)^3. All fit signed 128 bits, d<=32.
  // With L <= 2^37, even 10*d*L^3 < 2^120.
  I L = d * unit, x[3][33], sq[3][33];
  for (int k = 0; k < 3; k++) {
    auto [a, b] = box[k];
    for (int i = 0; i <= d; i++) {
      I v = d * a + (b - a) * i;
      x[k][i] = v;
      sq[k][i] = ((d - 1) * v * v - (b - a) * (b - a) * i * (d - i)) * L;
    }
  }
  I num = 0, den = 1;
  // Choose the least nonnegative lambda needed by positive ordinates.
  // Then check all other ordinates against that same rational lambda.
  for (int pass = 0; pass < 2; pass++) {
    int q = 0;
    for (int i = 0; i < h; i++)
      for (int j = 0; j < h; j++) {
        I c = (d - 1) * L * L * L - sq[0][i] - sq[1][j], s = 2 * (d - 1) * x[0][i] * x[1][j];
        for (int k = 0; k < h; k++) {
          I v = p[q++];
          if (pass == 0 && v <= 0) continue;
          I delta = c + s * x[2][k] - sq[2][k];
          if (pass == 0) {
            if (delta >= 0) return false;
            if (mul(v, den) > mul(num, -delta)) {
              num = v;
              den = -delta;
            }
          } else if (delta > 0 && mul(num, delta) > mul(-v, den))
            return false;
        }
      }
  }
  ++multipliers;
  return true;
}
// A cap condition must hold on the entire box. Coordinate order changes
// after each subdivision. All tests are invariant under permutations.
struct Rule {
  I far, near, second, price;
};
std::vector<Rule> rules;

bool covered(I top, const Box& box) {
  for (const Rule& r : rules) {
    bool far = !r.far, near = !r.near;
    int high = 0;
    for (auto v : box) {
      far |= v.b <= -r.far;
      near |= v.a >= r.near;
      high += v.a >= r.second;
    }
    if (far && near && (!r.second || high >= 2)) {
      if (top <= r.price) return true;
      top -= r.price;  // Positive remainder. No sum of allowances can overflow.
    }
  }
  return false;
}

bool check(Poly& p, Box box, int depth) {
  if (++visits > 300000 || depth > 90) return false;
  I top = *std::max_element(p.begin(), p.end());
  if (top <= 0 || covered(top, box) || separated(p, box)) return true;
  if (depth == 90) {
    std::cerr << "unresolved cube at depth 90\n";
    return false;
  }
  // Axis 0 is the next to split. A cyclic rotation restores the
  // original ordering every three steps. Check only u <= v <= w.
  Range r = box[0];
  I m = (r.a + r.b) / 2;
  if (m <= r.a || m >= r.b || m * 2 != r.a + r.b) return false;
  Poly lo(p.size()), hi(p.size());
  int z = h * h;
  for (int k = 0; k <= d; k++) {
    for (int j = 0; j < z; j++) {
      lo[j * h + k] = p[j];
      hi[j * h + d - k] = p[(d - k) * z + j];
    }
    for (int j = 0; j < (d - k) * z; j++) {
      // Inputs have magnitude below 2^126. Ceil of the midpoint.
      p[j] = (p[j] + p[j + z] + 1) >> 1;
    }
  }
  auto child = [&](Poly& a, Range t) {
    Box B = {box[1], box[2], t};
    int i = (2 - depth % 3), j = (i + 1) % 3, k = (j + 1) % 3;
    if (B[i].a > B[j].b || B[j].a > B[k].b || B[i].a > B[k].b) return true;
    return check(a, B, depth + 1);
  };
  return child(lo, {r.a, m}) && child(hi, {m, r.b});
}
int main() {
  if (!(std::cin >> d) || d < 2 || d > 32 || ((I(-3) >> 1) != -2)) return 2;
  h = d + 1;
  Poly p(h * h * h);
  for (auto& x : p) {
    std::string v;
    if (!(std::cin >> v)) return 2;
    bool neg = v[0] == '-';
    if (v.size() <= neg) return 2;
    x = 0;
    for (size_t j = neg; j < v.size(); j++) {
      if (v[j] < '0' || v[j] > '9' || x > ((I(1) << 126) - 10) / 10) return 2;
      x = 10 * x + (v[j] - '0');
    }
    if (neg) x = -x;
  }
  for (int i = 0; i < h; i++)
    for (int j = 0; j < h; j++)
      for (int k = 0; k < h; k++) {
        I x = p[(i * h + j) * h + k];
        if (x != p[(j * h + i) * h + k] || x != p[(i * h + k) * h + j]) return 2;
      }
  int size;
  if (!(std::cin >> size) || size < 0 || size > 200) return 2;
  for (int j = 0; j < size; j++) {
    int64_t a, b, c;
    uint64_t hi, lo;
    if (!(std::cin >> a >> b >> c >> hi >> lo) || hi >= (uint64_t(1) << 62)) return 2;
    rules.push_back({a, b, c, (I(hi) << 64) + lo});
  }
  Range r = {-unit, unit / 2};
  bool ok = check(p, {r, r, r}, 0);
  std::cout << (ok ? "PASS" : "FAIL") << " boxes=" << visits << " multipliers=" << multipliers
            << "\n";
  return ok ? 0 : 1;
}
