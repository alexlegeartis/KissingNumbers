// Upper Bernstein ordinates for a symmetric polynomial in three variables.
// All ordinates are rounded up to a common dyadic lattice by the caller.
// No floating-point arithmetic. Compile with c++ -O3 -pthread -std=c++17.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <type_traits>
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
constexpr int max_degree = 52;
constexpr I unit = I(1) << 32;
struct Range {
  I a, b;
};
using Box = std::array<Range, 3>;
thread_local int d, h;
thread_local bool reduced = false;
bool allow_reduction = true;
bool neighbors = false;
// Only the degree-11 projected check uses a different dyadic unit.
// All bisector and projection envelopes use the original 2^32.
I gram_unit = unit;
#include "subtrees.hpp"
Subtrees work;
std::atomic<long> visits{0}, multipliers{0};
bool separated(const Poly& p, const Box& box) {
  // Bernstein coefficients of Delta = 1 + 2uvw - u^2 - v^2 - w^2,
  // multiplied by (d-1)*(unit*d)^3. All fit signed 128 bits, d<=52.
  // With L < 2^38, even 10*d*L^3 < 2^124. The local check
  // has d=11 and L < 2^39, so 10*d*L^3 < 2^124 there too.
  I L = d * gram_unit, x[3][max_degree + 1], sq[3][max_degree + 1];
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

using Edge = std::array<I, 2 * max_degree + 1>;
using Edges = std::array<Edge, 3>;
bool coupled = false, bisector_mode = false, common_mode = false;
#include "bisectors.hpp"
#include "common9.hpp"
#include "projected9.hpp"

// Upper polynomial of degree d for an edge of Bernstein degree 2d.
// r[i+j] <= (r[2i]+r[2j]+D*(i-j)^2)/2 by discrete convexity.
// Average over two independent Bin(d,t) indices. The extra term is
// D*d*t*(1-t), with degree-d coefficients D*i*(d-i)/(d-1).
Edge major(const Edge& r) {
  I D = 0;
  for (int i = 1; i < 2 * d; ++i)
    D = std::max(D, 2 * r[i] - r[i - 1] - r[i + 1]);
  Edge w{};
  for (int i = 0; i <= d; ++i)
    w[i] = r[2 * i] + (D * i * (d - i) + d - 2) / (d - 1);
  return w;
}

#include "quintic.hpp"

template <typename Word>
bool check(std::vector<Word>& p, Box box, int depth, const Edges& e) {
  if (depth > 90 || (reduced && depth >= 60)) return false;
  I top = *std::max_element(p.begin(), p.end());
  if constexpr (std::is_same_v<Word, I>) {
    // All subsequent tensor entries are rounded midpoints. Once they
    // fit here, the additions in the entire subtree fit in int64_t.
    // The edges, adjusted ordinates and Gram test retain full precision.
    constexpr I limit = I(1) << 61;
    if (coupled && top < limit && *std::min_element(p.begin(), p.end()) > -limit) {
      std::vector<int64_t> small(p.begin(), p.end());
      return check(small, box, depth, e);
    }
  }
  if (work.cancelled() || ++visits > (bisectors::dimension ? 3000000 : 1000000)) return false;
  // Local reduction is optional. Only accept it after the entire smaller
  // tree passes. Otherwise keep the original tensor and split as usual.
  // A coarse quintic can fail on a large box but succeed on its children.
  // Each retry starts from the original degree on that smaller box.
  bool attempt = depth == 24 || (!bisector_mode && (depth == 18 || depth == 30));
  if (allow_reduction && coupled && attempt
      && d >= 16 && top < (I(1) << 61)
      && *std::min_element(p.begin(), p.end()) > -(I(1) << 61)) {
    bool fits = true;
    for (const auto& side : e)
      for (I v : side)
        if (v <= -(I(1) << 75) || v >= (I(1) << 75)) fits = false;
    if (fits) {
      Poly q = reduce_axis(reduce_axis(reduce_axis(p, d), d), d);
      Edges sides{};
      for (int i = 0; i < 3; ++i) {
        auto v = quintic(e[i].data(), 2 * d);
        std::copy(v.begin(), v.end(), sides[i].begin());
      }
      int original = d;
      d = 5;
      h = 6;
      reduced = true;  // A reduced subtree stays on this worker.
      bool ok = check(q, box, depth, sides);
      reduced = false;
      d = original;
      h = d + 1;
      if (ok) return true;
    }
  }
  if (coupled) {
    if (!bisector_mode) {
      I bound = top;
      for (const auto& r : e)
        bound += *std::max_element(r.begin(), r.begin() + 2 * d + 1);
      if (bound <= 0 || covered(bound, box)) return true;
    }
    Edge a = reduced ? e[0] : major(e[0]);
    Edge b = reduced ? e[1] : major(e[1]);
    Edge c = reduced ? e[2] : major(e[2]);
    if (bisector_mode) {
      // The unadjusted polynomial can be negative even where the full
      // expression is positive. Only test after adding every envelope.
      bisectors::add(box, a, b, c);
      if (common_mode) common9::add(box, a, b, c);
      if (neighbors) {
        common9::add_adaptive(box, a, b, c);
        bisectors::add_dense(box, a, b, c);
        projected9::add(box, a, b, c);
      }
      I bound = top;
      for (const Edge* r : {&a, &b, &c})
        bound += *std::max_element(r->begin(), r->begin() + h);
      if (bound <= 0) return true;
    }
    if constexpr (std::is_same_v<Word, int64_t>) {
      // If the three corrections also fit, try the sign test with
      // 64-bit additions before constructing the Gram comparison.
      constexpr I limit = I(1) << 60;
      auto fits = [](const Edge& r) {
        for (int i = 0; i <= d; ++i)
          if (r[i] <= -limit || r[i] >= limit) return false;
        return true;
      };
      if (fits(a) && fits(b) && fits(c)) {
        int64_t last[max_degree + 1], high = INT64_MIN;
        for (int i = 0; i <= d; ++i) last[i] = int64_t(c[i]);
        int pos = 0;
        for (int i = 0; i < h; ++i)
          for (int j = 0; j < h; ++j) {
            int64_t offset = int64_t(a[i] + b[j]);
            for (int k = 0; k < h; ++k)
              high = std::max(high, p[pos++] + offset + last[k]);
          }
        if (high <= 0) return true;
      }
    }
    static thread_local Poly v;
    v.resize(p.size());  // Reused only before descending into children.
    int l = 0;
    for (int i = 0; i < h; ++i)
      for (int j = 0; j < h; ++j)
        for (int k = 0; k < h; ++k, ++l)
          v[l] = p[l] + a[i] + b[j] + c[k];
    top = *std::max_element(v.begin(), v.end());
    if (top <= 0 || covered(top, box) || separated(v, box)) return true;
  } else if constexpr (std::is_same_v<Word, I>) {
    if (top <= 0 || covered(top, box) || separated(p, box)) return true;
  } else {
    return false;
  }
  if (depth == 90) {
    // Twice the integer midpoint, for a subsequent numerical search.
    std::cerr << "unresolved cube at depth 90, cell "
              << int64_t(box[0].a + box[0].b) << ' '
              << int64_t(box[1].a + box[1].b) << ' '
              << int64_t(box[2].a + box[2].b) << '\n';
    return false;
  }
  // Axis 0 is the next to split. A cyclic rotation restores the
  // original ordering every three steps. Check only u <= v <= w.
  Range r = box[0];
  I m = (r.a + r.b) / 2;
  if (m <= r.a || m >= r.b || m * 2 != r.a + r.b) return false;
  // One pair of child buffers per depth. No descendant writes its
  // parent's buffers except for the polynomial passed down to it.
  static thread_local std::array<std::vector<Word>, 90> lower, upper;
  auto& lo = lower[depth];
  auto& hi = upper[depth];
  lo.resize(p.size());
  hi.resize(p.size());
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
  Edge left{}, right{};
  if (coupled) {
    Edge v = e[0];
    int n = reduced ? d : 2 * d;
    for (int k = n; k >= 0; --k) {
      left[n - k] = v[0];
      right[k] = v[k];
      for (int i = 0; i < k; ++i)
        v[i] = (v[i] + v[i + 1] + 1) >> 1;
    }
  }
  auto child = [&](std::vector<Word>& a, Range t, const Edge& edge) {
    Box B = {box[1], box[2], t};
    int i = (2 - depth % 3), j = (i + 1) % 3, k = (j + 1) % 3;
    if (B[i].a > B[j].b || B[j].a > B[k].b || B[i].a > B[k].b) return true;
    Edges next = {e[1], e[2], edge};
    if (!reduced && depth % 3 == 2 && work.idle() && &a == &lo) {
      if (work.submit([copy = a, B, depth, next, degree = d]() mutable {
        d = degree;
        h = d + 1;
        return check(copy, B, depth + 1, next);
      })) return true;
    }
    return check(a, B, depth + 1, next);
  };
  return child(lo, {r.a, m}, left) && child(hi, {m, r.b}, right);
}
int main(int argc, char** argv) {
  bool local = argc == 2 && std::string(argv[1]) == "--projected";
  neighbors = argc == 2 && std::string(argv[1]) == "--neighbors";
  common_mode = neighbors || (argc == 2 && std::string(argv[1]) == "--common");
  bool finite = common_mode || (argc == 2 && std::string(argv[1]) == "--finite-caps");
  if (argc == 2 && std::string(argv[1]) == "--coupled") coupled = true;
  else if (finite || (argc == 2 && std::string(argv[1]) == "--bisectors"))
    coupled = bisector_mode = true;
  else if (!local && argc != 1) return 2;
  if (!(std::cin >> d) || d < 2 || d > max_degree || ((I(-3) >> 1) != -2)) return 2;
  h = d + 1;
  Poly p(h * h * h + (coupled ? 2 * d + 1 : 0));
  // Edge inputs below 2^114 leave room for 4*26^2 in major().
  // The full adjusted polynomial still has magnitude below 2^127.
  I limit = I(1) << (coupled ? 114 : 126);
  for (auto& x : p) {
    std::string v;
    if (!(std::cin >> v)) return 2;
    bool neg = v[0] == '-';
    if (v.size() <= neg) return 2;
    x = 0;
    for (size_t j = neg; j < v.size(); j++) {
      if (v[j] < '0' || v[j] > '9' || x > (limit - 10) / 10) return 2;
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
  Edge edge{};
  if (coupled) {
    std::copy(p.begin() + h * h * h, p.end(), edge.begin());
    p.resize(h * h * h);
  }
  if (bisector_mode && !bisectors::read(finite)) return 2;
  if (common_mode && !common9::read()) return 2;
  if (neighbors && ((bisectors::dimension == 9 && bisectors::others != 359) ||
                    !common9::read_adaptive() || !bisectors::read_dense() ||
                    !projected9::read())) return 2;
  int size;
  if (!(std::cin >> size) || size < 0 || size > 200 || (bisector_mode && size)) return 2;
  for (int j = 0; j < size; j++) {
    int64_t a, b, c;
    uint64_t hi, lo;
    if (!(std::cin >> a >> b >> c >> hi >> lo) || hi >= (uint64_t(1) << 62)) return 2;
    rules.push_back({a, b, c, (I(hi) << 64) + lo});
  }
  Range r = {-unit, unit / 2};
  if (local) {
    int cutoff;
    if (size || d != 11 || !(std::cin >> cutoff) || cutoff <= 0 || cutoff >= (1 << 20))
      return 2;
    gram_unit = I(1) << 35;
    r = {-gram_unit, cutoff * (gram_unit >> 21)};
  }
  allow_reduction = !std::getenv("KISSING_FULL_DEGREE");
  int threads = 1;
  if (const char* value = std::getenv("KISSING_THREADS")) {
    std::string s(value);
    if (s.empty() || s.size() > 3 || s.find_first_not_of("0123456789") != std::string::npos)
      return 2;
    threads = std::stoi(s);
    if (threads < 1 || threads > 127) return 2;
  }
  bool ok = work.run(threads, [&, degree = d] {
    d = degree;
    h = d + 1;
    return check(p, {r, r, r}, 0, {edge, edge, edge});
  });
  std::cout << (ok ? "PASS" : "FAIL") << " boxes=" << visits << " multipliers=" << multipliers
            << "\n";
  return ok ? 0 : 1;
}
