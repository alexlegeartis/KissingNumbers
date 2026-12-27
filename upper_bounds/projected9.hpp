// An upper polynomial for pairs in a projected neighborhood.
namespace projected9 {
using bisectors::ceil_div;
using bisectors::floor_div;
constexpr int width = 128;
constexpr I step = unit / width;
struct Cost {
  I price, e;
  int degree;
  std::vector<std::vector<I>> slopes;

  bool read() {
    int m;
    int64_t p;
    if (!(std::cin >> m >> p >> degree) || (m != 96 && m != 256) || p < 0 ||
        p > (int64_t(1) << 40) || degree != 22)
      return false;
    e = m;
    price = p;
    slopes.assign(11 * width / 8, std::vector<I>(degree + 1));
    for (auto& row : slopes)
      for (auto& v : row) {
        int64_t a;
        if (!(std::cin >> a)) return false;
        v = a;
      }
    return true;
  }
  I ramp(I t) const { return std::max(I(0), unit + e * (t - unit / 2)); }
  static I dot(I t, I u, I v, bool upper) {
    // Root rounded down. Use the other endpoint if division reverses the bound.
    using W = __uint128_t;
    W q = W(unit * unit - u * u) * W(unit * unit - v * v);
    W r = W(1) << 64;
    for (;;) {
      W next = (r + q / r) / 2;
      if (next >= r) break;
      r = next;
    }
    I n = unit * (unit * t - u * v), den = I(r) + ((n < 0) == upper);
    return upper ? ceil_div(n, den) : floor_div(n, den);
  }
  // For a fixed parameter z>=0, if V bounds the suffix of a
  // Horner evaluation then z*V bounds its contribution. Maximize
  // this linear function at the correct endpoint of the cell.
  I maximum(I lo, I hi) const {
    // Power coefficients rounded upwards on cells with parameter in [0,1].
    I top = -(I(1) << 80);
    int l = int((lo + unit) / step), r = int((hi + unit) / step);
    for (int k = l; k <= r; ++k) {
      I offset = k * step - unit;
      I a = std::max(I(0), lo - offset), b = std::min(step, hi - offset);
      const auto& row = slopes[k];
      I v = row.back();
      for (int j = degree - 1; j >= 0; --j)
        v = row[j] + ceil_div(v * (v < 0 ? a : b), step);
      top = std::max(top, v);
    }
    return top;
  }
  void add(const Box& box, Edge& x, Edge& y, Edge& z) const {
    Edge* edge[3] = {&x, &y, &z};
    for (int k = 0; k < 3; ++k) {
      int j = (k + 1) % 3, l = (k + 2) % 3;
      auto [t0, t1] = box[k];
      // The single ramp is convex, hence bounded by its chord.
      if (ramp(t1)) {
        I a = ceil_div(price * ramp(t0), unit), b = ceil_div(price * ramp(t1), unit);
        for (int i = 0; i <= d; i++)
          (*edge[k])[i] += ceil_div(a * (d - i) + b * i, d);
      }
      auto [u0, u1] = box[j];
      auto [v0, v1] = box[l];
      if (!ramp(u1) || !ramp(v1)) continue;
      // The normalized dot product decreases with both active heights.
      // Round the active threshold down. The local cutoff is
      // strictly below 3/8-1/unit, checked by the Python driver.
      I a = unit / 2 - ceil_div(unit, e);
      I lo = std::max(-unit, dot(t0, u1, v1, false));
      I hi = std::min(unit * 3 / 8 - 1, dot(t1, std::max(a, u0), std::max(a, v0), true));
      if (lo > hi) continue; // Empty intersection with the active Gram domain.
      I p = maximum(lo, hi);
      auto at = [&](I u, I v) { return ceil_div(ceil_div(p * ramp(u), unit) * ramp(v), unit); };
      I A = at(u0, v0), B = at(u0, v1), C = at(u1, v0), D = at(u1, v1);
      // Remove arbitrary affine slopes from the bilinear product.
      // Its maximum on each of the at most four pieces is at a vertex.
      I du = (C + D - A - B) / 2, dv = (B + D - A - C) / 2;
      I top = std::max({A, B - dv, C - du, D - du - dv});
      // If either ramp hits its kink, the product is zero on that line.
      auto kink = [&](I f0, I f1, I df, I dg) {
        I x = unit / 2 - f0;
        if (!ramp(f0))
          top = std::max(top, -floor_div(df * (x * e - unit), e * (f1 - f0)) - std::min(I(0), dg));
      };
      kink(u0, u1, du, dv);
      kink(v0, v1, dv, du);
      for (int i = 0; i <= d; ++i) {
        (*edge[j])[i] += top + ceil_div(du * i, d);
        (*edge[l])[i] += ceil_div(dv * i, d);
      }
    }
  }
};
std::vector<Cost> inputs;
bool read() {
  int n;
  if (!(std::cin >> n) || n != (bisectors::dimension == 9 ? 2 : 0)) return false;
  inputs.resize(n);
  for (auto& c : inputs)
    if (!c.read()) return false;
  return true;
}
void add(const Box& box, Edge& x, Edge& y, Edge& z) {
  for (const auto& c : inputs)
    c.add(box, x, y, z);
}
} // namespace projected9
