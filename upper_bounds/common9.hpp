// Common neighbors of a pair in dimension nine. A hat at i/64 uses
// the upper count for its entire support [(i-1)/64,(i+1)/64].
namespace common9 {
constexpr int size = 53;
I price[3][size + 2]{}, cost[size + 2]{};

bool read() {
  if (bisectors::dimension != 9 || bisectors::others > 360) return false;
  for (int k = 0; k < 3; ++k)
    for (int i = 1; i <= size; ++i) {
      int64_t p;
      if (!(std::cin >> p) || p < 0 || p > (int64_t(1) << 40)) return false;
      price[k][i] = p;
    }
  // These counts are recomputed by common.py, independently of the data file.
  for (int k = 0; k < 3; ++k)
    for (int i = 1; i <= size; ++i) {
      int count;
      if (!(std::cin >> count) || count < 1 || count > 52) return false;
      cost[i] += count * price[k][i];
    }
  return true;
}

void add(const Box& box, Edge& x, Edge& y, Edge& z) {
  using bisectors::ceil_div;
  using bisectors::floor_div;
  Edge* edge[3] = {&x, &y, &z};
  constexpr I step = unit / 64;
  for (int k = 0; k < 3; ++k) {
    auto [a, b] = box[k];
    if (b <= -31 * step || a >= 23 * step) continue;
    int j = (k + 1) % 3, l = (k + 2) % 3;
    I wj = box[j].b - box[j].a, wl = box[l].b - box[l].a;
    I s0 = box[j].a + box[l].a, w = wj + wl;
    // Each positive part is at least either zero or its linear branch.
    auto vertex = [&](I t, I s) {
      if (t <= -31 * step || t >= 23 * step) return I(0);
      int i = int((t + 31 * step) / step);
      I u = t + (31 - i) * step;
      auto value = [&](int p) {
        I v = cost[p] * unit;
        for (int r = 0; r < 3; ++r) {
          I e = 16 << (2 * r);
          if (2 * unit + e * (2 * s0 + w - 2 * unit) > 0)
            v -= price[r][p] * bisectors::others * (unit + e * (s - unit));
        }
        return v;
      };
      return ceil_div((step - u) * value(i) + u * value(i + 1), step * unit);
    };
    I A = vertex(a, s0), B = vertex(a, s0 + w);
    I C = vertex(b, s0), D = vertex(b, s0 + w);
    I dt = (C + D - A - B) / 2, ds = (B + D - A - C) / 2;
    I top = std::max({A, B - ds, C - dt, D - dt - ds});
    for (I t = (floor_div(a, step) + 1) * step; t < b; t += step) {
      I v = std::max(vertex(t, s0), vertex(t, s0 + w) - ds);
      top = std::max(top, v - floor_div((t - a) * dt, b - a));
    }
    for (int i = 0; i <= d; ++i) {
      (*edge[k])[i] += top + ceil_div(i * dt, d);
      (*edge[j])[i] += ceil_div(ds * i * wj, d * w);
      (*edge[l])[i] += ceil_div(ds * i * wl, d * w);
    }
  }
}
}  // namespace common9
