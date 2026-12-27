// Common neighbors of a pair in dimensions 9 through 48. A hat at i/64 uses
// the upper count for its entire support [(i-1)/64,(i+1)/64].
namespace common9 {
constexpr int size = 53;
I price[3][size + 2]{}, cost[size + 2]{};

bool read() {
  if (bisectors::dimension < 9 || bisectors::dimension > 48) return false;
  for (int k = 0; k < 3; ++k)
    for (int i = 1; i <= size; ++i) {
      int64_t p;
      if (!(std::cin >> p) || !bisectors::valid_price(p)) return false;
      price[k][i] = p;
    }
  // These counts are recomputed by common.py, independently of the data file.
  for (int k = 0; k < 3; ++k)
    for (int i = 1; i <= size; ++i) {
      int count;
      if (!(std::cin >> count) || count < 1 || count > bisectors::others) return false;
      cost[i] += count * price[k][i];
    }
  return true;
}

// One extra near-contact slope per knot. The two exterior knots
// remain zero, including their costs.
I adaptive[74]{}, slope[74]{}, allowance[74]{};
bool read_adaptive() {
  for (int i = 1; i <= 72; ++i) {
    int64_t p;
    if (!(std::cin >> p) || !bisectors::valid_price(p)) return false;
    adaptive[i] = p;
  }
  for (int i = 1; i <= 72; ++i) {
    int e, count;
    if (!(std::cin >> e >> count) || e < 1 || e > 256 ||
        count < 0 || count > bisectors::dimension)
      return false;
    slope[i] = e;
    allowance[i] = count * adaptive[i];
  }
  return true;
}

template <int mesh, int first, int last>
void add_mesh(const Box& box, Edge& x, Edge& y, Edge& z) {
  using bisectors::ceil_div;
  using bisectors::floor_div;
  Edge* edge[3] = {&x, &y, &z};
  constexpr I step = unit / mesh;
  for (int k = 0; k < 3; ++k) {
    auto [a, b] = box[k];
    if (b <= first * step || a >= last * step) continue;
    // With no interior knot, vanishing prices on the two bracketing
    // knots imply a zero contribution throughout the interval.
    if (a >= first * step && b <= last * step) {
      int i = int((a - first * step) / step);
      if (b <= (first + i + 1) * step) {
        if constexpr (mesh == 128) {
          if (!adaptive[i] && !adaptive[i + 1]) continue;
        } else if (!cost[i] && !cost[i + 1]) {
          continue;  // Positive counts and nonnegative prices.
        }
      }
    }
    int j = (k + 1) % 3, l = (k + 2) % 3;
    I wj = box[j].b - box[j].a, wl = box[l].b - box[l].a;
    I s0 = box[j].a + box[l].a, w = wj + wl;
    // Each positive part is at least either zero or its linear branch.
    auto vertex = [&](I t, I s) {
      if (t <= first * step || t >= last * step) return I(0);
      int i = int((t - first * step) / step);
      I u = t - (first + i) * step;
      auto value = [&](int p) {
        if constexpr (mesh == 128) {
          I v = allowance[p] * unit, e = slope[p];
          if (2 * unit + e * (2 * s0 + w - 2 * unit) > 0)
            v -= adaptive[p] * bisectors::others * (unit + e * (s - unit));
          return v;
        }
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

void add(const Box& box, Edge& x, Edge& y, Edge& z) {
  add_mesh<64, -31, 23>(box, x, y, z);
}
void add_adaptive(const Box& box, Edge& x, Edge& y, Edge& z) {
  add_mesh<128, -76, -3>(box, x, y, z);
}
}  // namespace common9
