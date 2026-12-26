// Upper affine envelopes for the signed bisector terms in BISECTORS.md.
// All weights interpolate the knots at i/16 for -16 <= i <= 8.
// Values here already include the factor 1/3 for averaging over edges.
namespace bisectors {
int others;  // N - 2
int dimension = 0;  // Positive in the finite-cap mode.
I knots[10][25]{};
constexpr int lo[] = {-15, -15, 1, -9, -6, -5, -4, -3, -3, -2};
constexpr int hi[] = {-1, 8, 8, -5, -3, -3, -2, -2, -2, -1};
bool differences = false;

bool read(bool finite) {
  if (!(std::cin >> others) || others < 1 || others > 8192) return false;
  if (finite && (!(std::cin >> dimension) || dimension < 4 || dimension > 48)) return false;
  // x+y and -(x+y) may have different weights. Both signs of x-y
  // must use the same weight for the expression to be symmetric.
  for (int side = 0; side < (finite ? 10 : 3); ++side) {
    for (int i = 16 + lo[side]; i <= 16 + hi[side]; ++i) {
      int64_t value;
      if (!(std::cin >> value) || value < 0 || value > (int64_t(1) << 40)) return false;
      knots[side][i] = value;
      if (side == 2 && value) differences = true;
    }
  }
  return true;
}

I ceil_div(I a, I b) { return a / b + (a % b > 0); }
I floor_div(I a, I b) { return a / b - (a % b < 0); }

// Numerator of the interpolated knot value with denominator unit.
I weight(int side, I t) {
  int i = std::min(23, int(16 * (t + unit) / unit));
  I q = 16 * (t + unit) - i * unit;
  return (unit - q) * knots[side][i] + q * knots[side][i + 1];
}

void add(const Box& box, Edge& x, Edge& y, Edge& z) {
  Edge* edge[3] = {&x, &y, &z};
  for (int k = 0; k < 3; ++k) {
    auto [a, b] = box[k];
    int j = (k + 1) % 3, l = (k + 2) % 3;
    I wj = box[j].b - box[j].a, wl = box[l].b - box[l].a;
    for (int sign = 0; sign < (dimension ? 11 : (differences ? 4 : 2)); ++sign) {
      int side = sign < 3 ? sign : sign - 1;
      if (a >= (hi[side] + 1) * (unit / 16) || b <= (lo[side] - 1) * (unit / 16))
        continue;
      I slope = side == 2 ? -1 : 1;
      bool flip_j = sign == 1 || sign == 3, flip_l = flip_j != (side == 2);
      I s0 = (flip_j ? -box[j].b : box[j].a) + (flip_l ? -box[l].b : box[l].a);
      I s1 = s0 + wj + wl;
      I p = std::max(I(0), (s0 + s1) / 2);
      // A positive count limits the number of contributors.
      I count = side < 3 ? 0 : side - 2;
      I A0 = count + 1, B0 = count ? count + 2 : 1;
      if (count && B0 * (unit + a) >= A0 * unit) continue;  // s <= 1
      I c = A0 * p * p > B0 * unit * (unit + slope * (a + b) / 2) ? others : 0;
      // Either branch gives an upper bound on the whole interval.
      bool rank = dimension && side == 0 && (dimension + 1) * (a + b) > -2 * unit;
      // The hinge dominates 0 and A0*(2ps - p^2) - B0*L everywhere.
      // Use the chord of the convex allowance when count is positive.
      auto vertex = [&](I lambda, I t, I s) {
        I L = unit + slope * t;
        I budget = rank ? -dimension * t : L;
        if (count) budget = count * std::max(I(0), A0 * unit - B0 * L);
        I value = (budget + c * B0 * L) * unit + c * A0 * p * (p - 2 * s);
        return ceil_div(lambda * ceil_div(value, unit), unit * unit);
      };
      I wa = weight(side, a), wb = weight(side, b);
      I A = vertex(wa, a, s0), B = vertex(wa, a, s1);
      I C = vertex(wb, b, s0), D = vertex(wb, b, s1);
      // The two slopes are arbitrary. Bound the remainder after subtracting
      // their affine function on the normalized rectangle [0,1]^2.
      I dt = (C + D - A - B) / 2, ds = (B + D - A - C) / 2;
      I top = std::max({A, B - ds, C - dt, D - dt - ds});
      for (I t = a; t < b;) {
        I r = std::min(b, (floor_div(t, unit / 16) + 1) * (unit / 16));
        I wt = weight(side, t), wr = weight(side, r);
        // Bidegree (2,1) on [t,r] x [s0,s1]. The preceding endpoint
        // is already covered. The middle ordinate uses both cross terms.
        for (int side_s = 0; side_s < 2; ++side_s) {
          I s = side_s ? s1 : s0;
          I end = vertex(wr, r, s) - floor_div((r - a) * dt, b - a);
          I mid = ceil_div(vertex(wt, r, s) + vertex(wr, t, s), 2)
                  - floor_div((t + r - 2 * a) * dt, 2 * (b - a));
          top = std::max(top, std::max(end, mid) - side_s * ds);
        }
        t = r;
      }
      // Split the s slope between the two remaining coordinates.
      for (int i = 0; i <= d; ++i) {
        int ij = flip_j ? d - i : i, il = flip_l ? d - i : i;
        (*edge[k])[i] += top + ceil_div(i * dt, d);
        (*edge[j])[i] += ceil_div(ds * ij * wj, d * (wj + wl));
        (*edge[l])[i] += ceil_div(ds * il * wl, d * (wj + wl));
      }
    }
  }
}
}  // namespace bisectors
