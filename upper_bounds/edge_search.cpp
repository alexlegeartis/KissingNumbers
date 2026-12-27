// Floating point peak finder for refine_edges.py. Never used by the proof
// replay. Angular variables z give inner products -cos(pi*z). In an ordered
// triple, 0 <= a <= b <= c <= 2/3, a+b+c >= 1 and b+c-a <= 1 are the Gram
// conditions.
#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
struct Pt {
  int i, j, k;
  double v;
};
extern "C" int peaks(int n, int d, int m, double N, double* x, double* b,
                     double* g, double* out, int maxpts) {
  // grid of angular deficits steps pi/(3*m), each 0..2m. i<=j<=k, i+j+k>=3m,
  // j+k-i<=3m
  if (m < 2 || m > 200 || d < 2 || d > 52 || n < 4 || N < 3) return -1;
  int r = 2 * m + 1;
  auto idx = [r](int a, int b, int c) { return (a * r + b) * r + c; };
  vector<double> value(r * r * r, -1e110);
  // Each entry g(i,j,k) is the inner product of two polynomial rows.
  double nm = 1 / (N - 1);
  double c = (1 - nm) / 3;
  for (int i = 0; i < r; ++i)
    for (int j = max(i, m * 3 - i - 2 * m); j < r; ++j) {
      int k0 = max(j, m * 3 - i - j), km = min(r - 1, m * 3 + i - j);
      if (k0 > km) continue;
      double u = x[i], v = x[j], uv = u * v, a = 1 - u * u, h = 1 - v * v;
      for (int k = k0; k <= km; ++k) {
        double w = x[k], l = 1 - w * w;
        double *p = g + (i * r + j) * (d + 1), *q = g + (j * r + k) * (d + 1),
               *s = g + (i * r + k) * (d + 1);
        double e0 = w - uv, e1 = u - v * w, e2 = v - u * w, f0 = a * h,
               f1 = l * h, f2 = a * l;
        double x0 = 1, x1 = 1, x2 = 1, X0 = 0, X1 = 0, X2 = 0, ans = 0;
        for (int z = 0; z <= d; ++z) {
          ans += p[z] * x0 + q[z] * x1 + s[z] * x2;
          double m1 = (n - 3 + 2 * z) / double(n - 3 + z),
                 m2 = z / double(n - 3 + z);
          double y0 = m1 * e0 * x0 - m2 * f0 * X0,
                 y1 = m1 * e1 * x1 - m2 * f1 * X1,
                 y2 = m1 * e2 * x2 - m2 * f2 * X2;
          X0 = x0;
          X1 = x1;
          X2 = x2;
          x0 = y0;
          x1 = y1;
          x2 = y2;
        }
        value[idx(i, j, k)] = c * ans + (b[i] + b[j] + b[k]) / 3;
      }
    }
  vector<Pt> pts;
  for (int i = 0; i < r; ++i)
    for (int j = i; j < r; ++j) {
      int k0 = max(j, m * 3 - i - j), km = min(r - 1, m * 3 + i - j);
      for (int k = k0; k <= km; ++k) {
        double val = value[idx(i, j, k)];
        for (int a = max(i - 1, 0); a <= min(r - 1, i + 1); a++)
          for (int h = max(a, j - 1); h <= min(r - 1, j + 1); h++)
            for (int l = max(h, k - 1); l <= min(r - 1, k + 1); l++)
              if (value[idx(a, h, l)] > val) goto next;
        pts.push_back({i, j, k, val});
      next:;
      }
    }
  sort(pts.begin(), pts.end(), [](Pt a, Pt b) { return a.v > b.v; });
  int count = min(maxpts, (int)pts.size());
  for (int i = 0; i < count; ++i) {
    out[3 * i] = pts[i].i / (3. * m);
    out[3 * i + 1] = pts[i].j / (3. * m);
    out[3 * i + 2] = pts[i].k / (3. * m);
  }
  return count;
}

namespace {
constexpr int limit = 52;
constexpr double pi = 3.14159265358979323846;
struct P {
  double x[3];
  double& operator[](int i) { return x[i]; }
};
P operator+(P a, P b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
P operator-(P a, P b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
P operator*(P a, double b) { return {a[0] * b, a[1] * b, a[2] * b}; }
double dot(P a, P b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double norm(P a) { return sqrt(dot(a, a)); }
void sortP(P& a) {
  if (a[0] > a[1]) swap(a[0], a[1]);
  if (a[1] > a[2]) swap(a[1], a[2]);
  if (a[0] > a[1]) swap(a[0], a[1]);
}
// Evaluate the coupled objective and its gradient. The first recurrence
// generates normalized Gegenbauer polynomials on edges. Inside each block
// the projected recurrence avoids dividing by 1-x^2 even at a pole.
double eval(int n, int d, double N, double* b, double* G, int jacobi, P a,
            P& grad) {
  double k0 = 1 / (N - 1);
  double v = 0;
  P x = {-cos(pi * a[0]), -cos(pi * a[1]), -cos(pi * a[2])};
  P h = {1 - x[0] * x[0], 1 - x[1] * x[1], 1 - x[2] * x[2]};
  double T[3][limit + 1], R[3][limit + 1];
  grad = {};
  for (int i = 0; i < 3; i++) {
    double A = 1, B = x[i], L = 0, M = 1;
    for (int j = 1; j <= 2 * d; j++) {
      v += b[j - 1] * (B + k0);
      grad[i] += b[j - 1] * M;
      double y = ((2 * j + n - 2) * x[i] * B - j * A) / (n + j - 2),
             t = ((2 * j + n - 2) * (x[i] * M + B) - j * L) / (n + j - 2);
      A = B;
      B = y;
      L = M;
      M = t;
    }
  }
  double diag[3] = {1, 1, 1}, dgrad[3] = {};
  double last[3] = {}, cur[3] = {1, 1, 1};
  P prev[3] = {}, gradq[3] = {};
  for (int k = 0; k <= d; k++) {
    int r = d - k + 1;
    alignas(64) double A[3][limit + 1] = {}, B[3][limit + 1] = {};
    for (int i = 0; i < 3; i++) {
      double z = (4 * x[i] + 1) / 3;
      if (!jacobi) {
        T[i][0] = 1;
        T[i][1] = z;
        R[i][0] = 0;
        R[i][1] = 4. / 3;
        for (int j = 2; j < r; j++) {
          T[i][j] = 2 * z * T[i][j - 1] - T[i][j - 2];
          R[i][j] = 2 * z * R[i][j - 1] + 8. / 3 * T[i][j - 1] - R[i][j - 2];
        }
      } else {
        T[i][0] = 1;
        T[i][1] = ((k + 2) * z - k) / 2;
        R[i][0] = 0;
        R[i][1] = 2. * (k + 2) / 3;
        for (int j = 1; j < r - 1; j++) {
          int s = 2 * j + k;
          double h = 1. / (2. * (j + 1) * (j + k + 1) * s);
          double a = (s + 1) * (s * (s + 2) * z - k * k) * h,
                 b = 2. * j * (j + k) * (s + 2) * h,
                 da = 4. / 3 * (s + 1) * s * (s + 2) * h;
          T[i][j + 1] = a * T[i][j] - b * T[i][j - 1];
          R[i][j + 1] = a * R[i][j] - b * R[i][j - 1] + da * T[i][j];
        }
      }
      for (int j = 0; j < r; j++) {
        double u = T[i][j], w = R[i][j];
        for (int q = 0; q < r; q++) {
          A[i][q] += u * G[j * r + q];
          B[i][q] += w * G[j * r + q];
        }
      }
      double s = 0, e = 0;
      for (int q = 0; q < r; q++) {
        s += A[i][q] * A[i][q];
        e += A[i][q] * B[i][q];
      }
      v += k0 * diag[i] * s;
      grad[i] += k0 * (diag[i] * 2 * e + dgrad[i] * s);
      dgrad[i] = dgrad[i] * h[i] - 2 * x[i] * diag[i];
      diag[i] *= h[i];
    }
    G += r * r;
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3, l = (i + 2) % 3;
      double s = 0, e = 0, f = 0;
      for (int q = 0; q < r; q++) {
        s += A[i][q] * A[j][q];
        e += A[j][q] * B[i][q];
        f += A[i][q] * B[j][q];
      }
      v += (1 - k0) * cur[i] * s;
      grad = grad + gradq[i] * ((1 - k0) * s);
      grad[i] += (1 - k0) * cur[i] * e;
      grad[j] += (1 - k0) * cur[i] * f;
      double a = (n - 3 + 2 * k) / double(n - 3 + k), b = k / double(n - 3 + k),
             g = a * (x[l] - x[i] * x[j]), r0 = b * h[i] * h[j];
      P t = gradq[i] * g - prev[i] * r0;
      t[i] += -a * x[j] * cur[i] + 2 * b * x[i] * h[j] * last[i];
      t[j] += -a * x[i] * cur[i] + 2 * b * x[j] * h[i] * last[i];
      t[l] += a * cur[i];
      prev[i] = gradq[i];
      gradq[i] = t;
      double y = g * cur[i] - r0 * last[i];
      last[i] = cur[i];
      cur[i] = y;
    }
  }
  for (int i = 0; i < 3; i++) grad[i] *= pi * sin(pi * a[i]) / 3;
  return v / 3;
}
// Restore feasibility after a trial step.
P project(P a) {
  for (int i = 0; i < 3; i++) a[i] = max(0., min(2. / 3, a[i]));
  for (int j = 0; j < 32; j++) {
    bool done = true;
    double s = a[0] + a[1] + a[2];
    if (s < 1) {
      double w = (1 - s) / 3;
      int big = 0;
      for (int i = 0; i < 3; i++)
        if (a[i] + w >= 2. / 3) big++;
      for (int i = 0; i < 3; i++) a[i] = min(2. / 3, a[i] + w);
      if (big) done = false;
    }
    for (int i = 0; i < 3; i++) {
      int l = (i + 1) % 3, r = (i + 2) % 3;
      double w = a[l] + a[r] - a[i] - 1;
      if (w > 0) {
        a[i] += w / 3;
        a[l] -= w / 3;
        a[r] -= w / 3;
        done = false;
      }
    }
    if (done) break;
  }
  return a;
}
// Projected ascent gets into the basin of a peak before the second-order steps.
static void maximize(int n, int d, double N, double* b, double* G, int jacobi,
                     int count, P* points, double* value, int it) {
  for (int pos = 0; pos < count; pos++) {
    P x = points[pos], g;
    double current = eval(n, d, N, b, G, jacobi, x, g),
           scale = 0.0009 / (norm(g) + 1e-40);
    for (int z = 0; z < it; z++) {
      P y = project(x + g * scale);
      P dir = y - x;
      double step = norm(dir);
      if (step > 0.008) dir = dir * (0.008 / step);
      if (step < 2e-10) break;
      bool accepted = false;
      for (int trial = 0; trial < 8; trial++) {
        P r = x + dir, t;
        double v = eval(n, d, N, b, G, jacobi, r, t);
        if (v >= current + .0001 * dot(g, dir)) {
          double den = dot(g - t, dir);
          double newscale = den > 0 ? dot(dir, dir) / den : 2 * scale;
          scale = min(newscale, 50 * scale);
          if (z % 6 == 4) scale *= 6;
          g = t;
          current = v;
          x = r;
          accepted = true;
          break;
        }
        dir = dir * .25;
      }
      if (!accepted) break;
    }
    sortP(x);
    points[pos] = x;
    value[pos] = current;
  }
}
// Ascend from the current point using a damped Newton step in the angular
// variables. Constraints are affine in these variables, so it suffices to
// shorten the step.
P improve(int n, int d, double N, double* b, double* G, int jacobi, P x,
          int iterations) {
  static const P normal[] = {{1, 0, 0},  {0, 1, 0},  {0, 0, 1},    {-1, 0, 0},
                             {0, -1, 0}, {0, 0, -1}, {-1, -1, -1}, {-1, 1, 1},
                             {1, -1, 1}, {1, 1, -1}};
  static const double offset[] = {2. / 3, 2. / 3, 2. / 3, 0., 0.,
                                  0.,     -1.,    1.,     1., 1.};
  for (int it = 0; it < iterations; it++) {
    P g;
    double current = eval(n, d, N, b, G, jacobi, x, g);
    // Negative Hessian by centered differences of the analytic gradient.
    P H[3];
    for (int i = 0; i < 3; i++) {
      P u = x, v = x, a, c;
      double eps = 0.0000008;
      u[i] += eps;
      v[i] -= eps;
      eval(n, d, N, b, G, jacobi, u, a);
      eval(n, d, N, b, G, jacobi, v, c);
      H[i] = (c - a) * (.5 / eps);
    }
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++) H[i][j] = H[j][i] = .5 * (H[i][j] + H[j][i]);
    double high = max({abs(H[0][0]), abs(H[1][1]), abs(H[2][2]), 1e-32});
    P dir{}, M[3];
    // Diagonal damping until the pivots are positive.
    for (double lambda = 1.e-10;; lambda *= 10) {
      P h[3] = {H[0], H[1], H[2]};
      for (int i = 0; i < 3; i++) {
        M[i] = P{};
        M[i][i] = 1;
        h[i][i] += lambda * max(abs(h[i][i]), high * 1.e-6);
      }
      bool definite = true;
      for (int i = 0; i < 3; i++) {
        if (h[i][i] <= 1e-14 * high) {
          definite = false;
          break;
        }
        double f = 1 / h[i][i];
        M[i] = M[i] * f;
        h[i] = h[i] * f;
        for (int j = 0; j < 3; j++)
          if (j != i) {
            M[j] = M[j] - M[i] * h[j][i];
            h[j] = h[j] - h[i] * h[j][i];
          }
      }
      if (definite) break;
      if (!(lambda < 1.e7)) return x;
    }
    auto mul = [&](P v) { return P{dot(M[0], v), dot(M[1], v), dot(M[2], v)}; };
    // Restrict the motion to active faces in the damped Hessian metric.
    dir = mul(g);
    for (int i = 0; i < 3; i++) {
      int key = -1;
      double frac = 1;
      for (int j = 0; j < 10; j++) {
        double gap = max(0., offset[j] - dot(normal[j], x)),
               dv = dot(normal[j], dir);
        if (dv > 1.e-12 && dv * frac > gap) {
          key = j;
          frac = gap / dv;
        }
      }
      if (key < 0) break;
      if (frac > .025) {
        dir = dir * frac;
        break;
      }
      P a = normal[key], v = mul(a);
      double h = dot(a, v);
      if (h <= 1.e-18) {
        dir = dir * frac;
        break;
      }
      dir = dir - v * (dot(dir, a) * (1 - frac) / h);
      for (int j = 0; j < 3; j++) M[j] = M[j] - v * (v[j] / h);
    }
    double h = norm(dir);
    if (h > 0.008) dir = dir * (0.008 / h);
    if (h < 1.e-11) break;
    bool accepted = false;
    for (int j = 0; j < 7; j++) {
      P r = project(x + dir), gr;
      double v = eval(n, d, N, b, G, jacobi, r, gr);
      if (v > current) {
        accepted = true;
        x = r;
        break;
      }
      dir = dir * .25;
    }
    if (!accepted) break;
  }
  return x;
}
}  // namespace
extern "C" void polish(int n, int d, double N, double* b, double* G, int jacobi,
                       int count, double* points, double* value, int it) {
  if (d < 2 || d > limit || n < 4 || N < 3) return;
  for (int i = 0; i < count; i++, points += 3) {
    P g, x = {points[0], points[1], points[2]};
    maximize(n, d, N, b, G, jacobi, 1, &x, value + i, 27);
    x = improve(n, d, N, b, G, jacobi, x, it);
    sortP(x);
    value[i] = eval(n, d, N, b, G, jacobi, x, g);
    for (int j = 0; j < 3; j++) points[j] = x[j];
  }
}
