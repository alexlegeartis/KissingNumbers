// An upper Bernstein polynomial of degree 5. Match the endpoint ordinates
// and approximate the first two derivatives at both ends. Bound the error
// by exact degree elevation, independently of the quality of the fit.
template <typename Word>
std::array<I, 6> quintic(const Word* p, int n) {
  std::array<I, 6> q{};
  for (int j : {0, 5}) {
    int a = j ? n : 0, s = j ? -1 : 1;
    I x = p[a], y = p[a + s], z = p[a + 2 * s];
    q[j] = x;
    q[j + s] = x + n * (y - x) / 5;
    q[j + 2 * s] = 2 * q[j + s] - x + n * (n - 1) * (z - 2 * y + x) / 20;
  }
  I den = I(n) * (n - 1) * (n - 2) * (n - 3) * (n - 4), error = 0;
  for (int i = 1; i < n; ++i) {
    // den times the elevated ordinate at i. The weight of q[k]
    // is binom(5,k) times the falling factorials (i)_k (n-i)_{5-k}.
    I j = n - i;
    I a = ((j - 4) * q[0] + (5 * i) * q[1]) * (j - 3) + (10 * i * (i - 1)) * q[2];
    I b = ((i - 4) * q[5] + (5 * j) * q[4]) * (i - 3) + (10 * j * (j - 1)) * q[3];
    I r = a * (j * (j - 1) * (j - 2)) + b * (i * (i - 1) * (i - 2));
    error = std::max(error, I(p[i]) * den - r);
  }
  I lift = (error + den - 1) / den;
  for (auto& x : q) x += lift;
  return q;
}

// Reduce the last tensor coordinate, rotating it to the front.
template <typename Word>
Poly reduce_axis(const std::vector<Word>& p, int n) {
  int size = int(p.size()) / (n + 1);
  Poly q(6 * size);
  for (int i = 0; i < size; ++i) {
    auto line = quintic(&p[(n + 1) * i], n);
    for (int j = 0; j < 6; ++j) q[j * size + i] = line[j];
  }
  return q;
}
