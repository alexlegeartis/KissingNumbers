// Verify every unordered pair directly. The only irrational coordinate is +/-2
// sqrt(2).
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Row = array<int8_t, 37>;
struct Num {
  int a = 0, b = 0;
};
void add(Num &v, int a, int b) {
  if (abs(a) == 3 && abs(b) == 3)
    v.a += (a * b > 0 ? 8 : -8);
  else if (abs(a) == 3)
    v.b += (a > 0 ? 2 : -2) * b;
  else if (abs(b) == 3)
    v.b += (b > 0 ? 2 : -2) * a;
  else
    v.a += a * b;
}
int compare(Num v, int target) {
  int a = v.a - target, b = v.b;
  if (!b)
    return (a > 0) - (a < 0);
  if (b > 0)
    return a >= 0 || 2 * b * b > a * a ? 1 : -1;
  return a <= 0 || 2 * b * b > a * a ? -1 : 1;
}
struct Bits {
  uint32_t support = 0, neg = 0;
};
struct Set {
  array<int, 6> key;
  vector<Bits> rows;
};
struct Work {
  int i, j, lo, hi;
};
int main(int argc, char **argv) {
#ifdef NDEBUG
#error Run with assertions
#endif
  assert(argc == 3);
  int n = stoi(argv[2]);
  ifstream f(argv[1], ios::binary);
  vector<Row> all(n);
  map<array<int, 6>, vector<Bits>> classes;
  vector<int> mixed;
  for (int i = 0; i < n; i++) {
    auto &v = all[i];
    f.read((char *)v.data(), 37);
    assert(f);
    Bits w;
    Num norm;
    array<int, 6> k = {};
    bool other = false;
    for (int a = 0; a < 37; a++) {
      int x = v[a];
      assert(!x || abs(x) == 2 || abs(x) == 4 || abs(x) == 8 ||
             (a >= 32 && abs(x) == 3));
      add(norm, x, x);
      if (a >= 32)
        k[1 + a - 32] = x;
      else if (x) {
        w.support |= 1u << a;
        if (x < 0)
          w.neg |= 1u << a;
        if (k[0] && k[0] != abs(x))
          other = true;
        k[0] = abs(x);
      }
    }
    assert(norm.a == 128 && norm.b == 0);
    if (other)
      mixed.push_back(i);
    else
      classes[k].push_back(w);
  }
  assert(f.peek() == EOF);
  vector<Set> g;
  vector<Work> jobs;
  for (auto &[k, v] : classes)
    g.push_back({k, move(v)});
  sort(g.begin(), g.end(),
       [](auto &x, auto &y) { return x.rows.size() < y.rows.size(); });
  for (int i = 0; i < int(g.size()); i++)
    for (int j = 0; j <= i; j++) {
      int block = max(128, 2000000 / int(g[j].rows.size()));
      for (int h = 0; h < int(g[i].rows.size()); h += block)
        jobs.push_back({i, j, h, min(h + block, int(g[i].rows.size()))});
    }
  long long pairs = 0, contacts = 0, antipodes = 0, bad = 0;
#pragma omp parallel for schedule(dynamic, 1)                                  \
    reduction(+ : pairs, contacts, antipodes, bad)
  for (size_t t = 0; t < jobs.size(); t++) {
    auto [i, j, lo, hi] = jobs[t];
    auto &A = g[i], &B = g[j];
    Num tail;
    for (int k = 1; k <= 5; k++)
      add(tail, A.key[k], B.key[k]);
    int scale = A.key[0] * B.key[0];
    int safe = -33, eq = 33, anti = 33;
    for (int v = -32; v <= 32; v++) {
      Num s{tail.a + v * scale, tail.b};
      if (compare(s, 64) <= 0)
        safe = v;
      if (!compare(s, 64))
        eq = v;
      if (!compare(s, -128))
        anti = v;
    }
    if (!scale) {
      safe = safe == 32 ? 32 : -33;
      eq = eq == 32 ? 0 : 33;
      anti = anti == 32 ? 0 : 33;
    }
    for (int h = lo; h < hi; h++) {
      int count = i == j ? h : int(B.rows.size());
      pairs += count;
      auto x = A.rows[h];
      for (int l = 0; l < count; l++) {
        auto y = B.rows[l];
        uint32_t common = x.support & y.support;
        int v = popcount(common) - 2 * popcount(common & (x.neg ^ y.neg));
        bad += v > safe;
        contacts += v == eq;
        antipodes += v == anti;
      }
    }
  }
  vector<int> exceptional(n);
  for (int i : mixed)
    exceptional[i] = 1;
#pragma omp parallel for schedule(dynamic, 1)                                  \
    reduction(+ : pairs, contacts, antipodes, bad)
  for (size_t r = 0; r < mixed.size(); r++) {
    int i = mixed[r];
    for (int j = 0; j < n; j++)
      if (!exceptional[j] || j < i) {
        Num z;
        for (int k = 0; k < 37; k++)
          add(z, all[i][k], all[j][k]);
        ++pairs;
        bad += compare(z, 64) > 0;
        contacts += !compare(z, 64);
        antipodes += !compare(z, -128);
      }
  }
  assert(!bad && contacts && antipodes * 2 == n &&
         pairs == 1LL * n * (n - 1) / 2);
  cout << "PASS 37D " << n << " points " << pairs
       << " pairs, max dot 64, contacts " << contacts << ", antipodes "
       << antipodes << endl;
}
