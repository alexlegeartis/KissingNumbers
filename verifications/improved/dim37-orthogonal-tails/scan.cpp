#include <algorithm>
#include <array>
#include <fstream>
#ifdef NDEBUG
#error Run with assertions
#endif
// Enumerate all C(37,8) possible supports. Bit zero denotes axis zero.
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U = uint64_t;
int choose[38][9]{};
int index5(U t) {
  int k = 1, v = 0;
  for (; t; t &= t - 1)
    v += choose[countr_zero(t)][k++];
  return v;
}
template <class F> bool visit(U t, F f) {
  // Drop each triple of bits once.
  for (U x = t; x; x &= x - 1)
    for (U y = x & (x - 1); y; y &= y - 1)
      for (U z = y & (y - 1); z; z &= z - 1)
        if (!f(index5(t ^ (x & -x) ^ (y & -y) ^ (z & -z))))
          return false;
  return true;
}
int main(int argc, char **argv) {
  assert(argc == 4);
  for (int i = 0; i <= 37; i++) {
    choose[i][0] = 1;
    for (int j = 1; j <= min(8, i); j++)
      choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j];
  }
  ofstream available(argv[1]), omissions(argv[2]);
  vector<bool> occupied(choose[37][5]), mandatory(choose[37][5]);
  array<bool, 2570> fixed{};
  ifstream file(argv[3]);
  int nf = 0;
  for (int k; file >> k;) {
    assert(k >= 0 && k < 2570 && !fixed[k]);
    fixed[k] = true;
    nf++;
  }
  assert(nf > 0);
  vector<U> released;
  vector<uint32_t> singles[5];
  int m = 0;
  for (U t; cin >> t;) {
    if (!fixed[m])
      released.push_back(t);
    m++;
    assert(t < (U(1) << 37) && popcount(t) == 8);
    visit(t, [&](int j) {
      assert(!occupied[j]);
      occupied[j] = true;
      mandatory[j] = fixed[m - 1];
      return true;
    });
    if (popcount(t >> 32) == 1)
      singles[countr_zero(t >> 32)].push_back(uint32_t(t));
  }
  assert(m == 2570);
  int scanned = 0, free = 0;
  for (U t = 255; t < (U(1) << 37);) {
    ++scanned;
    if (visit(t, [&](int j) { return !mandatory[j]; })) {
      if (visit(t, [&](int j) { return !occupied[j]; })) {
        available << t << '\n';
        ++free;
      } else
        assert(binary_search(released.begin(), released.end(), t));
    }
    U b = t & -t, h = t + b;
    t = h | (((h ^ t) / b) >> 2);
  }
  assert(scanned == choose[37][8] && free == 137);
  cout << "Fixed " << nf << ", released " << released.size() << endl;
  cout << "Sparse masks " << scanned << ", free " << free << endl;
  int seen = 0, remaining = 0;
  for (U t = 255; t < (U(1) << 32);) {
    ++seen;
    for (auto &rows : singles) {
      if (none_of(rows.begin(), rows.end(),
                  [&](uint32_t x) { return !(x & t); })) {
        omissions << t << '\n';
        ++remaining;
        break;
      }
    }
    U b = t & -t, h = t + b;
    t = h | (((h ^ t) / b) >> 2);
  }
  assert(seen == choose[32][8] && remaining == 80);
  cout << "Dense omissions " << seen << ", to check " << remaining << endl;
  assert(omissions && available);
}
