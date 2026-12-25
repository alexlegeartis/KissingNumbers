// Exact enumeration and rejection checks for the restricted models in README.md.
// Compile with g++ -std=c++17 -O3 -march=native (uses libstdc++ bitset::_Find_first).
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace std;
using Mask = uint64_t;
using Masks = vector<Mask>;
using Star = pair<int, Mask>;
using Edge = pair<Star, Star>;

void require(bool test, const char *what) {
    if (!test) throw runtime_error(what);
}

int weight(Mask x) { return __builtin_popcountll(x); }
Mask bit(int i) { return Mask(1) << i; }
bool contains(Mask x, Mask y) { return (x & y) == y; }

// Mark each five-set owned by a full support by its combinatorial rank.
// When a coordinate is appended we need only test five-sets containing it.
constexpr Mask split_axes = 0x100000001ULL;

struct Octads {
    int d, choose[41][6] = {}, axis[8] = {};
    vector<unsigned char> used;
    vector<pair<Mask, Mask>> banks;
    Masks anchors, free;

    Octads(istream &input, int expected, int count, int pairs) {
        int n, k;
        require(bool(input >> d >> n >> k) && d == expected && n == count && k == pairs,
                "input header");
        for (int i = 0; i <= d; ++i) {
            choose[i][0] = 1;
            for (int j = 1; j <= min(i, 5); ++j)
                choose[i][j] = choose[i-1][j-1] + choose[i-1][j];
        }
        used.resize(choose[d][5]);
        for (int i = 0; i < k; ++i) {
            Mask a, b;
            require(bool(input >> a >> b) && !(a & b) && weight(a) == 24 &&
                    weight(b) == 2 && (a | b) < bit(d), "dense masks");
            banks.emplace_back(a, b);
        }
        if (d == 33) require(banks.at(0) == make_pair(Mask(0xffffff00), split_axes),
                             "33D split bank");
        for (int i = 0; i < n; ++i) {
            Mask x;
            require(bool(input >> x) && x < bit(d) && weight(x) == 8 && allowed(x),
                    "anchor mask");
            anchors.push_back(x);
            for (Mask y = x; y; y = (y-1) & x) if (weight(y) == 5) {
                int rank = 0, j = 1;
                for (Mask z = y; z; z &= z-1) rank += choose[__builtin_ctzll(z)][j++];
                require(!used.at(rank), "two anchors share five axes");
                used[rank] = 1;
            }
        }
        enumerate(0, 0, 0);
        cout << d << "D  anchors " << n << "  surviving supports " << free.size() << endl;
    }

    bool split(Mask x) const {
        return d == 33 && contains(x, split_axes) && weight(x & 0xffffff00ULL) >= 5;
    }

    bool allowed(Mask x) const {
        for (auto [a, b] : banks)
            if (weight(a & x) + 2 * weight(b & x) > 8) return false;
        return true;
    }

    bool blocked(int i, int t) const {
        for (int a = 3; a < i; ++a)
            for (int b = 2; b < a; ++b)
                for (int c = 1; c < b; ++c)
                    for (int e = 0; e < c; ++e)
                        if (used[choose[t][5] + choose[axis[a]][4] + choose[axis[b]][3]
                                 + choose[axis[c]][2] + axis[e]]) return true;
        return false;
    }

    void enumerate(int i, int first, Mask m) {
        if (i == 8) {
            if (allowed(m) || split(m)) free.push_back(m);
            return;
        }
        for (int t = first; t <= d - 8 + i; ++t) if (!blocked(i, t)) {
            axis[i] = t;
            enumerate(i + 1, t + 1, m | bit(t));
        }
    }
};

// Necessary pair and triangle tests on the four-set complements in twelve axes.
namespace Twelve {
using Set = bitset<256>;
Set allowed[256][256];
int chosen[16];

void exclude(Set candidates, int depth, int target) {
    require(depth < target, "a family survived the pair and triangle tests");
    while (int(candidates.count()) >= target - depth) {
        int v = candidates._Find_first();
        candidates.reset(v);
        auto next = candidates & allowed[v][v];
        for (int i = 0; i < depth; ++i) next &= allowed[v][chosen[i]];
        chosen[depth] = v;
        exclude(next, depth + 1, target);
    }
}

void verify(Masks v, int cap) {
    Mask axes = 0;
    for (Mask m : v) axes |= m;
    require(weight(axes) == 12 && v.size() <= 256, "twelve-axis reduction");
    for (Mask &m : v) m ^= axes;
    int n = v.size();
    Set start;
    for (int i = 0; i < n; ++i) {
        start.set(i);
        for (int j = 0; j < n; ++j) {
            auto &s = allowed[i][j];
            s.reset();
            for (int k = 0; k < n; ++k) {
                Mask a = v[i] & v[j], b = v[i] & v[k], c = v[j] & v[k];
                if (i == j ? weight(b) <= 2 : (!a || !b || !c || (a == b && b == c)))
                    s.set(k);
            }
        }
    }
    exclude(start, 0, cap + 1);
    cout << "  axes 0x" << hex << axes << dec << "  residual cap at occupancy >=64: "
         << cap * 64 << endl;
}
} // namespace Twelve

// Colour a compatibility graph into independent sets. Iterating backwards
// makes each colour a bound on the clique number of the remaining prefix.
template<size_t N>
void no_larger_clique(bitset<N> candidates, int depth, int cap, const bitset<N> *adj) {
    require(depth <= cap, "clique exceeds the asserted bound");
    int order[N], colour[N], n = 0, c = 0;
    auto left = candidates;
    while (left.any()) {
        ++c;
        auto available = left;
        while (available.any()) {
            int v = available._Find_first();
            left.reset(v);
            available.reset(v);
            available &= ~adj[v];
            order[n] = v;
            colour[n++] = c;
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        if (depth + colour[i] <= cap) return;
        int v = order[i];
        no_larger_clique(candidates & adj[v], depth + 1, cap, adj);
        candidates.reset(v);
    }
}

// After three signs are fixed, the five remaining signed entries must
// have inner product at most one.
namespace Core {
constexpr int N = 13 * 32;
using Set = bitset<N>;
Set adj[N];

void verify(Mask core, const Masks &family, int cap) {
    require(weight(core) == 3 && family.size() <= 13, "core dimensions");
    vector<pair<Mask, Mask>> words;
    for (Mask m : family) {
        Mask s = m ^ core;
        require(weight(s) == 5, "missing core");
        for (Mask t = s;; t = (t-1) & s) {
            words.emplace_back(s, t);
            if (!t) break;
        }
    }
    int n = words.size();
    for (int i = 0; i < n; ++i) {
        adj[i].reset();
        auto [m, s] = words[i];
        for (int j = 0; j < n; ++j) {
            auto [u, t] = words[j];
            Mask h = m & u;
            if (weight(h) - 2 * weight((s ^ t) & h) <= 1) adj[i].set(j);
        }
    }
    // Reflect individual axes to make one word on the first occupied
    // support all negative. Other words on this same support remain possible.
    Set later;
    for (int j = 0; j < n; ++j) later.set(j);
    for (int i = 0; i < n; i += 32) {
        no_larger_clique(adj[i] & later, 1, cap, adj);
        for (int j = i; j < i + 32; ++j) later.reset(j);
    }
    cout << "  core 0x" << hex << core << dec << "  supports " << family.size()
         << "  cap " << 8 * cap << endl;
}
} // namespace Core

// Enumerate individual star banks and the reciprocal pairs not excluded by
// the anchors. Other conflicts between stars can safely be ignored here.
vector<Star> possible_stars(const Octads &o) {
    vector<Star> stars;
    for (int c = 0; c < o.d; ++c) {
        // Mark forbidden triples in a direct address table.
        bool hit[40][40][40] = {};
        for (Mask m : o.anchors) if (m & bit(c)) {
            vector<int> leaf;
            for (int i = 0; i < o.d; ++i)
                if (i != c && (m & bit(i))) leaf.push_back(i);
            for (int i = 0; i < 7; ++i)
                for (int j = 0; j < i; ++j)
                    for (int k = 0; k < j; ++k)
                        hit[leaf[i]][leaf[j]][leaf[k]] = true;
        }
        for (int i = 3; i < o.d; ++i) for (int j = 2; j < i; ++j)
            for (int k = 1; k < j; ++k) for (int l = 0; l < k; ++l) {
                Mask s = bit(i) | bit(j) | bit(k) | bit(l);
                if (s & bit(c)) continue;
                bool ok = true;
                for (auto [a, b] : o.banks)
                    if (weight(s & a) + 2*weight(s & b) + 2*weight(bit(c) & a)
                        + 4*weight(bit(c) & b) > 8) ok = false;
                if (!ok) continue;
                if (!hit[i][j][k] && !hit[i][j][l] && !hit[i][k][l] && !hit[j][k][l])
                    stars.emplace_back(c, s);
            }
    }
    return stars;
}

set<Edge> reciprocal(const vector<Star> &stars) {
    set<Edge> pairs;
    for (auto x : stars) for (auto y : stars)
        if (x.first < y.first && (x.second & bit(y.first)) && (y.second & bit(x.first))
            && !(x.second & y.second)) pairs.emplace(x, y);
    cout << "  possible stars " << stars.size() << "  reciprocal pairs " << pairs.size() << endl;

    return pairs;
}

bool blocks(Star s, Mask m) {
    return (m & bit(s.first)) && weight(s.second & m) == 3;
}

// Every reciprocal pair can be represented by its two stars. Count a clique
// of such pairs. Vertices may use the same star in several different pairs.
bool star_match(Star a, Star b) {
    if (a == b) return true;
    int common = weight(a.second & b.second);
    if (a.first == b.first) return !common;
    return common + 2*int(bool(a.second & bit(b.first)))
                  + 2*int(bool(b.second & bit(a.first))) <= 4;
}

void star_clique(const set<Edge> &pairs, int cap) {
    constexpr int N = 2112;
    require(pairs.size() <= N, "star graph size");
    vector<Edge> v(pairs.begin(), pairs.end());
    vector<bitset<N>> graph(v.size());
    bitset<N> all;
    for (size_t i = 0; i < v.size(); ++i) {
        all.set(i);
        auto [a,b] = v[i];
        for (size_t j = 0; j < i; ++j) {
            auto [c,d] = v[j];
            if (star_match(a,c) && star_match(a,d) && star_match(b,c) && star_match(b,d)) {
                graph[i].set(j);
                graph[j].set(i);
            }
        }
    }
    no_larger_clique(all, 0, cap, graph.data());
}

void verify_middle(const Octads &o, int units, int credits, int total) {
    if (!units) require(o.free.empty(), "35D has an extra support");
    else Twelve::verify(o.free, units);
    auto pairs = reciprocal(possible_stars(o));
    if (o.d == 36) {
        require(pairs.size() == 1, "36D reciprocal pair");
        auto [a, b] = *pairs.begin();
        Masks v;
        for (Mask m : o.free) if (!blocks(a,m) && !blocks(b,m)) v.push_back(m);
        require(v.size() == 52, "36D star reduction");
        Twelve::verify(v, 8);
    } else star_clique(pairs, credits);
    int dense = 131072 + 16384 * o.banks.size();
    int sparse = 128 * o.anchors.size() + 64 * units + 2 * o.d * (o.d-1) + 4 * credits;
    require(sparse + dense == total, "35-38D cap");
    cout << "  joint cap with " << dense << " dense points " << total << endl;
}

void verify39(const Octads &o) {
    map<Mask, Masks> cores;
    Masks other;
    for (Mask m : o.free) {
        array<int, 5> sizes;
        for (int j = 0; j < 5; ++j) sizes[j] = weight((m >> (8*j)) & 255);
        sort(sizes.begin(), sizes.end());
        Mask key = 0;
        if (sizes != array<int, 5>{0,1,1,3,3}) {
            for (int j = 0; j < 5; ++j) for (Mask tag : {13, 98}) {
                Mask core = tag << (8*j);
                if (contains(m, core)) {
                    require(!key, "overlapping core classes");
                    key = core;
                }
            }
        }
        if (key) cores[key].push_back(m);
        else other.push_back(m);
    }
    require(cores.size() == 6 && other.size() == 665, "39D partition");
    auto stars = possible_stars(o);
    auto unpaid = reciprocal(stars);
    require(stars.size() == 1276 && unpaid.size() == 900, "39D star census");
    vector<int> cover(other.size(), 0);
    int total = 0, assigned = 0;
    ifstream input("weights39.txt");
    for (int row = 0; row < 769; ++row) {
        Mask f;
        int w, n;
        require(bool(input >> f >> w >> n) && f < bit(39) && weight(f) == 5
                && w > 0 && w <= 32 && 0 <= n && n <= w, "weight row");
        total += w;
        assigned += n;
        Masks covered;
        for (size_t i = 0; i < other.size(); ++i) if (contains(other[i], f)) {
            cover[i] += w;
            covered.push_back(other[i]);
        }
        for (int j = 0; j < n; ++j) {
            Star a, b;
            require(bool(input >> a.first >> a.second >> b.first >> b.second)
                    && unpaid.erase({a, b}) == 1, "missing or repeated reciprocal pair");
            for (Mask m : covered)
                require(blocks(a, m) || blocks(b, m), "unpaid five-set");
        }
    }
    require((input >> ws).eof() && total == 10368 && assigned == 896 &&
            *min_element(cover.begin(), cover.end()) >= 32, "cover totals");
    cout << "  five-set weight " << total << "  assigned pairs " << assigned << endl;
    Star special{36, 0x80808080ULL};
    require(unpaid.size() == 4, "unassigned pairs");
    for (auto [a, b] : unpaid) require(a == special || b == special, "special star");
    Masks retained;
    for (Mask m : cores.at(13)) if (!blocks(special, m)) retained.push_back(m);
    Core::verify(13, retained, 22);
    for (auto &[key, family] : cores) Core::verify(key, family, 24);
    int cap = 128 * (o.anchors.size() + total / 32) + 192 * cores.size() + 4 * 741;
    require(cap == 447764 && cap + 393216 == 840980, "39D cap");
    cout << "  sparse cap " << cap << "  with 393216 dense points " << cap + 393216 << endl;
}

#include "parity32.hpp"
#include "split33.hpp"
#include "paired40.hpp"

int main() {
    ifstream input("inputs.txt");
    Parity::verify(Octads(input, 32, 1705, 0));
    Split::verify(Octads(input, 33, 1819, 1));
    Split::verify(Octads(input, 34, 1981, 1));
    const int counts[] = {2137, 2383, 2570, 2770, 3142};
    const int pairs[] = {3, 6, 8, 12, 0};
    for (int i = 0; i < 5; ++i) {
        Octads o(input, 35 + i, counts[i], pairs[i]);
        if (i == 0) verify_middle(o, 0, 51, 456344);
        if (i == 1) verify_middle(o, 9, 0, 537496);
        if (i == 2) verify_middle(o, 9, 24, 594440);
        if (i == 3) verify_middle(o, 8, 20, 685644);
        if (i == 4) verify39(o);
    }
    require((input >> ws).eof(), "input length");
    Paired::verify();
    cout << "PASS" << endl;
}
