// Exact search for individual point exchanges in the 32-dimensional shell.
// The only input is the alphabet and product list written by optimality.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;

void require(bool ok, const char *message) {
    if (!ok)
        throw runtime_error(message);
}
template <class T> void read_items(T *data, int length) {
    require(fread(data, sizeof(T), length, stdin) == size_t(length), "incomplete input");
}
using P = array<int, 4>;
using V = array<int8_t, 8>;
constexpr int R = 120, H = 1200, M = 4560, N = 13321;
struct Dot {
    int16_t mx = 0, multiplicity = 0;
};
vector<vector<V>> groups;
V rays[N];
vector<P> prod;
vector<Dot> vals[N];
vector<int> offset;
vector<array<int, 4>> flip;
int dot(const V &x, const V &y) {
    int s = 0;
    for (int i = 0; i < 8; i++)
        s += x[i] * y[i];
    require(s % 4 == 0, "nonintegral scaled inner product");
    return s / 4;
}
// Each candidate stores the old points blocking it and four signed ray IDs.
constexpr int K = 24;
struct Cand {
    int d, nb[K];
    int x[4];
};
int m, n, limit;
vector<Cand> C;
vector<vector<int>> nh;
int base[1201][8];
int8_t dtab[2401][2401];
// The local table is scaled by 1/4. The admissible bound is 16/4.
bool conflict(int u, int v) {
    auto &a = C[u].x, &b = C[v].x;
    return dtab[a[0]][b[0]] + dtab[a[1]][b[1]] + dtab[a[2]][b[2]] + dtab[a[3]][b[3]] > 4;
}
struct Solver {
    int root;
    vector<uint8_t> in, used;
    int B[K], A[K + 1], b = 0, a = 0;
    uint64_t visits = 0;
    Solver() : in(m), used(n) {}
    bool allowed(int x) {
        if (used[x])
            return false;
        auto &v = C[x];
        int extra = 0;
        for (int j = 0; j < v.d; j++)
            if (!in[v.nb[j]] && b + (++extra) > limit)
                return false;
        for (int i = 0; i < a; i++)
            if (conflict(A[i], x))
                return false;
        return true;
    }
    int add(int x) {
        int old = b;
        used[x] = 1;
        A[a++] = x;
        auto &s = C[x];
        for (int j = 0; j < s.d; j++)
            if (in[s.nb[j]]++ == 0)
                B[b++] = s.nb[j];
        return old;
    }
    void undo(int x, int old) {
        b = old;
        a--;
        used[x] = 0;
        auto &s = C[x];
        for (int j = 0; j < s.d; j++)
            in[s.nb[j]]--;
    }
    // At this node A contains independent insertions. B is their union of
    // blockers. The 'in' counters keep the number of chosen insertions
    // adjacent to each blocker. The 'used' flags also mark exclusions made
    // by previous siblings, so that each disjunction is searched just once.
    void run() {
        visits++;
        if (a > b) {
#pragma omp critical
            {
                cerr << "WIN " << a << "/" << b << endl;
                for (int j = 0; j < a; j++)
                    cerr << A[j] << " ";
                cerr << endl;
                exit(1);
            }
        }
        // A smallest improvement uses each blocker at least twice.
        // Choose the singleton with the fewest compatible extensions.
        vector<int> opts, cur;
        bool some = false;
        for (int i = 0; i < b; i++)
            if (in[B[i]] == 1) {
                cur.clear();
                for (int x : nh[B[i]]) {
                    if (x >= root)
                        break;
                    if (allowed(x))
                        cur.push_back(x);
                    if (some && cur.size() >= opts.size())
                        break;
                }
                if (cur.empty())
                    return;
                if (!some || cur.size() < opts.size())
                    opts.swap(cur);
                some = true;
            }
        // If there are no singletons, connectedness still requires a new
        // point touching a blocker already in B.
        if (!some) {
            for (int i = 0; i < b; i++)
                for (int x : nh[B[i]]) {
                    if (x >= root)
                        break;
                    if (allowed(x)) {
                        opts.push_back(x);
                        used[x] = 1;
                    }
                }
            for (int x : opts)
                used[x] = 0;
        }
        for (int x : opts) {
            int old = add(x);
            run();
            undo(x, old);
            used[x] = 1;
        }
        for (int x : opts)
            used[x] = 0;
    }
};

struct Orbit {
    P ray;
    vector<int> blockers;
};
vector<Orbit> good;
int seen = 0;

// Find the actual blockers after the lower bound filters. Products have
// independent signs. A single representative determines the whole orbit.
void rec(const P &v) {
    vector<int> f;
    bool self = false;
    for (size_t k = 0; k < prod.size(); k++) {
        auto &p = prod[k];
        if (vals[v[0]][p[0]].mx + vals[v[1]][p[1]].mx + vals[v[2]][p[2]].mx + vals[v[3]][p[3]].mx <=
            4)
            continue;
        int idx = offset[k];
        for (auto &r : groups[p[0]])
            for (auto &s : groups[p[1]])
                for (auto &u : groups[p[2]])
                    for (auto &w : groups[p[3]]) {
                        int d = dot(rays[v[0]], r) + dot(rays[v[1]], s) + dot(rays[v[2]], u) +
                                dot(rays[v[3]], w);
                        if (d == 8)
                            self = true;
                        if (d > 4) {
                            f.push_back(idx);
                            if (int(f.size()) > limit)
                                return;
                        }
                        idx++;
                    }
    }
    require(!f.empty(), "single insertion found");
    int count = 1 << count_if(v.begin(), v.end(), [](int x) { return x != 0; });
    if (self) {
        require(f.size() == 1, "old set is inconsistent");
#pragma omp atomic
        seen += count;
    } else {
        // Every survivor with at most 24 blockers has only short blocks.
        require(*max_element(v.begin(), v.end()) <= H, "unexpected long candidate");
#pragma omp critical
        good.push_back({v, move(f)});
    }
}
struct Match {
    uint16_t pos, mult;
};
using Grid = array<int, R * R>;
vector<Match> lists[5][600][600];
// For 2110, fix the location and ray of the heavy block. For each
// product count only combinations attaining all local maxima. The other
// two variable slots are roots, indexed by a table of 120 by 120 cells.
void triples() {
    for (auto &p : prod)
        for (int j = 0; j < 4; j++)
            for (int k = j + 1; k < 4; k++) {
                int a = p[j], b = p[k];
                for (int t = 1; t <= 4; t++) {
                    auto &v = lists[t][a][b];
                    if (!v.empty())
                        continue;
                    int u = 0;
                    for (int s = 1; s <= R; s++)
                        for (int x = 1; x <= R; x++, u++) {
                            auto &c = vals[s][a], &d = vals[x][b];
                            if (c.mx + d.mx + t > 4)
                                v.push_back(
                                    {(uint16_t)u, (uint16_t)(c.multiplicity * d.multiplicity)});
                        }
                    if (v.empty())
                        v.push_back({0, 0});
                }
            }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            for (int k = j + 1; k < 4; k++)
                if (i != j && i != k) {
                    int l = 6 - i - j - k;

#pragma omp parallel for schedule(dynamic, 4)
                    for (int h = R + 1; h <= H; h++) {
                        P x = {};
                        x[i] = h;
                        Grid cnt = {};
                        for (auto &p : prod) {
                            auto &d = vals[h][p[i]];
                            if (!d.mx)
                                continue;
                            require(d.mx <= 4, "heavy maximum");
                            int mult = d.multiplicity * groups[p[l]].size();
                            for (auto q : lists[d.mx][p[j]][p[k]])
                                cnt[q.pos] += mult * q.mult;
                        }
                        for (int t = 0; t < R * R; t++)
                            if (cnt[t] <= limit) {
                                x[j] = 1 + t / R;
                                x[k] = 1 + t % R;
                                rec(x);
                            }
                    }
                }
}
static int T[4][R][R][R];
// For 1111 use just the products of type 2110 as a first filter.
// Accumulate the same lower bound on each projection to three slots.
// The two root contributions never exceed two apiece.
void roots() {
    for (auto &p : prod)
        if (count(p.begin(), p.end(), 0) == 1) {
            int i = -1, j = -1, k = -1, l = -1;
            for (int z = 0; z < 4; z++) {
                if (!p[z])
                    l = z;
                else if (dot(groups[p[z]][0], groups[p[z]][0]) == 4)
                    i = z;
                else if (j == -1)
                    j = z;
                else
                    k = z;
            }
            require(i >= 0 && j >= 0 && k >= 0 && l >= 0, "triple positions");
            int x[4] = {};
            auto idx = [&](int a) { return x[a + (a >= l)] - 1; };
            for (x[i] = 1; x[i] <= R; x[i]++) {
                auto h = vals[x[i]][p[i]];
                if (!h.mx)
                    continue;
                for (x[j] = 1; x[j] <= R; x[j]++) {
                    auto a = vals[x[j]][p[j]];
                    if (h.mx + a.mx <= 2)
                        continue;
                    for (x[k] = 1; x[k] <= R; x[k]++) {
                        auto b = vals[x[k]][p[k]];
                        if (a.mx + b.mx + h.mx > 4)
                            T[l][idx(0)][idx(1)][idx(2)] +=
                                a.multiplicity * b.multiplicity * h.multiplicity;
                    }
                }
            }
        }

#pragma omp parallel for schedule(dynamic, 1)
    for (int a = 0; a < R; a++)
        for (int b = 0; b < R; b++)
            for (int c = 0; c < R; c++) {
                int s = T[3][a][b][c];
                if (s > limit)
                    continue;
                for (int d = 0; d < R; d++)
                    if (s + T[0][b][c][d] + T[1][a][c][d] + T[2][a][b][d] <= limit) {
                        rec(P{a + 1, b + 1, c + 1, d + 1});
                    }
            }
}
// The other three types need no preliminary filter.
void paired() {
#pragma omp parallel for schedule(dynamic, 1)
    for (int a = R + 1; a <= H; a++)
        for (int b = R + 1; b <= H; b++)
            for (int i = 0; i < 4; i++)
                for (int j = i + 1; j < 4; j++) {
                    P x = {};
                    x[i] = a;
                    x[j] = b;
                    rec(x);
                }
#pragma omp parallel for schedule(dynamic, 1)
    for (int a = H + 1; a <= M; a++)
        for (int b = 1; b <= R; b++)
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++)
                    if (i != j) {
                        P x = {};
                        x[i] = a;
                        x[j] = b;
                        rec(x);
                    }
#pragma omp parallel for
    for (int a = M + 1; a < N; a++)
        for (int i = 0; i < 4; i++) {
            P x = {};
            x[i] = a;
            rec(x);
        }
}
void prepare() {
    static_assert(sizeof(int) == 4);
    int g = 0, z = 0;
    read_items(&g, 1);
    read_items(&z, 1);
    require(g > 0 && g <= 600 && z == 9791, "product header");
    groups.resize(g);
    prod.resize(z);
    for (auto &v : groups) {
        int h;
        read_items(&h, 1);
        require(h > 0 && h <= 240, "factor size");
        v.resize(h);
        read_items(v.data(), h);
    }
    read_items(rays, N);
    read_items(prod.data(), z);
    for (int i = 0; i <= H; i++)
        copy(rays[i].begin(), rays[i].end(), base[i]);
    vector<vector<int>> neg(g);
    for (int j = 0; j < g; j++) {
        auto &v = groups[j];
        for (V y : v) {
            for (auto &t : y)
                t = -t;
            auto r = find(v.begin(), v.end(), y);
            require(r != v.end(), "factor is missing an antipode");
            neg[j].push_back(int(r - v.begin()));
        }
    }
    for (auto &p : prod) {
        int size = 1;
        for (int j : p) {
            require(j >= 0 && j < g, "factor id");
            size *= int(groups[j].size());
        }
        offset.push_back(flip.size());
        for (int a = 0; a < size; a++) {
            int stride = 1;
            array<int, 4> flips;
            for (int j = 3; j >= 0; j--) {
                int s = groups[p[j]].size(), ix = a / stride % s;
                flips[j] = int(flip.size()) + stride * (neg[p[j]][ix] - ix);
                stride *= s;
            }
            flip.push_back(flips);
        }
    }
    m = flip.size();
    require(m == 431824, "point count");
#pragma omp parallel for
    for (int i = 0; i < N; i++) {
        vals[i].resize(g);
        for (int j = 0; j < g; j++) {
            auto &t = vals[i][j];
            for (auto &v : groups[j]) {
                int h = dot(rays[i], v);
                if (h > t.mx) {
                    t.mx = h;
                    t.multiplicity = 0;
                }
                t.multiplicity += h == t.mx;
            }
            require(t.multiplicity > 0, "maximum");
        }
    }
}
void expand() {
    require(seen == m, "incomplete scan of old points");
    size_t size = 0;
    for (auto &o : good)
        size += 1 << count_if(o.ray.begin(), o.ray.end(), [](int x) { return x != 0; });
    C.reserve(size);
    for (auto &o : good) {
        int support = 0;
        for (int i = 0; i < 4; i++)
            if (o.ray[i])
                support |= 1 << i;
        for (int signs = support;; signs = (signs - 1) & support) {
            Cand c = {};
            c.d = o.blockers.size();
            copy(o.blockers.begin(), o.blockers.end(), c.nb);
            for (int i = 0; i < 4; i++) {
                bool change = signs >> i & 1;
                c.x[i] = H + (change ? -o.ray[i] : o.ray[i]);
                if (change)
                    for (int j = 0; j < c.d; j++)
                        c.nb[j] = flip[c.nb[j]][i];
            }
            C.push_back(c);
            if (!signs)
                break;
        }
    }
    vector<Orbit>().swap(good);
    nh.resize(m);
}
int main(int argc, char **argv) {
    limit = argc == 2 ? stoi(argv[1]) : K;
    require(limit >= 1 && limit <= K, "use a removal limit in 1..24");
    prepare();
    paired();
    triples();
    roots();
    cout << "All five layers scanned, " << good.size() << " candidate sign orbits" << endl;
    expand();
    if (limit == 24)
        require(C.size() == 13657408, "candidate count");
    for (int i = 0; i <= 2400; i++)
        for (int j = 0; j <= 2400; j++) {
            int s = 0;
            for (int k = 0; k < 8; k++)
                s += base[abs(i - 1200)][k] * base[abs(j - 1200)][k];
            dtab[i][j] = (i - 1200) * (j - 1200) < 0 ? -s / 4 : s / 4;
        }

    n = C.size();
    // Independent block sign flips preserve the old set. Start with the
    // lexicographically last sign variant of the greatest orbit chosen.
    auto key = [](const Cand &c) {
        uint64_t k = c.d;
        for (int x : c.x)
            k = k * 1201 + abs(x - 1200);
        return k;
    };
    sort(C.begin(), C.end(), [&](const Cand &a, const Cand &b) {
        if (key(a) != key(b))
            return key(a) < key(b);
        return lexicographical_compare(a.x, a.x + 4, b.x, b.x + 4);
    });
    for (int i = 0; i < n; i++)
        for (int j = 0; j < C[i].d; j++)
            nh[C[i].nb[j]].push_back(i);

    cout << "Searching " << n << " individual candidates" << endl;
    vector<long long> tot(limit + 1);
#pragma omp parallel
    {
        Solver S;
#pragma omp for schedule(dynamic, 64)
        for (int u = 0; u < n; u++)
            if (u == n - 1 || key(C[u]) != key(C[u + 1])) {
                auto v0 = S.visits;
                S.root = u;
                S.add(u);
                S.run();
                S.undo(u, 0);
#pragma omp atomic
                tot[C[u].d] += S.visits - v0;
            }
    }

    cout << "PASS  " << accumulate(tot.begin(), tot.end(), 0LL)
         << " search nodes, no improvement through " << limit << " deletions" << endl;
}
