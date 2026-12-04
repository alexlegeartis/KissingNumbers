// g++ -O3 -std=c++17 check.cpp -o check
// ./check < representatives.txt
// Each input line lists the five unoccupied vertices (integers 0 through 31).
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <queue>
#include <vector>
#include <string>
#include <utility>

namespace {
constexpr int max_grid = 512;
int grid = max_grid, scale = 32768;
bool prioritize_holes = false;
using Vec = std::array<int, 5>;
struct Box { Vec lower{}, upper{}; };
using State = std::array<Box, 32>;
int root[2 * max_grid + 1][2 * max_grid + 1];
std::uint32_t occupied;
std::int64_t nodes;

bool present(int v) { return (occupied >> v) & 1u; }
int weight(int mask) { return __builtin_popcount(static_cast<unsigned>(mask)); }

void make_root_table() {
    for (int a = 0; a <= 2 * grid; ++a) {
        for (int b = 0; b <= 2 * grid; ++b) {
            const std::int64_t n = std::int64_t(a) * b * scale * scale;
            std::int64_t t = std::sqrt(static_cast<long double>(n));
            // Correct the estimate entirely in integer arithmetic.
            while ((t + 1) * (t + 1) <= n) ++t;
            while (t * t > n) --t;
            root[a][b] = static_cast<int>(t);
        }
    }
}

// Intersect the interval bounds with sum(e_j) = grid.
bool normalize(Box& b) {
    const int lower = std::accumulate(b.lower.begin(), b.lower.end(), 0);
    const int upper = std::accumulate(b.upper.begin(), b.upper.end(), 0);
    if (lower > grid || upper < grid) return false;
    for (int i = 0; i < 5; ++i) {
        const int lo = b.lower[i], hi = b.upper[i];
        if (lo > hi) return false;
        b.lower[i] = std::max(lo, grid - upper + hi);
        b.upper[i] = std::min(hi, grid - lower + lo);
    }
    return true;
}

struct Extremes {
    int mismatch_mass = 0, count = 0;
    std::array<Vec, 64> values;
};

// On coordinates whose signs differ, minimizing the dot product permits
// minimizing their total squared deficit. On the other coordinates, the
// simplex slice has vertices with at most one coordinate away from an endpoint.
Extremes vertices(const Box& b, int mask) {
    Extremes out;
    Vec match{};
    int n = 0, min_mismatch = 0, max_match = 0;
    for (int i = 0; i < 5; ++i) {
        if (mask & (1 << i)) min_mismatch += b.lower[i];
        else { match[n++] = i; max_match += b.upper[i]; }
    }
    out.mismatch_mass = std::max(min_mismatch, grid - max_match);
    const int total = grid - out.mismatch_mass;
    for (int f = 0; f < n; ++f) {
        const int free_axis = match[f];
        for (int bits = 0; bits < (1 << (n - 1)); ++bits) {
            Vec e{};
            bool repeated = false;
            int k = 0, sum = 0;
            for (int j = 0; j < n; ++j) {
                if (f == j) continue;
                const int a = match[j];
                const bool high = (bits >> k++) & 1;
                if (high && b.lower[a] == b.upper[a]) { repeated = true; break; }
                e[a] = high ? b.upper[a] : b.lower[a];
                sum += e[a];
            }
            if (repeated) continue;
            e[free_axis] = total - sum;
            if (e[free_axis] < b.lower[free_axis] || e[free_axis] > b.upper[free_axis]) continue;
            // If all coordinates are endpoints, f = 0 already includes this vertex.
            if (f && (e[free_axis] == b.lower[free_axis] || e[free_axis] == b.upper[free_axis])) continue;
            assert(out.count < int(out.values.size()));
            out.values[out.count++] = e;
        }
    }
    assert(out.count > 0);
    return out;
}

// False certifies every cross pair has dot > 1/2. All quantities are
// multiplied by 4 * grid * scale. Round positive products down and subtract
// an upper bound on the magnitude of the negative products.
bool possible(Box a, Box b, int mask) {
    if (!normalize(a) || !normalize(b)) return false;
    const Extremes av = vertices(a, mask), bv = vertices(b, mask);
    const int h = weight(mask);
    const int ta = h * grid - av.mismatch_mass, tb = h * grid - bv.mismatch_mass;
    int neg = root[ta][tb] + 1; // Cauchy-Schwarz, with upward rounding
    if (h == 2) {
        const int i = __builtin_ctz(static_cast<unsigned>(mask));
        const int j = __builtin_ctz(static_cast<unsigned>(mask ^ (1 << i)));
        // Range of the squared first magnitude, with fixed two-coordinate mass.
        const int al = grid - std::min(a.upper[i], av.mismatch_mass - a.lower[j]);
        const int ah = grid - std::max(a.lower[i], av.mismatch_mass - a.upper[j]);
        const int bl = grid - std::min(b.upper[i], bv.mismatch_mass - b.lower[j]);
        const int bh = grid - std::max(b.lower[i], bv.mismatch_mass - b.upper[j]);
        // In disjoint angular intervals the closest endpoints maximize the product.
        if (ah * tb < bl * ta) neg = std::min(neg, root[ah][bl] + root[ta-ah][tb-bl] + 2);
        else if (bh * ta < al * tb) neg = std::min(neg, root[al][bh] + root[ta-al][tb-bh] + 2);
    }
    for (int p = 0; p < av.count; ++p) {
        for (int q = 0; q < bv.count; ++q) {
            int pos = 0;
            for (int i = 0; i < 5; ++i) if (!(mask & (1 << i)))
                pos += root[grid-av.values[p][i]][grid-bv.values[q][i]];
            if (pos - neg <= 2 * grid * scale) return true;
        }
    }
    return false;
}

// Trim proved-empty prefixes and suffixes. The open grid cell at the last
// feasible endpoint stays in the box, so a coordinate need not lie on the grid.
void restrict_coordinate(Box& b, const Box& partner, int mask, int i, bool upper) {
    int l = b.lower[i], r = b.upper[i];
    if (r-l < 2) return;
    Box test = b;
    if (upper) test.lower[i] = r-1;
    else test.upper[i] = l+1;
    if (possible(test, partner, mask)) return;
    while (r-l > 1) {
        const int m = (l+r)/2;
        test = b;
        if (upper) test.lower[i] = m;
        else test.upper[i] = m;
        const bool ok = possible(test, partner, mask);
        if (ok == upper) l = m;
        else r = m;
    }
    if (upper) b.upper[i] = r;
    else b.lower[i] = l;
}

bool propagate(State& s, int changed) {
    std::queue<int> queue;
    std::array<bool, 32> queued{};
    auto push = [&](int v) { if (!queued[v]) { queued[v] = true; queue.push(v); } };
    if (changed >= 0) push(changed);
    else for (int v = 0; v < 32; ++v) if (present(v)) push(v);
    while (!queue.empty()) {
        const int x = queue.front(); queue.pop(); queued[x] = false;
        if (!normalize(s[x])) return false;
        for (int y = 0; y < 32; ++y) {
            const int mask = x ^ y;
            if (y == x || !present(y) || weight(mask) > 2) continue;
            if (!possible(s[x], s[y], mask)) return false;
            for (int direction = 0; direction < 2; ++direction) {
                const int v = direction ? x : y, w = direction ? y : x;
                const Box before = s[v];
                for (int i = 0; i < 5; ++i) {
                    restrict_coordinate(s[v], s[w], mask, i, false);
                    restrict_coordinate(s[v], s[w], mask, i, true);
                }
                if (!normalize(s[v])) return false;
                if (before.lower != s[v].lower || before.upper != s[v].upper) push(v);
            }
        }
    }
    return true;
}

int missing_neighbors(int v) {
    int n = 0;
    for (int i = 0; i < 5; ++i) n += !present(v ^ (1 << i));
    return n;
}

// Returns false only when both sides of each split have been excluded.
// A small unresolved box or a budget stop is reported as open.
bool open(State s, int changed, std::int64_t budget) {
    if (++nodes > budget) return true;
    if (!propagate(s, changed)) return false;
    int best = -1, vertex = -1, axis = -1;
    for (int v = 0; v < 32; ++v) if (present(v)) {
        const int missing = missing_neighbors(v);
        for (int i = 0; i < 5; ++i) {
            const int width = s[v].upper[i] - s[v].lower[i];
            if (width < 2) continue;
            const int w = v ^ (1 << i);
            int score = 120000 * width / (missing ? 64 : 32);
            if (!present(w)) score = 3 * score / 4;
            else score = score * (13 - missing_neighbors(w)) / 13;
            // In a one-parity omission pattern, several singly covered words
            // can be competing for the same missing neighbor. Branch on the
            // deficit toward that neighbor early when requested.
            if (prioritize_holes && !present(w) && missing == 1) {
                int singles = 0;
                for (int j = 0; j < 5; ++j) {
                    const int u = w ^ (1 << j);
                    if (present(u) && missing_neighbors(u) == 1) ++singles;
                }
                score = score * (6 + singles * singles) / 3;
            }
            if (score > best) { best = score; vertex = v; axis = i; }
        }
    }
    if (vertex < 0) return true;
    const int m = (s[vertex].lower[axis] + s[vertex].upper[axis]) / 2;
    State left = s;
    left[vertex].upper[axis] = m;
    if (open(left, vertex, budget)) return true;
    s[vertex].lower[axis] = m;
    return open(s, vertex, budget);
}

int total_width(const State& s) {
    int sum = 0;
    for (int v = 0; v < 32; ++v) if (present(v)) {
        for (int a = 0; a < 5; ++a) sum += s[v].upper[a] - s[v].lower[a];
    }
    return sum;
}

// Probe a few alternative splits and prefer one that contracts both children.
// This affects search order only. A discarded half must fail propagate().
bool probe(State s, int depth, std::int64_t budget) {
    if (++nodes > budget) return true;
    for (;;) {
        std::vector<std::pair<int,int>> choices;
        for (int v = 0; v < 32; ++v) if (present(v)) {
            for (int i = 0; i < 5; ++i) {
                int width = s[v].upper[i] - s[v].lower[i];
                if (width < 2) continue;
                int w = v ^ (1 << i);
                int score = 120000 * width / (missing_neighbors(v) ? 64 : 32);
                score = present(w) ? score * (13-missing_neighbors(w))/13 : 3*score/4;
                choices.emplace_back(-score, 5*v+i);
            }
        }
        if (choices.empty()) return true;
        std::sort(choices.begin(), choices.end());
        const int candidates = std::min(int(choices.size()), depth <= 2 ? 135 : depth <= 6 ? 20 : 5);
        const int parent_width = total_width(s);
        std::int64_t best = -1;
        State next_left, next_right;
        bool forced = false;
        for (int c = 0; c < candidates; ++c) {
            const int v = choices[c].second / 5, a = choices[c].second % 5;
            const int m = (s[v].lower[a]+s[v].upper[a])/2;
            State left = s, right = s;
            left[v].upper[a] = m;
            right[v].lower[a] = m;
            bool lhs = propagate(left, v), rhs = propagate(right, v);
            if (!lhs && !rhs) return false;
            if (!lhs || !rhs) { s = lhs ? left : right; forced = true; break; }
            const std::int64_t score = std::int64_t(1+parent_width-total_width(left)) * (1+parent_width-total_width(right));
            if (score > best) { best=score; next_left=left; next_right=right; }
        }
        if (forced) continue;
        return probe(next_left, depth+1, budget) || probe(next_right, depth+1, budget);
    }
}

bool positive_control() {
    int count;
    if (!(std::cin >> count) || count != 26) return false;
    State s{};
    occupied=0;
    std::array<Vec,26> coords;
    std::array<int,26> den;
    for (int z=0; z<count; ++z) {
        for (int a=0; a<5; ++a) if (!(std::cin >> coords[z][a])) return false;
        if (!(std::cin >> den[z]) || den[z]<=0 || den[z]>10000) return false;
        int v=0;
        std::int64_t norm2=0;
        for (int a=0; a<5; ++a) {
            int x=coords[z][a];
            if (std::abs(std::int64_t(x))*2>den[z]) return false;
            if (x>0) v |= 1<<a;
            norm2 += std::int64_t(x)*x;
        }
        if (present(v) || norm2 != std::int64_t(den[z])*den[z]) return false;
        occupied |= std::uint32_t(1)<<v;
        for (int a=0; a<5; ++a) {
            const int x=coords[z][a];
            const std::int64_t num=grid*(norm2-4LL*x*x);
            s[v].lower[a]=int(num/norm2);
            s[v].upper[a]=int((num+norm2-1)/norm2);
        }
        for (int y=0; y<z; ++y) {
            int dot=0;
            for (int a=0; a<5; ++a) dot+=coords[y][a]*coords[z][a];
            if (2LL*dot>std::int64_t(den[y])*den[z]) return false;
        }
    }
    return propagate(s,-1);
}
} // namespace

int main(int argc, char** argv) {
    bool lookahead = false;
    for (int i=2; i<argc; ++i) {
        std::string flag(argv[i]);
        if (flag == "--probe") lookahead=true;
        else if (flag == "--holes") prioritize_holes=true;
        else if (flag == "--coarse") { grid=64; scale=4096; }
        else return 2;
    }
    make_root_table();
    if (argc>1 && std::string(argv[1])=="--control") {
        if (!positive_control()) return 1;
        std::cout << "26 rational rows pass exact geometry and box propagation\n";
        return 0;
    }
    const std::int64_t budget = argc > 1 ? std::stoll(argv[1]) : 10000000;
    int first;
    while (std::cin >> first) {
        occupied = ~std::uint32_t(0);
        auto remove = [](int v) { assert(0 <= v && v < 32 && present(v)); occupied ^= std::uint32_t(1) << v; };
        remove(first);
        for (int k = 1; k < 5; ++k) { int h; if (!(std::cin >> h)) return 2; remove(h); }
        State s{};
        for (int v = 0; v < 32; ++v) if (present(v)) {
            for (int j = 0; j < 5; ++j) s[v].upper[j] = present(v^(1<<j)) ? grid/2 : grid;
        }
        nodes = 0;
        const bool unresolved = lookahead ? (propagate(s,-1) && probe(s,0,budget)) : open(s,-1,budget);
        std::cout << std::hex << occupied << std::dec << ' ' << (unresolved ? "open" : "excluded") << ' ' << nodes << std::endl;
    }
}
