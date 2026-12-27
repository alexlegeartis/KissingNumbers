// Exhaustive test for a new nonzero vector in {0,+1,-1}^38, normalized
// separately. Read the output of check_extension.py on standard input.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint64_t;
using namespace std;
constexpr Mask half = (1ULL << 19) - 1;
constexpr Mask body = (1ULL << 36) - 1;

void require(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

template <class Range> void read(Range& a) {
    for (auto& x : a) cin >> x;
}

// A weight n=8..24 vector cannot meet an octad in more than floor(sqrt(2n))
// coordinates unless the entire octad is selected. In that case even parity
// allows a product of at least six. For n>=18 retain that case for now.
struct Sparse {
    vector<Mask> octads;
    vector<array<int, 19>> group;
    vector<pair<Mask, int>> checks[20];
    int lo, hi, limit;
    void search(Mask a, Mask b, int i, int n) {
        if (n > hi || n + 19 - i < lo) return;
        for (auto [bits, t] : checks[i]) {
            int k = popcount(b & bits);
            if (k == t || (limit < 6 && k > t)) return;
        }
        if (i == 19) {
            require(n >= 18 && (!a || !b), "unexpected sparse survivor");
            return;
        }
        search(a, b, i+1, n);
        search(a, b | (1ULL << i), i+1, n+1);
    }
    void verify() {
        int n, m;
        cin >> n >> m;
        require(n == 3477 && m == 171, "sparse input");
        octads.resize(n);
        group.resize(m);
        read(octads);
        for (Mask x : octads)
            require(popcount(x) == 8 && popcount(x & half) <= 6 &&
                    popcount(x >> 19) <= 6, "octad split");
        for (auto& p : group) read(p);
        vector<char> seen(1 << 19);
        for (Mask a = 0; a <= half; ++a) {
            if (seen[a]) continue;
            // Each permutation also acts on the second half. For this
            // representative of the first half, try every second half.
            for (const auto& p : group) {
                Mask v = 0;
                for (Mask s = a; s; s &= s-1) v |= 1ULL << p[countr_zero(s)];
                seen[v] = 1;
            }
            for (limit = 4; limit <= 6; ++limit) {
                lo = (limit*limit+1)/2;
                hi = ((limit+1)*(limit+1)-1)/2;
                if (popcount(a) > hi) continue;
                for (auto& row : checks) row.clear();
                bool possible = true;
                for (Mask x : octads) {
                    int t = limit + 1 - popcount(x & a);
                    if (t <= 0) { possible = false; break; }
                    Mask y = x >> 19;
                    if (popcount(y) >= t) checks[bit_width(y)].push_back({y, t});
                }
                if (possible) search(a, 0, 0, popcount(a));
            }
        }
        cout << "Weights 8..24 reduced to 18 or 19 axes on a single line.\n";
    }
};

// Check the two remaining lines using distances to all four dense banks
// and direct comparisons with the 1024 points on the first line.
void lines(const array<int, 36>& columns, const array<int, 4>& offsets,
           const vector<int>& dist, const array<int, 38>& order,
           const array<int, 1024>& signs) {
    // Omitting index 19 leaves the whole line in place.
    int passed = 0;
    for (int start : {0, 19}) for (int omit = 0; omit <= 19; ++omit) {
        unsigned support = half & ~(1u << omit);
        int n = popcount(support);
        Mask axes = 0;
        for (auto x = support; x; x &= x-1)
            axes |= 1ULL << order[start+countr_zero(x)];
        unsigned heads = axes >> 36;
        int h = popcount(heads);
        // Minimize over arbitrary signs in the omitted body coordinates.
        auto projected = dist;
        for (Mask u = body & ~axes; u; u &= u-1) {
            int v = columns[countr_zero(u)];
            for (int i = 0; i < int(projected.size()); ++i)
                projected[i] = min(projected[i], projected[i ^ v]);
        }
        for (unsigned w = support; ; w = (w-1) & support) {
            int syndrome = 0;
            unsigned minus = 0;
            for (auto x = w; x; x &= x-1) {
                int j = order[start+countr_zero(x)];
                if (j < 36) syndrome ^= columns[j];
                else minus |= 1u << (j-36);
            }
            bool blocked = false;
            for (unsigned b = 0; b < 4; ++b) {
                int d = projected[syndrome ^ offsets[b]];
                int k = h - 2*popcount(heads & (minus ^ b));
                long long lower = 1000000LL*(n-h-2*d) + (k < 0 ? 1414214 : 1414213)*k;
                if (lower > 0 && lower*lower > 10LL*n*1000000000000LL) blocked = true;
            }
            if (!blocked) {
                ++passed;
                require(start == 0, "unexpected second-line sign vector");
                for (int v : signs) {
                    int dot = n - 2*popcount((w ^ v) & support);
                    if (dot > 0 && 4*dot*dot > 19*n) { blocked = true; break; }
                }
                require(blocked, "unexpected first-line sign vector");
            }
            if (!w) break;
        }
    }
    require(passed == 65536, "projected population");
    cout << "All 65536 signs passing the dense test are blocked by the first line.\n";
}

// In the binary quotient, erased coordinates allow all shifts in the span
// of their columns. Search for a translate lying entirely in the allowed set.
struct Flat {
    const array<int, 36>& columns;
    const vector<Mask>& good;
    // At most 38-25 = 13 erasures and 20 independent syndrome bits.
    int elements[8192] = {}, basis[20] = {}, start = 0;

    bool exists(Mask pool, int missing, int size) {
        if (!missing) return true;
        for (; popcount(pool) >= missing; ) {
            int j = countr_zero(pool);
            pool &= pool-1;
            int column = columns[j], z = column;
            while (z && basis[bit_width(unsigned(z))-1])
                z ^= basis[bit_width(unsigned(z))-1];
            if (!z) {
                if (exists(pool, missing-1, size)) return true;
                continue;
            }
            int pivot = bit_width(unsigned(z))-1;
            // Keep the least integer in each translate as its start.
            if ((start >> pivot) & 1) continue;
            Mask next = pool;
            int i = 0;
            for (; i < size; ++i) {
                int x = elements[size+i] = elements[i] ^ column;
                next &= good[x];
                if (popcount(next) < missing-1) break;
            }
            if (i == size) {
                basis[pivot] = z;
                if (exists(next, missing-1, 2*size)) return true;
                basis[pivot] = 0;
            }
        }
        return false;
    }
};

int main() {
    cin.exceptions(ios::badbit | ios::failbit);
    // At weight one a root gives product 2. At weights 2..7 it gives 4.
    for (int n = 1; n <= 7; ++n) require((n == 1 ? 4 : 16) > 2*n, "root");
    Sparse sparse;
    sparse.verify();
    array<int, 38> order;
    array<int, 1024> signs;
    read(order);
    read(signs);
    for (unsigned active = 0; active < 4; ++active) {
        int r;
        array<int, 36> columns;
        array<int, 4> offsets;
        cin >> r;
        require(r == 18 + popcount(active), "quotient dimension");
        read(columns);
        read(offsets);
        const int count = 1 << r;
        vector<int> dist(count, 100);
        dist[0] = 0;
        for (int x : columns) {
            require(0 <= x && x < count, "column range");
            for (int i = 0; i < count; ++i) dist[i] = min(dist[i], 1+dist[i ^ x]);
        }
        for (int x : offsets) require(0 <= x && x < count, "offset range");
        // All head signs fixed means no extra offsets folded into dist.
        if (active == 3) lines(columns, offsets, dist, order, signs);
        for (int n = 25; n <= 36 + popcount(active); ++n) {
            array<int, 4> need;
            read(need);
            int missing = 36 + popcount(active) - n;
            vector<char> ok(count, 1);
            // Bit j in good[i] means both i and i+column[j] satisfy all
            // distance requirements. The recursion intersects these masks.
            vector<Mask> good(count);
            for (int i = 0; i < count; ++i)
                for (int j = 0; j < 4; ++j)
                    if (dist[i ^ offsets[j]] < need[j]) ok[i] = 0;
            for (int i = 0; i < count; ++i) if (ok[i])
                for (int j = 0; j < 36; ++j)
                    if (ok[i ^ columns[j]]) good[i] |= 1ULL << j;
            long long hits = 0;
            #pragma omp parallel reduction(+:hits)
            {
                Flat f{columns, good};
                #pragma omp for schedule(dynamic, 64)
                for (int i = 0; i < count; ++i) {
                    if (!ok[i] || popcount(good[i]) < missing) continue;
                    f.elements[0] = f.start = i;
                    hits += f.exists(good[i], missing, 1);
                }
            }
            require(hits == 0, "unexpected high-weight sign vector");
        }
    }
    cout << "Weights 25..38 excluded by dense rows.\n"
         << "PASS 38D  no compatible nonzero vector with entries in {-1,0,1}.\n";
}
