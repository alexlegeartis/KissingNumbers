// Count in units of 64. Every ordinary support can contribute a first unit
// and, only when isolated, a second. Split supports can contribute one.
namespace Split {
constexpr int N = 160;
using Set = bitset<N>;
Set adjacent[N], triple[N][N];
Mask mask[N];
bool second[N];
int chosen[N], target, n;
vector<Masks> tight;

void enumerate(Set candidates, int depth) {
    if (depth == target) {
        require(candidates.none(), "too many signed supports");
        Masks v;
        for (int i = 0; i < depth; ++i) v.push_back(mask[chosen[i]]);
        tight.push_back(v);
        return;
    }
    int order[N], colour[N], size = 0, c = 0;
    auto left = candidates;
    while (left.any()) {
        ++c;
        auto available = left;
        while (available.any()) {
            int u = available._Find_first();
            left.reset(u);
            available.reset(u);
            available &= ~adjacent[u];
            order[size] = u;
            colour[size++] = c;
        }
    }
    for (int j = size - 1; j >= 0; --j) {
        if (depth + colour[j] < target) return;
        int u = order[j];
        auto next = candidates & adjacent[u];
        for (int i = 0; i < depth; ++i) next &= triple[u][chosen[i]];
        chosen[depth] = u;
        enumerate(next, depth+1);
        candidates.reset(u);
    }
}

void units(const Octads &o, int cap) {
    target = cap;
    n = 0;
    tight.clear();
    require(o.free.size() <= N/2, "slot capacity");
    for (Mask m : o.free) for (bool extra : {false, true}) {
        if (extra && o.split(m)) continue;
        mask[n] = m;
        second[n++] = extra;
    }
    Set start;
    for (int i = 0; i < n; ++i) {
        start.set(i);
        adjacent[i].reset();
        for (int j = 0; j < n; ++j) if (i != j) {
            Mask a = mask[i], b = mask[j];
            int p = weight(a & b);
            if (a != b && p >= 5) {
                if (p > 6 || second[i] || second[j]) continue;
                if (o.split(a) && o.split(b)) continue;
                // The split relation survives even flips when both split
                // axes are the entire two-coordinate residual fibre.
                if ((o.split(a) || o.split(b)) && !contains(a & b, split_axes)
                    && !(p == 6 && !(a & b & split_axes))) continue;
            }
            adjacent[i].set(j);
            triple[i][j].reset();
            for (int k = 0; k < n; ++k) {
                Mask c = mask[k];
                if (p >= 5 && a != b && b != c && a != c &&
                    weight(a & c) >= 5 && weight(b & c) >= 5 &&
                    ((a & ~(b|c)) || (b & ~(a|c)) || (c & ~(a|b)))) continue;
                triple[i][j].set(k);
            }
        }
    }
    enumerate(start, 0);
    cout << "  residual units " << target << "  selections at cap " << tight.size() << endl;
}

bool star_allowed(const Octads &o, Star s, const Masks &v) {
    Mask centre = bit(s.first);
    for (Mask m : v) if (m & centre) {
        if (blocks(s, m)) return false;
        if (!contains(m, s.second)) continue;
        if (o.split(m)) return false;
        // If all four leaves occur, the parity of the leaves is fixed
        // up to a possible dependence on the centre sign.
        bool feasible = false;
        for (Mask t : {s.second, s.second | centre}) {
            bool invariant = true;
            for (Mask u : v) if (m != u && weight(m & u) >= 5) {
                Mask r = m & ~u;
                if ((r & t) && !contains(t,r)) invariant = false;
            }
            feasible |= invariant;
        }
        if (!feasible) return false;
    }
    return true;
}

void verify(const Octads &o) {
    auto stars = possible_stars(o);
    auto pairs = reciprocal(stars);
    if (o.d == 33) {
        units(o, 24);
        require(tight.size() == 192, "33D selections");
        set<pair<int,int>> edges;
        for (auto [a,b] : pairs) edges.emplace(a.first,b.first);
        require(edges.size() == 27, "33D unrestricted star credits");
        set<vector<Star>> lists;
        for (const auto &v : tight) {
            vector<Star> kept;
            for (Star s : stars) if (star_allowed(o,s,v)) kept.push_back(s);
            lists.insert(kept);
        }
        require(lists.size() == 2, "33D star filters");
        for (const auto &list : lists) star_clique(reciprocal(list),15);
        int base = 139264 + 128 * int(o.anchors.size()) + 4 * 528;
        require(base + 24*64 + 15*4 == 375804 && base + 23*64 + 27*4 < 375804,
                "33D total");
        cout << "  joint cap with 139264 dense points 375804" << endl;
    } else {
        units(o, 13);
        require(tight.size() == 970, "34D selections");
        star_clique(pairs,45);
        require(147456 + 128*o.anchors.size() + 4*561 + 13*64 + 45*4 == 404280,
                "34D total");
        cout << "  joint cap with 147456 dense points 404280" << endl;
    }
}
} // namespace Split
