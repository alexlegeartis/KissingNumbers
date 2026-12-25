// 40D continuation. Plane, orientation, orbit and seed data from
// ../dim40-signed-octad-limits-20261225/verify.cpp.
namespace Paired {
using Bits = unsigned;
using Perm = array<int, 8>;
const array<Bits,14> planes = {0x17,0x2e,0x39,0x4b,0x5c,0x65,0x72,
                              0x8d,0x9a,0xa3,0xb4,0xc6,0xd1,0xe8};
Bits expand(Bits x, Bits mask) {
    Bits out=0;
    while (mask) {
        if (x&1) out |= mask & -mask;
        mask &= mask-1;
        x >>= 1;
    }
    return out;
}
// Low nibble A, high nibble B. Swap labels 0 and 1 on reversed planes.
const array<Bits,6> pairs4={3,5,6,9,10,12};
const array<Bits,12> outer={0x53,0xa3,0x65,0x95,0x36,0xc6,
                             0x39,0xc9,0x6a,0x9a,0x5c,0xac};
Bits middle(int i) { return pairs4[i] | ((15^pairs4[i])<<4); }
bool reversed(int i) { return i!=0 && i!=1 && i!=4 && i!=5; }
Bits transpose01(Bits x) { return (x&~3u) | ((x&1)<<1) | ((x&2)>>1); }
Bits oriented(Bits x,int i) {
    return reversed(i) ? transpose01(x&15) | (transpose01(x>>4)<<4) : x;
}
Bits globalMask(Bits s,int i) {
    return expand(s&15, planes[i]) | (expand(s>>4, planes[i])<<8);
}
const Perm generators[]={{0,5,4,2,3,7,6,1},{1,0,5,6,7,2,3,4}};
vector<Perm> group={{0,1,2,3,4,5,6,7}};
const Mask seeds[]={
    0x0000033903ULL, 0x0000054b05ULL, 0x00000a170aULL, 0x000303003aULL,
    0x000505004eULL, 0x000a0a001dULL, 0x0102046310ULL, 0x0102049c10ULL,
    0x0102084071ULL, 0x010208408eULL, 0x010210042dULL, 0x01021004d2ULL,
    0x0102208066ULL, 0x0102208099ULL, 0x01022d1004ULL, 0x0102406c08ULL,
    0x0102409308ULL, 0x0102d21004ULL, 0x0104207840ULL, 0x0104208740ULL,
    0x00000000ffULL, 0x0000001d1dULL, 0x0000001de2ULL, 0x0000002727ULL,
    0x00000027d8ULL, 0x0000170017ULL, 0x00001700e8ULL, 0x00002e002eULL,
    0x00002e00d1ULL, 0x0003052224ULL, 0x00030a8188ULL, 0x0003124150ULL,
    0x0003146088ULL, 0x0003484803ULL, 0x0003489024ULL, 0x0005062122ULL,
    0x00050c1118ULL, 0x00051228c0ULL, 0x0005210622ULL, 0x0005606005ULL,
    0x0005608218ULL, 0x000a098281ULL, 0x000a24240aULL, 0x000a245081ULL,
};

Mask rotate(Mask x) { return ((x << 8) & (bit(40)-1)) | (x >> 32); }

Mask lift(Bits x) {
    return Mask(x & 255) * 0x1000001ULL + Mask(x & 65280) * 257;
}

set<Mask> control() {
    for (size_t i = 0; i < group.size(); ++i) for (auto g : generators) {
        Perm t;
        for (int j = 0; j < 8; ++j) t[j] = g[group[i][j]];
        if (find(group.begin(), group.end(), t) == group.end()) group.push_back(t);
    }
    require(group.size() == 24, "40D symmetry group");
    set<Mask> all;
    for (Mask seed : seeds) for (auto p : group) {
        Mask x = 0;
        for (int j = 0; j < 40; ++j)
            if (seed & bit(j)) x |= bit(8*(j/8) + p[j%8]);
        for (int i = 0; i < 5; ++i) {
            all.insert(x);
            x = rotate(x);
        }
    }
    require(all.size() == 3965, "40D control");
    return all;
}

// A label pair indexes four boundary triples. Compute a local upper bound
// for each possible subset of the six pairs in a plane.
int pair_id[14][6], score[64], amount[14], load[28];
int maximum = 0, cases = 0;

void local_bound() {
    Bits incident[12] = {}, boundary[12] = {};
    for (int j = 0; j < 12; ++j) {
        for (int k = 0; k < 6; ++k) {
            if (weight(outer[j] & middle(k)) == 3) incident[j] |= 1u << k;
            if (weight(outer[j] & (17 * pairs4[k])) == 3) boundary[j] |= 1u << k;
        }
        require(weight(incident[j]) == 2 && weight(boundary[j]) == 2,
                "outer placement incidence");
    }
    fill_n(score, 64, -1000);
    for (int e = 1; e < 4096; ++e) {
        Bits v = 0;
        for (int j = 0; j < 12; ++j) if (e & (1 << j)) v |= incident[j];
        int gain = weight(e) - weight(v);
        if (gain <= 0) continue;
        for (int s = 0; s < 64; ++s) {
            int cost = 0;
            for (int j = 0; j < 12; ++j) if (e & (1 << j))
                cost += weight(boundary[j] & s);
            score[s] = max(score[s], 8*gain - 3*cost);
        }
    }
    for (int s = 0; s < 64; ++s)
        require(score[s] == (s == 63 ? -22 : 48 - 12 * weight(s)), "local prices");
}

void prices(int i) {
    if (i < 14) {
        for (amount[i] = 0; amount[i] < 3; ++amount[i]) {
            prices(i + 1);
            for (int p : pair_id[i]) ++load[p];
        }
        for (int p : pair_id[i]) load[p] -= 3;
        return;
    }
    ++cases;
    int value = 0;
    for (int n : load) if (n > 2) value += 24;
    for (int j = 0; j < 14; ++j) if (amount[j]) {
        int s = 0;
        for (int k = 0; k < 6; ++k)
            if (load[pair_id[j][k]] > 2) s |= 1 << k;
        value += amount[j] * score[s];
    }
    maximum = max(maximum, value);
}

using Boundary = map<Mask, Masks>;

set<Mask> placements(Boundary &triples) {
    map<Bits, int> labels;
    map<Bits, vector<pair<int, Bits>>> uses;
    set<Mask> result;
    for (int i = 0; i < 14; ++i) {
        for (int j = 0; j < 6; ++j) {
            Bits p = globalMask(oriented(pairs4[j], i), i);
            pair_id[i][j] = labels.emplace(p, int(labels.size())).first->second;
        }
        for (int j = 0; j < 18; ++j) {
            Bits m = globalMask(oriented(j < 6 ? middle(j) : outer[j-6], i), i);
            for (Bits t = m; t; t &= t-1) uses[m ^ (t & -t)].emplace_back(i, m);
            Mask x = lift(m);
            for (int r = 0; r < 5; ++r) {
                require(result.insert(x).second, "duplicate placement");
                x = rotate(x);
            }
        }
    }
    require(labels.size() == 28 && uses.size() == 448, "40D triple census");
    for (auto &[t, rows] : uses) {
        Bits p = (t & 255) | (t >> 8);
        set<int> seen;
        for (auto [i, m] : rows) {
            require(contains(planes[i], p), "triple outside plane");
            seen.insert(i);
            if (weight(p) == 2) {
                Mask key = lift(t), x = lift(m);
                for (int r = 0; r < 5; ++r) {
                    triples[key].push_back(x);
                    x = rotate(x);
                    key = rotate(key);
                }
            }
        }
        if (weight(p) == 2) require(rows.size() == 3 && seen.size() == 3, "boundary");
        else require(rows.size() == 2 && seen.size() == 1, "internal");
    }
    require(triples.size() == 560 && result.size() == 1260, "rotation census");
    return result;
}

bool compatible(Star a, Star b) {
    if (!(a.second & b.second)) return true;
    if (a.first == b.first) return false;
    return !(a.second & bit(b.first)) || !(b.second & bit(a.first));
}

// Charge six units per reciprocal pair, three from each end, to unused
// boundary triples. At most six units can arrive at any one triple.
void star_bound(const Octads &o, const Boundary &triples) {
    auto stars = possible_stars(o);
    auto pairs = reciprocal(stars);
    require(stars.size() == 1440 && pairs.size() == 1120, "40D star census");
    map<Star, int> degree;
    for (auto [a, b] : pairs) {
        ++degree[a];
        ++degree[b];
    }
    map<Mask, vector<pair<Star, int>>> charges;
    for (auto [a, count] : degree) {
        Mask support = a.second | bit(a.first);
        int assigned = 0;
        for (auto &[t, rows] : triples) {
            if (!(t & bit(a.first)) || weight(t & a.second) != 3) continue;
            Mask labels = 0;
            for (Mask j = t & support; j; j &= j-1)
                labels |= bit(__builtin_ctzll(j) % 8);
            if (weight(labels) != 2) continue;
            for (auto m : rows) require(blocks(a, m), "star fails to empty triple");
            int units = count == 4 ? 3 : 1;
            charges[t].emplace_back(a, units);
            assigned += units;
        }
        require(assigned >= 3 * count, "insufficient star charges");
    }
    require(charges.size() == 560, "charge census");
    for (auto &[t, list] : charges) {
        require(list.size() == 8, "charge list length");
        for (int s = 0; s < 256; ++s) {
            bool ok = true;
            int cost = 0;
            for (int j = 0; j < 8; ++j) if (s & (1 << j)) {
                cost += list[j].second;
                for (int k = 0; k < j; ++k) if (s & (1 << k))
                    ok &= compatible(list[j].first, list[k].first);
            }
            require(!ok || cost <= 6, "overdrawn boundary triple");
        }
    }
}

void verify() {
    Boundary triples;
    auto rest = placements(triples);
    auto full = control();
    for (Mask m : rest) full.erase(m);
    stringstream input;
    input << "40 " << full.size() << " 0\n";
    for (Mask m : full) input << m << '\n';
    Octads o(input, 40, 3785, 0);
    require(set<Mask>(o.free.begin(), o.free.end()) == rest, "unclassified 40D support");
    local_bound();
    prices(0);
    require(cases == 4782969 && maximum == 384, "plane bound");
    cout << "  plane count vectors " << cases << "  maximum " << maximum << "/8" << endl;
    star_bound(o, triples);
    int octads = 3785 * 128 + 5 * (168 + maximum / 8) * 64;
    int sparse = octads + 4 * (780 + 80);
    require(octads == 553600 && sparse + 655360 == 1212400, "40D cap");
    cout << "  sparse cap without three occupied placements on any boundary triple "
         << sparse << "  with 655360 dense points " << sparse + 655360 << endl;
}
} // namespace Paired
