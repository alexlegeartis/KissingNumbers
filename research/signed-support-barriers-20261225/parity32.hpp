// The Fourier tests are necessary for arbitrary sign sets with >=64 points.
namespace Parity {
const Mask common = 0x88888888ULL;

struct Family {
    Masks supports;
    vector<Masks> tests;

    explicit Family(const Masks &v) : supports(v) {
        for (Mask a : v) {
            Masks valid;
            // Only characters supported on the common eight axes can
            // witness the interaction of two different groups.
            for (Mask t = a & common; t; t = (t-1) & a & common) {
                bool ok = true;
                for (Mask b : v) if (b != a) {
                    Mask r = a & ~b;
                    if ((t & r) && !contains(t, r)) ok = false;
                    for (Mask c : v) if (c != a && c != b && contains(b & c, t)) ok = false;
                }
                if (ok) valid.push_back(t);
            }
            tests.push_back(valid);
        }
    }
};

vector<Family> families[8];

void enumerate(int i, const Masks &v, size_t first, Masks &s, size_t cap) {
    require(s.size() <= cap, "32D group cap exceeded");
    if (s.size() == cap) families[i].emplace_back(s);
    for (size_t j = first; j < v.size(); ++j) {
        Mask a = v[j];
        bool ok = true;
        for (Mask b : s) {
            if (weight(a & b) > 6) ok = false;
            for (Mask c : s) if (c != b) {
                if ((a & ~(b|c)) || (b & ~(a|c)) || (c & ~(a|b))) ok = false;
            }
        }
        if (ok) {
            s.push_back(a);
            enumerate(i, v, j+1, s, cap);
            s.pop_back();
        }
    }
}

bool supports_match(const Family &x, const Family &y) {
    int degree[4] = {};
    for (size_t i = 0; i < x.supports.size(); ++i) {
        int count = 0;
        for (size_t j = 0; j < y.supports.size(); ++j) {
            int h = weight(x.supports[i] & y.supports[j]);
            if (h < 5) continue;
            // A second neighbour in the other group makes a triangle
            // with private axes at the sole vertex in the first group.
            if (h > 6 || ++count > 1 || ++degree[j] > 1) return false;
            bool witness = false;
            for (Mask a : x.tests[i]) for (Mask b : y.tests[j])
                if (a == b) witness = true;
            if (!witness) return false;
        }
    }
    return true;
}

using Set = bitset<384>;
using State = array<Set, 8>;
vector<State> compatible[8];

void exclude(const State &state, Mask todo) {
    require(todo != 0, "32D simultaneous group maxima survived");
    int i = __builtin_ctzll(todo);
    for (int j = i+1; j < 8; ++j)
        if ((todo & bit(j)) && state[j].count() < state[i].count()) i = j;
    Set options = state[i];
    while (options.any()) {
        int v = options._Find_first();
        options.reset(v);
        State next = state;
        for (int j = 0; j < 8; ++j) if (i != j) next[j] &= compatible[i][v][j];
        exclude(next, todo ^ bit(i));
    }
}

void verify(const Octads &o) {
    require(o.free.size() == 169 && possible_stars(o).empty(), "32D census");
    Masks group[8];
    int centre = 0;
    for (Mask m : o.free) {
        if (m == common) { ++centre; continue; }
        Mask outside = m & ~common;
        int i = __builtin_ctzll(outside) / 4;
        require(contains(Mask(7) << (4*i), outside) && !(m & bit(4*i+3))
                && weight(m & common) >= 5, "32D grouping");
        group[i].push_back(m);
    }
    require(centre == 1, "missing central support");
    const int caps[] = {4,4,4,3,4,3,3,3};
    State start;
    cout << "  group maxima attained in";
    for (int i = 0; i < 8; ++i) {
        for (Mask a : group[i]) for (Mask b : group[i])
            require(weight(a & b) >= 5, "32D noninteracting group");
        Masks empty;
        enumerate(i, group[i], 0, empty, caps[i]);
        size_t n = families[i].size();
        require(n && n <= 384, "32D family count");
        cout << ' ' << n;
        compatible[i].resize(n);
        for (size_t v = 0; v < n; ++v) start[i].set(v);
    }
    cout << " ways" << endl;
    for (int i = 0; i < 8; ++i) for (int j = 0; j < i; ++j)
        for (size_t a = 0; a < families[i].size(); ++a)
            for (size_t b = 0; b < families[j].size(); ++b)
                if (supports_match(families[i][a], families[j][b])) {
                    compatible[i][a][j].set(b);
                    compatible[j][b][i].set(a);
                }
    exclude(start, 255);
    int total = 131072 + 1705 * 128 + 27 * 64 + 4 * 496;
    require(total == 353024, "32D cap");
    cout << "  residual cap at occupancy >=64: 1728  total " << total << endl;
}
} // namespace Parity
