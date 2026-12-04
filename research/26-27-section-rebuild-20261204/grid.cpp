// Enumerate primitive integer rays in an orthonormal kernel chart. All tests
// are integer tests on the ray divided by its Euclidean norm.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

auto constexpr MAX_D = 11;
using Ray = std::array<int, MAX_D>;
struct Row {
    Ray v{};
    int norm = 0;
    std::vector<std::pair<int, int>> nonzero;
};
struct Scan {
    int d, height, cap, doubled;
    unsigned axes;
    std::vector<Row> unconditional, signed_constraints, blockers;
    std::vector<std::pair<Row, std::vector<int>>> signed_groups;

    void group_signed() {
        std::map<Ray, std::vector<int>> groups;
        for (size_t j = 0; j < signed_constraints.size(); ++j) {
            Ray magnitude = signed_constraints[j].v;
            for (int& x: magnitude) x = std::abs(x);
            groups[magnitude].push_back(static_cast<int>(j));
        }
        for (auto& [shape, ids]: groups) {
            Row cap;
            for (int i = 0; i < d; ++i) if (shape[i] != 0)
                cap.nonzero.emplace_back(i, (i == doubled ? 2 : 1)*shape[i]);
            signed_groups.emplace_back(cap, std::move(ids));
        }
    }

    void read_rows(std::istream& f, std::vector<Row>& set, bool weighted) const {
        int n;
        if (!(f >> n) || n < 0) throw std::runtime_error("invalid row count");
        set.resize(n);
        for (auto& row : set) {
            for (int i = 0; i < d; ++i) {
                int x;
                if (!(f >> x) || x < -10000 || x > 10000)
                    throw std::runtime_error("invalid coordinate");
                row.v[i] = x;
                int weight = i == doubled ? 2 : 1;
                row.norm += weight*x*x;
                if (x != 0) row.nonzero.emplace_back(i, weight*x);
            }
            // A paid exterior normal p represents p/4, not a unit vector.
            if (weighted && (!(f >> row.norm) || row.norm <= 0))
                throw std::runtime_error("invalid blocker scale");
        }
    }

    static int inner(const Ray& a, const Row& row) {
        int p = 0;
        for (auto [i, x]: row.nonzero) p += a[i]*x;
        return p;
    }

    void signs(Ray a, int n, std::ostream& out, int64_t& shapes,
               int64_t& feasible, int64_t& emitted) const {
        int gcd = 0;
        for (int i = 0; i < d; ++i) gcd = std::gcd(gcd, a[i]);
        if (gcd != 1) return;
        for (const auto& row: unconditional) {
            int p = inner(a, row);
            if (p*p > 4*n) return;
        }
        ++shapes;
        // If even the aligned dot passes, this absolute-value orbit cannot
        // rule out any sign choice of the current ray.
        std::vector<int> active;
        for (const auto& [row, indices]: signed_groups) {
            int p = inner(a, row);
            if (p*p > 4*n) active.insert(active.end(), indices.begin(), indices.end());
        }
        std::vector<int> possible;
        for (int j = 0; j < static_cast<int>(blockers.size()); ++j) {
            int p = 0;
            for (auto [i, x]: blockers[j].nonzero) p += a[i]*std::abs(x);
            if (4LL*p*p > 1LL*n*blockers[j].norm) possible.push_back(j);
        }
        int indices[MAX_D], k = 0;
        for (int i = 0; i < d; ++i) if (a[i] != 0) indices[k++] = i;
        for (unsigned s = 0; s < (1u << k); ++s) {
            if (s != 0) a[indices[__builtin_ctz(s)]] *= -1;
            bool good = true;
            for (int j: active) {
                int p = inner(a, signed_constraints[j]);
                if (p > 0 && p*p > 4*n) { good = false; break; }
            }
            if (!good) continue;
            ++feasible;
            int count = 0;
            int ids[32];
            for (int j: possible) {
                const auto& row = blockers[j];
                int p = inner(a, row);
                if (p > 0 && 4LL*p*p > 1LL*n*row.norm) {
                    if (count == cap) { ++count; break; }
                    ids[count++] = j;
                }
            }
            if (count > cap) continue;
            ++emitted;
            for (int i = 0; i < d; ++i) out << a[i] << ' ';
            out << count;
            for (int i = 0; i < count; ++i) out << ' ' << ids[i];
            out << '\n';
        }
    }

    void visit(Ray& a, int i, int n, int hi, std::ostream& out,
               int64_t& shapes, int64_t& feasible, int64_t& emitted) const {
        if (n + ((d-i) + (doubled >= i))*height*height < 4*hi*hi) return;
        if (i == d) {
            if (n > 0) signs(a, n, out, shapes, feasible, emitted);
            return;
        }
        for (int x = 0; x <= height; ++x) {
            a[i] = x;
            visit(a, i+1, n+(i == doubled ? 2 : 1)*x*x, (axes>>i)&1 ? std::max(hi, x) : hi,
                  out, shapes, feasible, emitted);
        }
    }
};

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: grid INPUT PATH_PREFIX\n";
        return 2;
    }
    Scan s;
    std::ifstream in(argv[1]);
    if (!(in >> s.d >> s.height >> s.cap >> s.axes >> s.doubled) || s.d < 2 || s.d > MAX_D ||
        s.height < 1 || s.height > 100 || s.cap < 0 || s.cap > 31 ||
        s.doubled < -1 || s.doubled >= s.d || (s.doubled >= 0 && ((s.axes >> s.doubled)&1))) return 2;
    s.read_rows(in, s.unconditional, false);
    s.read_rows(in, s.signed_constraints, false);
    s.read_rows(in, s.blockers, true);
    for (const auto* v: {&s.unconditional, &s.signed_constraints})
        for (const auto& r: *v) if (r.norm > 16)
            throw std::runtime_error("exterior projection norm exceeds 16");
    s.group_signed();
    std::sort(s.unconditional.begin(), s.unconditional.end(),
              [](const auto& a, const auto& b){ return a.norm > b.norm; });
    int64_t shapes = 0, feasible = 0, emitted = 0;
    const int width = s.height + 1;
    int failures = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:shapes,feasible,emitted,failures)
    for (int j = 0; j < width*width; ++j) {
        Ray a{};
        a[0] = j/width;
        a[1] = j%width;
        std::ofstream out(std::string(argv[2]) + std::to_string(j) + ".txt");
        if (!out) { ++failures; continue; }
        s.visit(a, 2, (s.doubled == 0 ? 2 : 1)*a[0]*a[0]
                          + (s.doubled == 1 ? 2 : 1)*a[1]*a[1], std::max(s.axes&1 ? a[0] : 0,
                s.axes&2 ? a[1] : 0), out, shapes, feasible, emitted);
        if (!out) ++failures;
    }
    if (failures != 0) return 3;
    std::cout << "primitive magnitude profiles: " << shapes
              << "; feasible signed rays before blocker cap: " << feasible
              << "; emitted: " << emitted << '\n';
}
