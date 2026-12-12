// Enumerate eight-subsets and exclude small improving exchanges.
#include <algorithm>
#include <utility>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

namespace {
constexpr int exceptional = 1824;
constexpr int unrestricted = 14;
struct Point {
    uint32_t mask, minus;
};
bool conflict(Point p, Point q) {
    auto common = p.mask & q.mask;
    return __builtin_popcount(common) - 2*__builtin_popcount(common & (p.minus ^ q.minus)) > 4;
}

struct Support {
    uint32_t mask;
    std::vector<int> banks;
};

std::vector<Support> allowed(const std::vector<uint32_t> &fixed) {
    std::vector<Support> supports;
    // Number of even words conflicting with any given signs on a
    // different support, indexed by overlap. At overlap 8 only odd
    // insertions are new, each with eight conflicting neighbours.
    constexpr int price[] = {0, 0, 0, 0, 0, 4, 2, 8, 8};
    for (uint64_t w = 255; w < (uint64_t(1) << 32);) {
        uint32_t mask = w;
        int cost = 0;
        for (auto bank : fixed) {
            cost += price[__builtin_popcount(mask & bank)];
            if (cost > unrestricted) break;
        }
        if (cost <= unrestricted) {
            Support support{mask, {}};
            for (int j = 0; j < int(fixed.size()); ++j)
                if (price[__builtin_popcount(mask & fixed[j])]) support.banks.push_back(j);
            supports.push_back(std::move(support));
        }
        // Gosper's iteration over every weight-eight word.
        uint64_t bit = w & -w, next = w + bit;
        w = next + (((next ^ w) / bit) >> 2);
    }
    return supports;
}

struct Candidate {
    Point point;
    std::vector<int> blockers;
};
struct Problem {
    int budget, tested = 0;
    std::vector<Candidate> pool;
    std::vector<std::vector<int>> incident;

    Problem(const std::vector<Support> &supports, const std::vector<Point> &old, bool fixed)
        : budget(fixed ? 24 : unrestricted), incident(old.size()) {
        for (const auto &support : supports) {
            if (fixed && !support.banks.empty()) continue;
            ++tested;
            uint32_t mask = support.mask;
            std::vector<int> relevant;
            for (int j = 0; j < exceptional; ++j)
                if (__builtin_popcount(mask & old[j].mask) >= 5) relevant.push_back(j);
            for (int bank : support.banks)
                for (int j = 0; j < 128; ++j) relevant.push_back(exceptional + 128*bank + j);
            uint32_t minus = mask;
            for (;;) {
                Candidate v{{mask, minus}, {}};
                bool existing = false;
                for (int j : relevant) {
                    if (mask == old[j].mask && minus == old[j].minus) {
                        existing = true;
                        break;
                    }
                    if (conflict(v.point, old[j])) v.blockers.push_back(j);
                    if (int(v.blockers.size()) > budget) break;
                }
                if (!existing && int(v.blockers.size()) <= budget) pool.push_back(std::move(v));
                if (!minus) break;
                minus = (minus - 1) & mask;
            }
        }
        // Begin every exchange with its most expensive insertion.
        std::sort(pool.begin(), pool.end(), [](const Candidate &a, const Candidate &b) {
            if (a.blockers.size() != b.blockers.size()) return a.blockers.size() > b.blockers.size();
            if (a.point.mask != b.point.mask) return a.point.mask < b.point.mask;
            return a.point.minus < b.point.minus;
        });
        for (int i = 0; i < int(pool.size()); ++i)
            for (int j : pool[i].blockers) incident[j].push_back(i);
    }
};

struct Search {
    const Problem &problem;
    std::vector<int> chosen, deleted;
    std::vector<char> excluded;
    std::vector<int> degree;
    uint64_t calls = 0;

    explicit Search(const Problem &p) : problem(p), excluded(p.pool.size()), degree(p.incident.size()) {}
    void add(int i) {
        chosen.push_back(i);
        for (int j : problem.pool[i].blockers)
            if (degree[j]++ == 0) deleted.push_back(j);
    }
    void undo(int i, int before) {
        chosen.pop_back();
        for (int j : problem.pool[i].blockers) --degree[j];
        deleted.resize(before);
    }
    std::vector<int> possible(int j) const {
        std::vector<int> out;
        for (int i : problem.incident[j]) {
            if (i <= chosen.front() || excluded[i]) continue;
            const auto &v = problem.pool[i];
            int price = int(deleted.size());
            for (int u : v.blockers) price += !degree[u];
            if (price > problem.budget) continue;
            if (std::none_of(chosen.begin(), chosen.end(), [&](int l) {
                    return conflict(v.point, problem.pool[l].point);
                })) out.push_back(i);
        }
        return out;
    }
    bool improves() {
        ++calls;
        if (chosen.size() > deleted.size()) return true;
        std::vector<int> branches;
        bool forced = false;
        // A deletion incident to just one insertion cannot occur in a
        // minimal gain. Require another neighbour of one such deletion.
        for (int j : deleted) if (degree[j] == 1) {
            auto options = possible(j);
            if (options.empty()) return false;
            if (!forced || options.size() < branches.size()) {
                branches = std::move(options);
                forced = true;
            }
        }
        if (!forced) {
            // A minimal gain has connected incidence graph.
            for (int j : deleted) {
                auto options = possible(j);
                branches.insert(branches.end(), options.begin(), options.end());
            }
            std::sort(branches.begin(), branches.end());
            branches.erase(std::unique(branches.begin(), branches.end()), branches.end());
        }
        const int before = int(deleted.size());
        for (int i : branches) {
            excluded[i] = 1;  // partition completions by their first chosen branch
            add(i);
            if (improves()) return true;
            undo(i, before);
        }
        for (int i : branches) excluded[i] = 0;
        return false;
    }
};
}  // namespace

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    std::vector<uint32_t> fixed(1704);
    for (auto &mask : fixed) if (!(input >> mask)) return 2;
    auto supports = allowed(fixed);
    for (int run = 0; run < 2; ++run) {
        std::vector<Point> old(exceptional);
        for (auto &p : old) if (!(input >> p.mask >> p.minus)) return 2;
        for (auto mask : fixed) {
            for (uint32_t v = mask;; v = (v-1) & mask) {
                if (!__builtin_parity(v)) old.push_back({mask, v});
                if (!v) break;
            }
        }
        if (old.size() != exceptional + fixed.size()*128) return 2;
        for (bool frozen : {true, false}) {
            Problem problem(supports, old, frozen);
            uint64_t calls = 0;
            int gains = 0;
            #pragma omp parallel reduction(+:calls,gains)
            {
                Search s(problem);
                #pragma omp for schedule(dynamic)
                for (int i = 0; i < int(problem.pool.size()); ++i) {
                    if (gains) continue;
                    s.add(i);
                    if (s.improves()) {
                        ++gains;
                    } else {
                        s.undo(i, 0);
                    }
                }
                calls += s.calls;
            }
            if (gains) return 1;
            std::cout << problem.tested << " " << problem.budget << " " << problem.pool.size()
                      << " " << calls << std::endl;
        }
    }
}
