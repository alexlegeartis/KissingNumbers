// Enumerate connected unions of blocker classes of cardinality at most budget.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <unordered_set>
#include <vector>

constexpr int max_budget = 12;
constexpr int incumbents = 476;
using Key = std::array<std::uint16_t, max_budget>;

struct KeyHash {
    std::size_t operator()(const Key &key) const noexcept {
        std::size_t result = 1469598103934665603ULL;
        for (auto v : key) {
            result ^= v;
            result *= 1099511628211ULL;
        }
        return result;
    }
};

int triple_key(int a, int b, int c) {
    return a + 512 * (b + 512 * c);
}

bool extend(const Key &s, int n, const Key &edge, int m, int budget, Key &out) {
    int i = 0, j = 0, k = 0;
    while (i < n || j < m) {
        if (k == budget) return false;
        const int a = i < n ? s[i] : incumbents + 1;
        const int b = j < m ? edge[j] : incumbents + 1;
        out[k++] = std::min(a, b);
        if (a <= b) ++i;
        if (b <= a) ++j;
    }
    return k > n;
}

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    const int budget = std::stoi(argv[2]);
    if (budget < 3 || budget > max_budget) return 1;
    std::ifstream input(argv[1]);
    std::vector<Key> edges;
    std::vector<int> sizes;
    std::array<std::vector<int>, incumbents + 1> by_vertex;
    std::unordered_map<int, std::vector<int>> by_triple;
    std::array<std::unordered_map<int, std::vector<int>>, 3> pair_index;
    std::array<std::vector<int>, 3> short_edges;
    int m;
    while (input >> m) {
        if (m < 3 || m > budget) return 1;
        Key edge{};
        int id = edges.size();
        for (int i = 0; i < m; ++i) {
            input >> edge[i];
            if (edge[i] < 1 || edge[i] > incumbents || (i && edge[i] <= edge[i-1])) return 1;
            by_vertex[edge[i]].push_back(id);
        }
        by_triple[triple_key(edge[0], edge[1], edge[2])].push_back(id);
        for (int room = 1; room <= 2; ++room) {
            if (m < room + 2) { short_edges[room].push_back(id); continue; }
            for (int a = 0; a < room + 2; ++a) {
                for (int b = a + 1; b < room + 2; ++b) {
                    pair_index[room][edge[a] + 512 * edge[b]].push_back(id);
                }
            }
        }
        edges.push_back(edge);
        sizes.push_back(m);
    }
    std::unordered_set<Key, KeyHash> seen(edges.begin(), edges.end());
    std::vector<Key> stack(edges);
    std::vector<std::uint64_t> last_seen(edges.size());
    std::uint64_t steps = 0;
    int best = -budget;
    while (!stack.empty()) {
        const auto s = stack.back();
        stack.pop_back();
        ++steps;
        const int n = std::find(s.begin(), s.end(), 0) - s.begin();
        int admitted = 0;
        // Each candidate class has at least three blockers. Its three smallest
        // blockers select one triple. Then check membership of the remainder.
        for (int a = 0; a < n; ++a) {
            for (int b = a + 1; b < n; ++b) {
                for (int c = b + 1; c < n; ++c) {
                    auto match = by_triple.find(triple_key(s[a], s[b], s[c]));
                    if (match == by_triple.end()) continue;
                    for (int id : match->second) {
                        if (std::includes(s.begin(), s.begin() + n,
                                          edges[id].begin() + 3, edges[id].begin() + sizes[id])) {
                            ++admitted;
                        }
                    }
                }
            }
        }
        best = std::max(best, admitted - n);
        if (n == budget) continue;
        const auto try_edge = [&](int id) {
            if (last_seen[id] == steps) return;
            last_seen[id] = steps;
            Key next{};
            if (extend(s, n, edges[id], sizes[id], budget, next) && seen.insert(next).second) {
                stack.push_back(next);
            }
        };
        int room = budget - n;
        if (room <= 2) {
            // Of an admissible edge's first room+2 vertices at least two must be in s.
            for (int a = 0; a < n; ++a) for (int b = a + 1; b < n; ++b) {
                auto match = pair_index[room].find(s[a] + 512 * s[b]);
                if (match != pair_index[room].end()) for (int id : match->second) try_edge(id);
            }
            for (int id : short_edges[room]) {
                if (std::any_of(edges[id].begin(), edges[id].begin() + sizes[id],
                                [&](int v) { return std::binary_search(s.begin(), s.begin() + n, v); })) {
                    try_edge(id);
                }
            }
        } else {
            for (int i = 0; i < n; ++i) for (int id : by_vertex[s[i]]) try_edge(id);
        }
    }
    std::cout << steps << ' ' << best << '\n';
}
