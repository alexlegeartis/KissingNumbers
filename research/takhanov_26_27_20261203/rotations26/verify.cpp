#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using Integer = std::int64_t;

template <class T> std::vector<T> load(const char* path) {
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    const auto bytes = input.tellg();
    if (bytes < 0 || bytes % sizeof(T) != 0) throw std::runtime_error(path);
    std::vector<T> out(bytes / sizeof(T));
    input.seekg(0);
    if (!input.read(reinterpret_cast<char*>(out.data()), bytes)) throw std::runtime_error(path);
    return out;
}

struct Direction {
    Integer c, s, q;  // unit vector (c/q, s/q)
};

std::vector<Direction> quarter_grid(int subdivisions) {
    // Interpolate tan(angle/2), preserving exact rational points on the circle.
    const std::array<int, 6> nums{0, 1, 1, 1, 3, 1}, dens{1, 7, 3, 2, 4, 1};
    std::vector<Direction> grid;
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < subdivisions; ++j) {
            Integer a = (subdivisions-j)*nums[i]*dens[i+1] + j*nums[i+1]*dens[i];
            Integer b = subdivisions*dens[i]*dens[i+1];
            Integer c = b*b-a*a, s = 2*a*b, q = b*b+a*a;
            Integer divisor = std::gcd(std::gcd(c, s), q);
            grid.push_back({c/divisor, s/divisor, q/divisor});
        }
    }
    grid.push_back({0, 1, 1});
    return grid;
}

std::vector<Direction> circle_grid(const std::vector<Direction>& quarter) {
    std::vector<Direction> grid;
    for (int turn = 0; turn < 4; ++turn) {
        for (size_t j = 0; j+1 < quarter.size(); ++j) {
            auto p = quarter[j];
            for (int k = 0; k < turn; ++k) p = {-p.s, p.c, p.q};
            grid.push_back(p);
        }
    }
    grid.push_back(grid[0]);
    return grid;
}

struct Guard {
    Integer level, body, tx, ty, radius_up;
};

bool blocks_cell(const Guard& g, Direction l, Direction r, Direction p, Direction q) {
    // Bound the tail dot from below over the azimuth arc [l,r].
    Integer left = l.c*g.tx + l.s*g.ty, right = r.c*g.tx + r.s*g.ty;
    Integer lower, den;
    if (left*r.q <= right*l.q) { lower = left; den = l.q; }
    else { lower = right; den = r.q; }
    if (-l.s*g.tx + l.c*g.ty < 0 && -r.s*g.tx + r.c*g.ty > 0) {
        lower = -g.radius_up;
        den = 1;
    }
    // Test body*cos(theta) + (lower/den)*sin(theta). Discard a guard
    // whose lower bound has an interior minimum on this polar arc.
    Integer body = den*g.body;
    if (-p.s*body + p.c*lower < 0 && -q.s*body + q.c*lower > 0) return false;
    Integer x = p.c*body + p.s*lower - p.q*g.level*den;
    Integer y = q.c*body + q.s*lower - q.q*g.level*den;
    if (x < 0 || y < 0 || (x == 0 && y == 0 && g.level <= 0)) return false;
    return (p.s == 0 || x > 0) && (q.c == 0 || y > 0);
}

bool covered(const std::vector<Guard>& guards, int needed, const std::vector<Direction>& azimuth,
             const std::vector<Direction>& polar, int i, int j) {
    for (const auto& guard : guards) {
        if (blocks_cell(guard, azimuth[i], azimuth[i+1], polar[j], polar[j+1]) && --needed == 0) return true;
    }
    return false;
}

int main() {
    const auto groups = load<std::array<std::int32_t, 3>>("groups");
    const auto octad = load<std::int32_t>("octad"), complement = load<std::int32_t>("complement");
    const auto tail = load<std::array<std::int32_t, 2>>("tail");
    const auto denominator = load<std::int32_t>("denominator");
    const int n = denominator.size();
    if (n != 9132 || groups.size() != 69120 || tail.size() != denominator.size()
        || octad.size() != 2160ULL*n || complement.size() != 4320ULL*n) throw std::runtime_error("input size");
    const auto polar = quarter_grid(1), azimuth = circle_grid(polar);
    const auto fine_polar = quarter_grid(4), fine_azimuth = circle_grid(fine_polar);
    std::vector<Integer> tail_radius(n);
    for (int i = 0; i < n; ++i) {
        Integer ss = Integer(tail[i][0])*tail[i][0] + Integer(tail[i][1])*tail[i][1], r = 0;
        while (r*r < ss) ++r;
        tail_radius[i] = r;
    }
    Integer first = 0, refined = 0, subcells = 0;
    for (auto [head, axis, deleted] : groups) {
        std::vector<Guard> guards;
        for (int i = 0; i < n; ++i) {
            Integer v = 64*denominator[i]-octad[head*n+i], w = complement[axis*n+i];
            Integer tx = tail[i][0], ty = tail[i][1], pos = std::max<Integer>(w, 0);
            if (v <= 0 || pos*pos+tx*tx+ty*ty >= v*v) guards.push_back({v, w, tx, ty, tail_radius[i]});
        }
        int needed = deleted ? 4 : 3;
        for (int i = 0; i < 20; ++i) for (int j = deleted ? 0 : 2; j < 5; ++j) {
            if (covered(guards, needed, azimuth, polar, i, j)) { ++first; continue; }
            ++refined;
            for (int a = 4*i; a < 4*i+4; ++a) for (int b = 4*j; b < 4*j+4; ++b) {
                if (!covered(guards, needed, fine_azimuth, fine_polar, a, b)) throw std::runtime_error("uncovered cell");
                ++subcells;
            }
        }
    }
    if (first != 4300572 || refined != 13028 || subcells != 208448) throw std::runtime_error("replay totals");
    std::cout << first << " coarse cells certified, " << refined << " subdivided into " << subcells
              << " certified cells.\n";
}
