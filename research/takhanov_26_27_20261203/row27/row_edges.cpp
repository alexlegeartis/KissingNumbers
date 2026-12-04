// Enumerate the standard D3 tail choices on every row contact.
// Input integers use the host's int32 format, written by verify_rows.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using ShellPoint = std::array<int32_t, 24>;
using Guard = std::array<int32_t, 27>;
using Row = std::array<int32_t, 32>;

template<typename T>
std::vector<T> load(const std::string& path) {
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    if (!input) throw std::runtime_error(path);
    const auto length = static_cast<std::streamoff>(input.tellg());
    if (length % sizeof(T)) throw std::runtime_error("incomplete input");
    std::vector<T> data(length / sizeof(T));
    input.seekg(0);
    if (!input.read(reinterpret_cast<char*>(data.data()), length))
        throw std::runtime_error("short input");
    return data;
}

template<typename Point>
int body_dot(const ShellPoint& shell, const Point& other) {
    return std::inner_product(shell.begin(), shell.end(), other.begin(), 0);
}

int main(int argc, char** argv) {
    if (argc != 5) return 1;
    const auto shell = load<ShellPoint>(argv[1]);
    const auto groups = load<Row>(argv[2]);
    const auto guards = load<Guard>(argv[3]);
    std::ofstream output(argv[4]);
    if (!output) return 1;
    const std::array<int, 8> octad = {0, 2, 4, 5, 6, 10, 11, 23};
    std::vector<std::array<int, 3>> tails;
    for (int a = 0; a < 3; ++a) for (int b = a + 1; b < 3; ++b)
        for (int s : {-4, 4}) for (int t : {-4, 4}) {
            std::array<int, 3> tail{};
            tail[a] = s;
            tail[b] = t;
            tails.push_back(tail);
        }
    // A bit is set if twice the tail inner product is at most the table index minus 128.
    const int count = static_cast<int>(guards.size());
    std::vector<std::array<uint16_t, 257>> allowed(count);
    for (int g = 0; g < count; ++g)
        for (int k = 0; k < 12; ++k) {
            const int product = std::inner_product(tails[k].begin(), tails[k].end(), guards[g].begin()+24, 0);
            for (int i = std::max(0, 128+2*product); i <= 256; ++i)
                allowed[g][i] |= 1u << k;
        }
    std::vector<int> order(count), priority(count);
    std::iota(order.begin(), order.end(), 0);
    std::vector<std::vector<int16_t>> dots(32, std::vector<int16_t>(count));
    int examined = 0, eligible = 0;
    for (const auto& group : groups) {
        for (int g = 0; g < count; ++g) {
            priority[g] = 0;
            for (int k : octad) priority[g] += shell[group[0]][k] * guards[g][k];
        }
        // Large head products remove choices early. Every surviving choice sees every guard.
        std::sort(order.begin(), order.end(), [&](int a, int b) { return priority[a] > priority[b]; });
        for (int i = 0; i < 32; ++i)
            for (int g = 0; g < count; ++g)
                dots[i][g] = body_dot(shell[group[i]], guards[order[g]]);
        for (int i = 0; i < 32; ++i) for (int j = 0; j < i; ++j) {
            if (body_dot(shell[group[i]], shell[group[j]]) != 64) continue;
            ++examined;
            unsigned mask = (1u << 12) - 1;
            for (int g = 0; g < count && mask; ++g) {
                const int gap = 128 - dots[i][g] - dots[j][g];
                if (gap < -128) mask = 0;
                else if (gap < 128) mask &= allowed[order[g]][gap+128];
            }
            if (mask) {
                output << group[i] << ' ' << group[j] << ' ' << mask << '\n';
                ++eligible;
            }
        }
    }
    if (examined != 1036800 || !output) return 1;
    std::cout << examined << " contacts, " << eligible << " eligible edges\n";
}
