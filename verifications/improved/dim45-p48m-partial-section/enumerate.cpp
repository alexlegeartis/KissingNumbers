// Recover candidates in translated 44-dimensional lattices. The verifier
// checks their exact membership, distinctness and independently proved counts.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <thread>
#include <vector>

constexpr int dim = 44;
using Point = std::array<double, dim>;
using Row = std::array<int16_t, dim>;

struct Shell {
    Point shift;
    double radius;
    int index;
};
struct Task {
    Shell shell;
    Point point;
    double remaining;
    std::vector<Row> rows;
};

Point diagonal, inverse_root;
std::array<Point, dim> upper;
std::vector<Task> tasks;

// Enumerate an upper-triangular ellipsoid from the last coordinate down.
// Split the first four levels so that large shells use all available workers.
template<int k>
void enumerate(Task &job, double remaining) {
    double offset = 0;
    for (int j = k + 1; j < dim; ++j)
        offset += upper[k][j] * job.point[j];
    double center = -offset - job.shell.shift[k];
    double width = std::sqrt(remaining) * inverse_root[k];
    int end = std::floor(center + width);
    for (int a = std::ceil(center - width); a <= end; ++a) {
        job.point[k] = a + job.shell.shift[k];
        double next = std::max(0., remaining - diagonal[k] * (a-center) * (a-center));
        if constexpr (k == dim - 4) {
            tasks.push_back({job.shell, job.point, next, {}});
        } else if constexpr (k > 0) {
            enumerate<k-1>(job, next);
        } else {
            auto &row = job.rows.emplace_back();
            for (int j = 0; j < dim; ++j)
                row[j] = std::lround(324 * job.point[j]);
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    int workers = std::stoi(argv[1]);
    if (workers < 1) return 1;
    for (auto &row : upper)
        for (auto &x : row) std::cin >> x;
    for (int i = 0; i < dim; ++i) {
        std::cin >> diagonal[i];
        inverse_root[i] = 1 / std::sqrt(diagonal[i]);
    }
    Task job{};
    int count = 0;
    while (std::cin >> job.shell.radius) {
        job.shell.index = count++;
        for (auto &x : job.shell.shift) if (!(std::cin >> x)) return 1;
        enumerate<dim-1>(job, job.shell.radius + 1e-7);
    }

    std::sort(tasks.begin(), tasks.end(), [](const Task &a, const Task &b) {
        return a.remaining > b.remaining;
    });
    std::atomic<size_t> cursor{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < workers; ++t) pool.emplace_back([&] {
        for (;;) {
            size_t i = cursor++;
            if (i >= tasks.size()) break;
            enumerate<dim-5>(tasks[i], tasks[i].remaining);
        }
    });
    for (auto &t : pool) t.join();

    for (int i = 0; i < count; ++i) {
        std::ofstream out(std::string(argv[2]) + "/" + std::to_string(i), std::ios::binary);
        for (const auto &task : tasks)
            if (task.shell.index == i && !task.rows.empty())
                out.write(reinterpret_cast<const char *>(task.rows.data()),
                          sizeof(Row) * task.rows.size());
        out.close();
        if (!out) return 1;
    }
}
