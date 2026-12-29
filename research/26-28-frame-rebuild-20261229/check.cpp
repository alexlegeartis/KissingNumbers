// Check every unordered pair of fixed rows. Input is a stream of signed bytes.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct Point { int16_t v[32]{}; };
int main(int argc, char **argv) {
    if (argc != 4) return 1;
    const int n = std::atoi(argv[1]), d = std::atoi(argv[2]);
    if (n <= 0 || d < 26 || d > 28) return 2;
    std::vector<Point> x(n);
    for (auto &row : x) {
        int8_t a[32]{};
        if (std::fread(a, 1, d, stdin) != (size_t)d) return 3;
        int s = 0;
        for (int k = 0; k < d; ++k) {
            row.v[k] = a[k];
            s += a[k] * a[k];
        }
        if (s != 128) return 4;
    }
    if (std::getchar() != EOF) return 5;
    std::vector<int32_t> degree(n);
    int high = -128;
    int64_t total = 0, antipodes = 0;
    #pragma omp parallel reduction(max:high) reduction(+:total,antipodes)
    {
        std::vector<int32_t> hits(n);
        #pragma omp for schedule(dynamic,32)
        for (int i = 0; i < n; ++i) {
            int m = -128, a = 0, b = 0;
            for (int j = 0; j < i; ++j) {
                int s = 0;
                for (int k = 0; k < 32; ++k) s += x[i].v[k] * x[j].v[k];
                if (s > m) m = s;
                a += s == 64;
                b += s == -128;
                hits[j] += s == 64;
            }
            hits[i] += a;
            total += a;
            antipodes += b;
            if (m > high) high = m;
        }
        #pragma omp critical
        for (int i = 0; i < n; ++i) degree[i] += hits[i];
    }
    std::printf("%d %d %lld %d %lld %lld\n", d, n, 1LL*n*(n-1)/2, high,
                (long long)total, (long long)antipodes);
    FILE *f = std::fopen(argv[3], "wb");
    if (!f || std::fwrite(degree.data(), sizeof(int32_t), n, f) != (size_t)n) return 6;
    if (std::fclose(f)) return 7;
    return high > 64;
}
