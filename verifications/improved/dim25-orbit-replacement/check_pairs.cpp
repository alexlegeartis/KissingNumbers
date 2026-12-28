// Standalone all-pairs check. Input is a plain list of 197601 integer rays.
#include <array>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int D = 25, N = 197601, S = 4096;
constexpr int target = 16*S*S;
using IntegerRow = std::array<mpz_class,D>;
using SmallRow = std::array<int16_t,32>;

int main(int argc, char **argv) {
    if (argc != 2) throw std::runtime_error("expected the path to the integer rows");
    std::ifstream input(argv[1]);
    std::vector<SmallRow> small(N);
    std::vector<int> index(N,-1);
    std::vector<IntegerRow> large;
    std::vector<mpz_class> norm;
    for (int i=0; i<N; ++i) {
        IntegerRow v;
        mpz_class n=0;
        for (auto &x : v) {
            if (!(input >> x)) throw std::runtime_error("short row or invalid integer");
            n += x*x;
        }
        if (!n) throw std::runtime_error("zero row");
        if (n == 32) {
            for (int k=0; k<D; ++k)
                small[i][k] = S*v[k].get_si();
        } else {
            index[i] = static_cast<int>(large.size());
            large.push_back(v);
            norm.push_back(n);
            for (int k=0; k<D; ++k) {
                mpz_class z = (32*S*S*v[k]*v[k])/n;
                mpz_sqrt(z.get_mpz_t(),z.get_mpz_t());
                small[i][k] = v[k] < 0 ? -z.get_si() : z.get_si();
            }
        }
        int sum=0;
        for (auto x : small[i]) sum += int(x)*x;
        if (sum > 32*S*S) throw std::runtime_error("bad short vector");
    }
    std::string extra;
    if (input >> extra) throw std::runtime_error("trailing data");
    int64_t total=0, contacts=0, failures=0, squares=0;
    #pragma omp parallel for schedule(dynamic,32) reduction(+:total,contacts,failures,squares)
    for (int i=0; i<N; ++i) {
        mpz_class p, q, d;
        const auto &x = small[i];
        for (int j=i+1; j<N; ++j) {
            ++total;
            int w=0;
            const auto &y = small[j];
            #pragma omp simd reduction(+:w)
            for (int k=0; k<32; ++k) w += int(x[k])*int(y[k]);
            if (w < target-57*S) continue;
            const int a=index[i], b=index[j];
            if (a<0 && b<0) {
                contacts += (w==target);
                failures += (w>target);
                continue;
            }
            ++squares;
            p=0;
            if (a>=0 && b>=0) {
                for (int k=0; k<D; ++k) p += large[a][k]*large[b][k];
                q=norm[a]*norm[b];
            } else {
                const auto &u = (a<0 ? x : y);
                const int t = (a<0 ? b : a);
                for (int k=0; k<D; ++k)
                    if (u[k]) p += large[t][k]*(int(u[k])/S);
                q=32*norm[t];
            }
            if (p>0) {
                d=4*p*p-q;
                contacts += (d==0);
                failures += (d>0);
            }
        }
    }
    std::cout << "Directions " << N << "\nUnordered pairs " << total
              << "\nArbitrary-precision comparisons " << squares
              << "\nPairs at 60 degrees " << contacts
              << "\nPairs below 60 degrees " << failures << '\n';
    if (total != int64_t(N)*(N-1)/2 || failures) return 1;
    std::cout << "PASS  K(25) >= 197601\n";
}
