// Candidate enumeration only. Python certifies the exact disjoint shell counts.
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>

using Row = std::array<double,48>;
Row triangular[48]{}, center[48]{}, diagonal{};
std::array<int16_t,48> x{};
std::ofstream out;
int n;

template<int k> void visit(double radius) {
    double c = -center[k][k], y = std::nearbyint(c);
    // Visit integers in order of distance from the center.
    double step = y > c ? -1 : 1;
    for (;;) {
        double left = radius - (y-c)*(y-c)*diagonal[k];
        if (left < 0) break;
        if (std::abs(y)>32767) throw std::overflow_error("coordinate");
        x[k] = static_cast<int16_t>(y);
        if constexpr (k>0) {
            for (int j=0; j<k; ++j)
                center[k-1][j] = center[k][j] + y*triangular[k][j];
            visit<k-1>(left);
        } else {
            out.write(reinterpret_cast<const char*>(x.data()), n*sizeof(int16_t));
        }
        y += step;
        step = (step>0 ? -1 : 1) - step;
    }
}

int main(int argc, char** argv) {
    if (argc!=2 || !(std::cin>>n) || (n!=40 && n!=44)) return 1;
    for (int i=0; i<n; ++i) {
        for (int j=0; j<n; ++j) std::cin>>triangular[i][j];
        std::cin>>diagonal[i];
    }
    int id;
    double radius;
    while (std::cin>>id>>radius) {
        for (int i=0;i<n;++i) if (!(std::cin>>center[n-1][i])) return 2;
        out.open(std::string(argv[1])+"/"+std::to_string(id), std::ios::binary);
        if (n==40) visit<39>(radius+1e-6);
        else visit<43>(radius+1e-6);
        out.close();
        if (!out) return 3;
    }
}
