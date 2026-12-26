// Cover both meridian arcs, using one anchor per interval and sign.
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
constexpr int N = 194162, A = 3438;
std::int8_t sites[N][24];
std::int16_t anchors[A][25];

// The angle has half-angle tangent j/32. The height term uses
// the lower bound 181/32 < sqrt(32), only for nonnegative h.
inline bool blocks(int p, int h, int j) {
    return 32LL*(1024-j*j)*p + 181LL*64*j*h >
           32LL*(1024+j*j)*(16*512+256);
}

bool covered(int i, int sign) {
    int dots[A];
    for (int k = 0; k < A; ++k) {
        int p = 0;
        #pragma omp simd reduction(+:p)
        for (int l = 0; l < 24; ++l) p += sites[i][l]*anchors[k][l];
        dots[k] = p;
    }
    for (int j = 8; j < 32; ++j) {
        bool hit = false;
        for (int k = 0; k < A; ++k) {
            int h = sign*anchors[k][24];
            if (h >= 0 && blocks(dots[k],h,j) && blocks(dots[k],h,j+1)) {
                hit = true;
                break;
            }
        }
        if (!hit) return false;
    }
    return true;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) throw std::runtime_error("site count");
    int n = std::stoi(argv[1]);
    std::ifstream in("input", std::ios::binary);
    in.read(reinterpret_cast<char*>(sites), sizeof sites);
    in.read(reinterpret_cast<char*>(anchors), sizeof anchors);
    if (!in) throw std::runtime_error("input");
    int left = 0;
    #pragma omp parallel for reduction(+:left)
    for (int i = 0; i < n; ++i)
        if (!covered(i,1) || !covered(i,-1)) ++left;
    std::cout << (n == N ? "full" : "sample") << "   sites " << n
              << "   remaining " << left << std::endl;
    if (left != 0) return 1;
}
