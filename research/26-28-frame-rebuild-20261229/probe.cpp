// Remove candidates by necessary projection bounds. All arithmetic is integral.
#include <cstdint>
#include <algorithm>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <omp.h>
struct U { int16_t v[32]; };

inline int limit(const int8_t* a, const int8_t* b, int n) {
    // All entries in [-6,6]. Maximal head product with the midpoint is 8*m.
    int8_t m = -12;
    for (int i = 0; i < n; ++i) m = std::max(m, int8_t(a[i]+b[i]));
    return 8 - m;
}

extern "C" int64_t screen(int d, int n, int nsets, const int* offsets, const int8_t* table,
                          const int16_t *heads, int minpair, const char* dest) {
    int m = offsets[nsets];
    std::vector<U> v(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < 24; ++j) v[i].v[j] = heads[24*i+j];
    int64_t count[10]{}, pass[10]{};
    FILE *f = std::fopen(dest,"wb");
    if (!f) return -1;
    int64_t ans = 0;
    #pragma omp parallel for reduction(+:count,pass,ans) schedule(dynamic,32)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            int dot = 0;
            for (int k = 0; k < 32; ++k) dot += v[i].v[k]*v[j].v[k];
            if (dot < minpair) continue;
            const int r2 = (128 - dot)/2;
            count[r2/16]++;
            const int8_t *a = table + (size_t)i*m;
            const int8_t *b = table + (size_t)j*m;
            const int cut = nsets - d*(d-1);
            int w[26] = {i,j};
            bool good = true;
            for (int start : {0, cut}) {
                if (!good) break;
                const int edge = start == 0 ? cut : nsets-cut;
                int sum = 0;
                for (int z = start; z < start+edge; ++z) {
                    int h = offsets[z];
                    int p = limit(a+h, b+h, offsets[z+1]-h);
                    if (p < 0) { good=false; break; }
                    w[2+z] = p;
                    sum += p*p;
                }
                if (start == 0) good = good && 64*sum >= 64*(edge/d)*r2;
                else good = good && 64*sum >= 32*(edge/d)*r2;
            }
            if (!good) continue;
            pass[r2/16]++;
            ans++;
            #pragma omp critical
            std::fwrite(w,4,nsets+2,f);
        }
    }
    for (int i = 0; i < 10; ++i) if(count[i])
        std::printf("tail squared %d, pairs %lld, surviving %lld\n",16*i,
                    (long long)count[i],(long long)pass[i]);
    std::fclose(f);
    return ans;
}
