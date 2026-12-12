// Tail coordinate bounds for midpoints with squared body norm 80.
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

using Word = std::uint64_t;
using Values = std::array<int, 30>;

namespace {
bool possible(int k, const Values& bound) {
    // Consecutive entries bound |t_i - t_j| and |t_i + t_j|.
    // Both signs occur at each selected midpoint body.
    int radius[6] = {8, 8, 8, 8, 8, 8};
    for (int pass = 0; pass < 2; ++pass) {
        int p = 0;
        for (int i = 0; i < k; ++i) for (int j = i+1; j < k; ++j) {
            int b = std::min(bound[p], bound[p+1]);
            if (b < 0) return false;
            // Round the coordinate bound upwards on division.
            int both = (bound[p]+bound[p+1]+1)/2;
            radius[i] = std::min({radius[i], both, radius[j]+b});
            radius[j] = std::min({radius[j], both, radius[i]+b});
            p += 2;
        }
    }
    int sq = 0;
    for (int i = 0; i < k; ++i) sq += radius[i]*radius[i];
    return sq >= 48;
}
}

// The dot table has n rows. A column corresponds to a common paired body.
// Coarse bounds use intersections of two threshold masks. For the few
// surviving pairs we compute the maximum of the actual sums in each group.
extern "C" int screen(int k, int n, int cols, const int* offsets,
                      const std::int8_t* dots, const int* pairs, int npairs,
                      unsigned char* live, int workers) {
    const int groups = k*(k-1);
    std::vector<int> start(groups+1);
    for (int g = 0; g < groups; ++g)
        start[g+1] = start[g]+(offsets[g+1]-offsets[g]+63)/64;
    const int words = start.back();
    std::vector<Word> table(std::size_t(n)*words*2);
    #pragma omp parallel for num_threads(workers)
    for (int i = 0; i < n; ++i) {
        Word* row = table.data()+std::size_t(i)*2*words;
        const auto* v = dots+std::size_t(i)*cols;
        for (int g = 0; g < groups; ++g)
            for (int j = offsets[g]; j < offsets[g+1]; ++j) {
                int s = j-offsets[g], w = start[g]+s/64;
                Word bit = Word(1) << (s%64);
                if (v[j] >= 48) row[w] |= bit;
                if (v[j] >= 64) row[w+words] |= bit;
            }
    }
    int checked = 0;
    #pragma omp parallel for schedule(dynamic,1024) num_threads(workers) reduction(+:checked)
    for (int i = 0; i < npairs; ++i) {
        const int u = pairs[2*i], v = pairs[2*i+1];
        const Word* a = table.data()+std::size_t(u)*2*words;
        const Word* b = table.data()+std::size_t(v)*2*words;
        Values bound;
        for (int g = 0; g < groups; ++g) {
            Word same = 0, cross = 0, low = 0;
            #pragma omp simd reduction(|:same,cross,low)
            for (int j = start[g]; j < start[g+1]; ++j) {
                same |= a[j+words] & b[j+words];
                cross |= (a[j+words] & b[j]) | (a[j] & b[j+words]);
                low |= a[j] & b[j];
            }
            bound[g] = same ? 0 : cross ? 2 : low ? 4 : 8;
        }
        live[i] = 0;
        if (!possible(k, bound)) continue;
        ++checked;
        const auto *x = dots+std::size_t(u)*cols, *y = dots+std::size_t(v)*cols;
        for (int g = 0; g < groups; ++g) {
            int best = 64;
            #pragma omp simd reduction(max:best)
            for (int j = offsets[g]; j < offsets[g+1]; ++j)
                best = std::max(best, int(x[j])+int(y[j]));
            bound[g] = best > 128 ? -1 : (128-best+7)/8;
        }
        live[i] = possible(k, bound);
    }
    return checked;
}
