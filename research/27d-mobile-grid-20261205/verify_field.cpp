#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

using Row=std::array<int16_t,27>;

static int64_t dot(const Row& a,const Row& b) {
    int64_t z=0;
    #pragma omp simd reduction(+:z)
    for(int k=0;k<27;++k) z+=int64_t(a[k])*b[k];
    return z;
}

static bool positive(int64_t a,int64_t b) {
    if(!b) return a>0;
    if(b>0) return a>=0 || 2*(__int128)b*b>(__int128)a*a;
    return a>0 && (__int128)a*a>2*(__int128)b*b;
}

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    std::ifstream in(argv[1],std::ios::binary);
    int32_t n=0;
    in.read(reinterpret_cast<char*>(&n),4);
    if(!in || n<1 || n>300000) return 3;
    std::vector<Row> a(n),b(n);
    std::vector<char> has_radical(n);
    for(int i=0;i<n;++i) {
        in.read(reinterpret_cast<char*>(a[i].data()),54);
        in.read(reinterpret_cast<char*>(b[i].data()),54);
        if(!in || dot(a[i],a[i])+2*dot(b[i],b[i])!=128 || dot(a[i],b[i])) return 4;
        has_radical[i]=dot(b[i],b[i])!=0;
    }
    uint64_t bad=0,pairs=0;
    #pragma omp parallel for reduction(+:bad,pairs) schedule(guided,16)
    for(int i=0;i<n;++i) {
        for(int j=0;j<i;++j) {
            int64_t d=dot(a[i],a[j])-64;
            if(has_radical[i]&&has_radical[j]) d+=2*dot(b[i],b[j]);
            int64_t t=0;
            if(has_radical[i]) t+=dot(b[i],a[j]);
            if(has_radical[j]) t+=dot(a[i],b[j]);
            bad+=positive(d,t);
            ++pairs;
        }
    }
    std::cout << "{\"count\":" << n << ",\"checked_pairs\":" << pairs
              << ",\"violations\":" << bad << "}\n";
    return bad?1:0;
}
