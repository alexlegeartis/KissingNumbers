#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

using Row=std::array<int32_t,27>;

static int64_t dot(const Row& a,const Row& b) {
    int64_t d=0;
    for(int k=0;k<27;++k) d+=int64_t(a[k])*b[k];
    return d;
}

static bool positive(__int128 a,__int128 b) {
    if(!b) return a>0;
    if(b>0) return a>=0 || 2*b*b>a*a;
    return a>0 && a*a>2*b*b;
}

int main(int argc,char** argv) {
    if(argc!=2) return 2;
    std::ifstream in(argv[1],std::ios::binary);
    int32_t n=0,m=0;
    in.read(reinterpret_cast<char*>(&n),4);
    in.read(reinterpret_cast<char*>(&m),4);
    if(!in || n<1 || m<1 || n+m>300000) return 3;
    std::vector<Row> a(n),b(n),r(m);
    std::vector<int64_t> norm(m);
    for(int i=0;i<n;++i) {
        in.read(reinterpret_cast<char*>(a[i].data()),108);
        in.read(reinterpret_cast<char*>(b[i].data()),108);
        if(!in || dot(a[i],a[i])+2*dot(b[i],b[i])!=128 || dot(a[i],b[i])) return 4;
    }
    for(int i=0;i<m;++i) {
        in.read(reinterpret_cast<char*>(r[i].data()),108);
        for(int p:r[i]) if(p<-10000000 || p>10000000) return 5;
        norm[i]=dot(r[i],r[i]);
        if(!in || norm[i]==0) return 6;
    }
    uint64_t bad=0,pairs=0;
    #pragma omp parallel for reduction(+:bad,pairs) schedule(guided,8)
    for(int i=0;i<m;++i) {
        for(int j=0;j<n;++j) {
            __int128 x=dot(r[i],a[j]),y=dot(r[i],b[j]);
            if(positive(x,y)) bad+=positive(x*x+2*y*y-32*__int128(norm[i]),2*x*y);
            ++pairs;
        }
        for(int j=0;j<i;++j) {
            __int128 d=dot(r[i],r[j]);
            bad+=d>0 && 4*d*d>__int128(norm[i])*norm[j];
            ++pairs;
        }
    }
    std::cout << "{\"count\":" << n+m << ",\"checked_pairs\":" << pairs
              << ",\"violations\":" << bad << "}\n";
    return bad?1:0;
}
