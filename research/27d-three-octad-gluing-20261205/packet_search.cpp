#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

struct Point {std::array<int8_t,16> x;};

struct Instance {
    int frames,states;
    std::array<int,256> frame;
    std::vector<int> length;
    std::vector<uint8_t> legal;
    std::vector<Point> row;
    std::vector<uint8_t> table;
    std::array<std::array<int,30>,256> neighbors{};

    explicit Instance(const std::string& path) {
        std::ifstream in(path,std::ios::binary);
        in.read(reinterpret_cast<char*>(&frames),4);
        in.read(reinterpret_cast<char*>(&states),4);
        in.read(reinterpret_cast<char*>(frame.data()),4*frame.size());
        length.resize(states);
        in.read(reinterpret_cast<char*>(length.data()),4*states);
        legal.resize(frames*states);
        in.read(reinterpret_cast<char*>(legal.data()),legal.size());
        row.resize(size_t(frames)*states*12);
        in.read(reinterpret_cast<char*>(row.data()),sizeof(Point)*row.size());
        if(!in) throw std::runtime_error("invalid input");
        for(int i=0;i<256;++i) {
            int k=0;
            for(int j=0;j<256;++j)
                if(i!=j && ((i/16==j/16)||(i%16==j%16))) neighbors[i][k++]=j;
        }
        int n=frames*states;
        table.resize(size_t(n)*n);
        #pragma omp parallel for schedule(dynamic,4)
        for(int a=0;a<n;++a) for(int b=a;b<n;++b) {
            bool bad=false;
            for(int i=0;i<length[a%states]&&!bad;i++)
                for(int j=0;j<length[b%states]&&!bad;j++) {
                    int d=0;
                    #pragma omp simd reduction(+:d)
                    for(int t=0;t<16;t++) d+=row[12*a+i].x[t]*row[12*b+j].x[t];
                    bad=d>32;
                }
            table[size_t(a)*n+b]=table[size_t(b)*n+a]=bad;
        }
    }

    bool conflict(int a,int b) const {
        return a>=0 && b>=0 && table[size_t(a)*frames*states+b];
    }

    int weight(int a) const {
        return a<0?0:length[a%states]/2;
    }
};

int main(int argc,char** argv){
    if(argc!=7) return 2;
    Instance b(argv[1]);
    int trials=std::stoi(argv[2]),steps=std::stoi(argv[3]),seed=std::stoi(argv[4]);
    double heat=std::stod(argv[5]);
    int best=-1;
    #pragma omp parallel for schedule(dynamic,1)
    for(int rep=0;rep<trials;++rep){
        std::mt19937 rng(seed+6241*rep);
        std::array<int,256> active,saved,perm;
        active.fill(-1);
        std::iota(perm.begin(),perm.end(),0);
        std::shuffle(perm.begin(),perm.end(),rng);
        int score=0,peak=-1;
        for(int it=0;it<steps;++it) {
            if(it && it%80000==0) {score=peak;active=saved;}
            int site=it<256?perm[it]:rng()%256;
            int first=b.frame[site]*b.states;
            int chosen=-1,change=-100000;
            std::array<int,30> ejected{};
            int last=0;
            unsigned proposals=it%19==0?b.states:20;
            unsigned offset=rng()%b.states;
            for(unsigned k=0;k<proposals;++k){
                int j=first+(offset+k)%b.states;
                if(j==active[site]||!b.legal[j]) continue;
                int diff=b.weight(j)-b.weight(active[site]);
                std::array<int,30> blocks;
                int e=0;
                for(int n:b.neighbors[site]){
                    if(b.conflict(j,active[n])){diff-=b.weight(active[n]); blocks[e++]=n;}
                    if(diff<change) break;
                }
                if(diff>change || (diff==change && (rng()&7)==0)){
                    chosen=j;change=diff;last=e;
                    std::copy_n(blocks.begin(),e,ejected.begin());
                }
            }
            if(chosen<0)continue;
            double f=double(it%80000)/80000;
            double temp=.08+heat*(1-f)*(1-f);
            if(change>=0 || std::generate_canonical<double,32>(rng)<std::exp(change/temp)){
                for(int k=0;k<last;k++) active[ejected[k]]=-1;
                active[site]=chosen;
                score+=change;
            }
            if(score>peak) {
                peak=score;saved=active;
                #pragma omp critical
                if(score>best){
                    best=score;
                    int occupied=std::count_if(active.begin(),active.end(),[](int j){return j>=0;});
                    std::cout << "gain " << score << " centres " << occupied
                              << " run " << rep << " step " << it << std::endl;
                    std::ofstream out(argv[6]);
                    for(int j:active) out << (j<0?-1:j%b.states) << ' ';
                    out << '\n';
                }
            }
        }
    }
}
