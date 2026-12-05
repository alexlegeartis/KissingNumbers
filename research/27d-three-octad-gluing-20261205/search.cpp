#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using Word=uint64_t;
struct alignas(32) Point { std::array<int8_t,32> x; };

struct Bank {
    int nodes=0,group=0,width=0;
    std::vector<int> count,site,weight,offset;
    std::vector<Point> point,transport;
    std::vector<Word> matrix;

    explicit Bank(const std::string& path) {
        std::ifstream in(path,std::ios::binary);
        in.read(reinterpret_cast<char*>(&nodes),4);
        in.read(reinterpret_cast<char*>(&group),4);
        if(nodes<=0||group<=0) throw std::runtime_error("invalid bank");
        for(auto* v:{&count,&site,&weight}) {
            v->resize(nodes);
            in.read(reinterpret_cast<char*>(v->data()),4*nodes);
        }
        point.resize(12*nodes);
        in.read(reinterpret_cast<char*>(point.data()),sizeof(Point)*point.size());
        std::vector<Point> signs(group);
        in.read(reinterpret_cast<char*>(signs.data()),sizeof(Point)*signs.size());
        if(!in) throw std::runtime_error("truncated bank");
        width=(nodes+63)/64;
        matrix.resize(size_t(nodes)*width);
        offset.resize(nodes+1);
        for(int i=0;i<nodes;++i) offset[i+1]=offset[i]+count[i]*group;
        transport.resize(offset[nodes]);
        #pragma omp parallel for schedule(static)
        for(int i=0;i<nodes;++i) for(int j=0;j<count[i];++j)
            for(int g=0;g<group;++g) for(int c=0;c<32;++c)
                transport[offset[i]+j*group+g].x[c]=point[12*i+j].x[c]*signs[g].x[c];
    }

    bool incompatibility(int i,int j) const {
        if(site[i]==site[j]) return true;
        const bool pair=count[i]==4 || count[j]==4;
        for(int b=offset[j];b<offset[j+1];++b){
            const auto& y=transport[b].x;
            for(int a=0;a<count[i];++a){
                const auto& x=point[12*i+a].x;
                int body=0;
                #pragma omp simd reduction(+:body)
                for(int c=0;c<24;++c) body+=x[c]*y[c];
                if(body<=32) continue;
                int tails=x[24]*y[24]+x[25]*y[25]+x[26]*y[26];
                if(body+(pair?std::abs(tails):tails)>64) return true;
            }
        }
        return false;
    }

    void construct() {
        #pragma omp parallel for schedule(dynamic,4)
        for(int i=0;i<nodes;++i){
            for(int j=i+1;j<nodes;++j){
                if(!incompatibility(i,j)) continue;
                matrix[size_t(i)*width+j/64]|=Word(1)<<(j%64);
            }
        }
        uint64_t edges=0;
        for(int i=0;i<nodes;++i) for(int k=0;k<width;++k){
            Word higher=matrix[size_t(i)*width+k];
            if(k==i/64) {
                unsigned shift=i%64;
                higher=shift==63?0:higher&(~Word(0)<<(shift+1));
            } else if(k<i/64) higher=0;
            for(Word v=higher;v;v&=v-1){
                int j=64*k+std::countr_zero(v);
                matrix[size_t(j)*width+i/64]|=Word(1)<<(i%64);
                ++edges;
            }
        }
        std::cout << nodes << " modules, " << edges << " conflict edges" << std::endl;
    }
};

int main(int argc,char** argv){
    if(argc!=7 && argc!=8) return 2;
    Bank b(argv[1]);
    std::string graph=argv[2];
    if(argc==8){
        std::ifstream in(graph,std::ios::binary);
        in.read(reinterpret_cast<char*>(b.matrix.data()),8*b.matrix.size());
        if(!in) return 2;
    } else {
        b.construct();
        std::ofstream out(graph,std::ios::binary);
        out.write(reinterpret_cast<const char*>(b.matrix.data()),8*b.matrix.size());
    }
    int tries=std::stoi(argv[3]), steps=std::stoi(argv[4]), seed=std::stoi(argv[5]);
    int best=-1;
    #pragma omp parallel for schedule(dynamic,1)
    for(int run=0;run<tries;++run){
        std::mt19937 rng(seed+541*run);
        std::vector<Word> active(b.width), saved(b.width);
        int score=0,peak=-1;
        std::vector<int> nodes(b.nodes);
        std::iota(nodes.begin(),nodes.end(),0);
        std::shuffle(nodes.begin(),nodes.end(),rng);
        if(run%5==1) std::stable_sort(nodes.begin(),nodes.end(),[&](int a,int c) {return b.weight[a]>b.weight[c];});
        int mean=std::accumulate(b.weight.begin(),b.weight.end(),0)/b.nodes;
        for(int step=0;step<steps;++step) {
            if(step%50000==0 && step) {score=peak;active=saved;}
            int i=step<b.nodes?nodes[step]:int(rng()%b.nodes);
            Word bit=Word(1)<<(i%64);
            if(active[i/64]&bit) continue;
            const Word* row=b.matrix.data()+size_t(i)*b.width;
            int delta=b.weight[i];
            for(int k=0;k<b.width;++k){
                for(Word z=active[k]&row[k];z;z&=z-1)
                    delta-=b.weight[64*k+std::countr_zero(z)];
                if(delta < -4*mean) break;
            }
            double f=double(step%50000)/50000;
            double temp=mean*(.035+(run%5==0?.85:.30)*(1-f)*(1-f));
            if(delta>=0 || (step>=b.nodes && delta>=-4*mean &&
                 std::generate_canonical<double,32>(rng)<std::exp(delta/temp))){
                for(int k=0;k<b.width;++k) active[k]&=~row[k];
                active[i/64]|=bit;
                score+=delta;
            }
            if(score>peak){
                peak=score;
                saved=active;
                #pragma omp critical
                if(peak>best){
                    best=peak;
                    if(best%128==0 || best>=13000)
                        std::cout << "gain " << best << " run " << run << " step " << step << std::endl;
                    std::ofstream out(argv[6]);
                    for(int j=0;j<b.nodes;++j) if(active[j/64]>>(j%64)&1) out << j << ' ';
                    out << '\n';
                }
            }
        }
    }
    std::cout << "best gain " << best << " total " << 196572+best << std::endl;
}
