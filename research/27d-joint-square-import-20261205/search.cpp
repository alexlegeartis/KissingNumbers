#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

using Mask = uint64_t;
using Bill = std::array<Mask, 5>;
struct Edge { int node, type; };
struct Bank {
    int nodes, states, old, auxiliaries;
    std::array<std::array<int8_t, 3>, 9> line;
    std::vector<std::array<int8_t, 4>> option;
    std::vector<std::array<int32_t, 4>> owners;
    std::vector<Mask> allowed;
    std::vector<int16_t> warm;
    std::vector<Bill> toll;
    std::vector<std::vector<Edge>> graph;
    std::vector<std::array<Mask,64>> rules;
    std::unordered_map<Mask, int> signatures;
    Mask full;

    int rule(Mask key) {
        auto [p, new_rule] = signatures.try_emplace(key, int(rules.size()));
        if (!new_rule) return p->second;
        std::array<Mask,64> row{};
        const int cap[6] = {32,24,16,8,0,-1};
        if (key == 0xffffffffffffffffULL) {
            row.fill(full);
        } else {
            for (int i=0; i<states; ++i) for (int j=0; j<states; ++j) {
                bool bad = false;
                for (int a=0; a<4 && !bad; ++a) for (int b=0; b<4 && !bad; ++b) {
                    int h = cap[(key >> (3*(4*a+b))) & 7];
                    if (h == 32) continue;
                    const auto &x=line[option[i][a]], &y=line[option[j][b]];
                    int d=0,nx=0,ny=0;
                    for (int k=0;k<3;++k) {d+=x[k]*y[k];nx+=x[k]*x[k];ny+=y[k]*y[k];}
                    bad = h<0 || 1024*d*d>h*h*nx*ny;
                }
                if (bad) row[i]|=Mask(1)<<j;
            }
        }
        rules.push_back(row);
        return p->second;
    }

    Bank(const std::string& menus, const std::string& pairs) {
        std::ifstream in(menus,std::ios::binary);
        auto read = [&](auto &x) {in.read(reinterpret_cast<char*>(&x),sizeof(x));};
        read(nodes); read(states); read(old); read(auxiliaries);
        assert(nodes>0 && old<=nodes && states>0 && states<=64 && auxiliaries<=320);
        full = states==64 ? ~Mask(0) : (Mask(1)<<states)-1;
        read(line);
        option.resize(states); owners.resize(nodes); allowed.resize(nodes);
        warm.resize(old); toll.resize(nodes*states); graph.resize(nodes);
        for (auto& x:option) read(x);
        for (auto& x:owners) read(x);
        for (auto& x:allowed) read(x);
        for (auto& x:warm) read(x);
        for (auto& x:toll) read(x);
        assert(in);
        const int always = rule(~Mask(0));
        std::ifstream pair(pairs,std::ios::binary);
        int n; pair.read(reinterpret_cast<char*>(&n),4); assert(n==nodes);
        struct Record { int32_t a,b; std::array<int8_t,16> dots; } record;
        static_assert(sizeof(record)==24);
        while(pair.read(reinterpret_cast<char*>(&record),sizeof(record))) {
            int u=record.a,v=record.b;
            if(!allowed[u] || !allowed[v]) continue;
            Mask f=0,r=0;
            for(int i=0;i<4;i++) for(int j=0;j<4;j++) {
                int d=record.dots[4*i+j];
                int x = d<=32 ? 0 : d>64 ? 5 : (d-32)/8;
                if(d>32 && d<=64) assert(d%8==0);
                f |= Mask(x)<<(3*(4*i+j)); r |= Mask(x)<<(3*(4*j+i));
            }
            int ab=rule(f),ba=rule(r);
            bool useful=false;
            for(Mask ok=allowed[u];ok;ok&=ok-1) {
                if(rules[ab][std::countr_zero(ok)]&allowed[v]) {useful=true;break;}
            }
            if(useful) { graph[u].push_back({v,ab});graph[v].push_back({u,ba});}
        }
        std::vector<std::vector<int>> by_root(196560);
        for(int i=0;i<nodes;++i) if(allowed[i])
            for(int r:owners[i]) by_root.at(r).push_back(i);
        for(auto& c:by_root) for(int i:c) for(int j:c) if(i!=j) graph[i].push_back({j,always});
        size_t active=0,edges=0;
        for(auto& g:graph) {
            std::sort(g.begin(),g.end(),[](Edge a,Edge b) {
                return a.node==b.node ? a.type<b.type : a.node<b.node;
            });
            g.erase(std::unique(g.begin(),g.end(),[](Edge a,Edge b){return a.node==b.node;}),g.end());
            active+=!g.empty(); edges+=g.size();
        }
        std::cout << "active nodes " << active << " edges " << edges/2
                  << " interface types " << rules.size() << std::endl;
    }
};

struct Search {
    const Bank& bank;
    std::vector<int> state;
    std::array<int,320> charge{};
    std::vector<int> blocked;
    int square_count=0, missing=0;

    explicit Search(const Bank& b) : bank(b), state(b.nodes,-1) {}

    void set(int at, int value) {
        int prior=state[at];
        if(value==prior) return;
        for(auto [k,d] : {std::pair{prior,-1},std::pair{value,1}}) if(k>=0) {
            square_count+=d;
            const auto& masks=bank.toll[at*bank.states+k];
            for(int i=0;i<5;++i) for(Mask m=masks[i];m;m&=m-1) {
                int &c=charge[64*i+std::countr_zero(m)];
                missing-=c>0; c+=d; missing+=c>0;
            }
        }
        state[at]=value;
    }

    int score() const { return 4*square_count-missing; }

    int plan(int at, int value) {
        int prior=state[at];
        blocked.clear();
        if(value>=0) for(auto e:bank.graph[at]) {
            int s=state[e.node];
            if(s>=0 && (bank.rules[e.type][value]&(Mask(1)<<s))) blocked.push_back(e.node);
        }
        std::array<int,320> added{};
        int change=4*((value>=0)-(prior>=0)-int(blocked.size()));
        auto update=[&](int a,int k,int d) {
            if(k<0)return;
            for(int i=0;i<5;++i) for(Mask m=bank.toll[a*bank.states+k][i];m;m&=m-1) {
                int l=64*i+std::countr_zero(m);
                change+=charge[l]+added[l]>0;
                added[l]+=d;
                change-=charge[l]+added[l]>0;
            }
        };
        update(at,prior,-1);
        for(int i:blocked) update(i,state[i],-1);
        update(at,value,1);
        return change;
    }

    void apply(int at,int k) {
        for(int i:blocked) set(i,-1);
        set(at,k);
    }
};

int main(int argc,char**argv) {
    if(argc!=8 && argc!=9) return 2;
    Bank b(argv[1],argv[2]);
    int trials=std::stoi(argv[3]), steps=std::stoi(argv[4]), seed=std::stoi(argv[5]);
    double max_heat=std::stod(argv[6]);
    int best=std::numeric_limits<int>::min();
    std::vector<int> warm(b.nodes,-1);
    for(int i=0;i<b.old;i++)warm[i]=b.warm[i];
    std::vector<std::vector<int16_t>> folds;
    if(argc==9) {
        std::string file=argv[8];
        if(file.ends_with(".bin")) {
            std::ifstream in(file,std::ios::binary);
            int k,n;
            in.read(reinterpret_cast<char*>(&k),4); in.read(reinterpret_cast<char*>(&n),4);
            assert(k>0 && n==b.nodes);
            folds.assign(k,std::vector<int16_t>(n));
            for(auto& row:folds) in.read(reinterpret_cast<char*>(row.data()),2*n);
            assert(in);
            trials=std::min(trials,k);
        } else {
            std::ifstream in(file);
            for(int &x:warm) in>>x;
            assert(in);
        }
    }
    #pragma omp parallel for schedule(dynamic)
    for(int run=0;run<trials;++run){
        Search w(b);
        std::mt19937 gen(seed+1723*run);
        if(folds.empty()) {
            for(int i=0;i<b.nodes;++i) if(warm[i]>=0) w.set(i,warm[i]);
        } else {
            const auto& fold=folds[run];
            std::vector<std::pair<int,int>> ranked;
            for(int i=0;i<b.nodes;++i) {
                if(fold[i]<0) continue;
                int degree=0;
                for(auto e:b.graph[i])
                    if(fold[e.node]>=0 && (b.rules[e.type][fold[i]]>>fold[e.node]&1))
                        ++degree;
                ranked.emplace_back(64*degree+int(gen()%64),i);
            }
            std::sort(ranked.begin(),ranked.end());
            for(auto [unused,i]:ranked) {
                w.plan(i,fold[i]);
                if(w.blocked.empty()) w.apply(i,fold[i]);
            }
            #pragma omp critical
            std::cout << "fold " << run << " initial squares " << w.square_count
                      << " auxiliary losses " << w.missing << std::endl;
        }
        std::vector<int> local=w.state;
        int local_best=w.score();
        for(int s=0;s<steps;++s) {
            if((s%250000)==0 && s>0 && run%4!=3){
                for(int i=0;i<b.nodes;++i) if(w.state[i]!=local[i]) w.set(i,local[i]);
            }
            int at=int(gen()%b.nodes);
            Mask ok=b.allowed[at];
            if(!ok) continue;
            std::array<int,64> cost{};
            int current=w.state[at];
            for(auto e:b.graph[at]) {
                int v=w.state[e.node];
                if(v<0) continue;
                const auto& r=b.rules[e.type];
                for(Mask m=ok; m; m&=m-1) {
                    int k=std::countr_zero(m);
                    cost[k]+=(r[k]>>v)&1;
                }
            }
            int value=current, estimate=100000;
            for(Mask m=ok;m;m&=m-1) {
                int k=std::countr_zero(m);
                if(k==current) continue;
                int price=0;
                for(auto z:b.toll[at*b.states+k]) price+=std::popcount(z);
                int guess=cost[k]*35+price*(run%4==0?1:0)+int(gen()%18);
                if(guess<estimate) {estimate=guess;value=k;}
            }
            if(value==current) continue;
            double f=double(s%250000)/250000;
            double heat=.12+max_heat*(1-f)*(1-f);
            if(estimate>200 && run%4!=0 && (gen()%128)!=0) continue;
            int delta=w.plan(at,value);
            if(delta>=0 || std::generate_canonical<double,32>(gen)<std::exp(delta/heat)) w.apply(at,value);
            if(w.score()>local_best || s==0) {
                local_best=w.score();
                local=w.state;
                #pragma omp critical
                if(local_best>best){
                    best=local_best;
                    std::cout << "count " << 196560+256+b.auxiliaries+best << " squares " << w.square_count
                              << " auxiliaries " << b.auxiliaries-w.missing
                              << " run " << run << " step " << s << std::endl;
                    std::ofstream out(argv[7]);
                    for(int i:w.state) out<<i<<' ';
                    out<<'\n';
                }
            }
        }
    }
}
