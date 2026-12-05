#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;using M=uint32_t;
struct E {int v;uint8_t type;};
vector<vector<E>> nbr;vector<array<int,2>> owner;vector<array<M,32>> bad0;vector<int> aux;vector<M> allowedPhase;vector<int> paid;int G,N,K,T,best,types,freebase;
struct Work {
 vector<M>S;vector<array<int16_t,32>>count;vector<uint16_t>cov;
 int score=0, size=0;uint64_t nodes=0;vector<int> loc,back,affected; vector<int16_t> delta; vector<uint8_t> mark;
 Work():S(N),count(N),cov(G),delta(G),mark(G){for(int i=0;i<G;i++)cov[i]=paid[i];}
 void action(int a,M s){
  M u=S[a];if(u==s)return;int dif=__builtin_popcount(s)-__builtin_popcount(u);score+=dif;size+=dif;
  if((!u)!=(!s)){int z=s?1:-1;for(int g:owner[a]){if((!cov[g])!=(!(cov[g]+z)))score-=z;cov[g]+=z;}}
  S[a]=s;M lost=u&~s,gain=s&~u;
  for(auto j:nbr[a]){
   auto*q=count[j.v].data();const auto &g=bad0[j.type];M v=lost;while(v){int k=__builtin_ctz(v);v&=v-1;M z=g[k];while(z){int i=__builtin_ctz(z);z&=z-1;--q[i];}}
   v=gain;while(v){int k=__builtin_ctz(v);v&=v-1;M z=g[k];while(z){int i=__builtin_ctz(z);z&=z-1;++q[i];}}
  }
 }
 int marginal(int i,M s){
  int dif=__builtin_popcount(s)-__builtin_popcount(S[i]);if((!S[i])!=(!s)){
   if(s)for(int j:owner[i])dif-=cov[j]==0;else for(int j:owner[i])dif+=cov[j]==1;
  }return dif;
 }
 pair<int,int> plan(int a,M s){
  loc.clear();back.clear();affected.clear();
  auto touch=[&](int v,int z){for(int g:owner[v]){if(!mark[g]){mark[g]=1;affected.push_back(g);}delta[g]+=z;}};
  int count=__builtin_popcount(s)-__builtin_popcount(S[a]);
  if((!s)!=(!S[a]))touch(a,s?1:-1);
  M k=s&~S[a];
  if(k) for(auto u:nbr[a]){
   M z=S[u.v];if(!z)continue;
   M h=0,v=k;const auto&f=bad0[u.type];while(v){int c=__builtin_ctz(v);v&=v-1;h|=f[c];}
   if(!(h&z))continue;
   M next=z&~h;count-=__builtin_popcount(h&z);
   loc.push_back(u.v);back.push_back(next);if(!next)touch(u.v,-1);
  }
  int score=count;
  for(int g:affected){score-=int(cov[g]+delta[g]>0)-int(cov[g]>0);mark[g]=0;delta[g]=0;}
  return {score,count};
 }
 M chosen(int a,mt19937 &r, bool boost){
  auto&q=count[a];array<int,32> perm; iota(perm.begin(),perm.end(),0); shuffle(perm.begin(),perm.begin()+K,r);int best=-200;M option=S[a];
  for(int j=0;j<K;j++){
   int c=perm[j],b=q[c],bc=q[c^1];if(!(allowedPhase[a]>>c&1))continue;int score=marginal(a,1u<<c)*4-b*3+(boost?int(r()%4):0);
   if(score>best){best=score;option=1u<<c;}
   if(j<K/2&&((allowedPhase[a]>>(c&~1))&3)==3){int e=marginal(a,3u<<(c&~1))*4-(b+bc)*3+(boost?int(r()%4):0);if(e>best){best=e;option=3u<<(c&~1);}}
  }
  return option;
 }
};
int main(int argc,char**argv){
 if(argc!=6 && argc!=7)return 2;ifstream in(argv[1],ios::binary);int D,NE,ns,A=stoi(argv[2]),iters=stoi(argv[3]),seed=stoi(argv[4]);
 for(auto*p:{&D,&N,&G,&K,&NE,&ns,&types,&freebase})in.read((char*)p,4);if(!in||K>32)return 2;
 bad0.resize(types);for(int i=0;i<types;i++)in.read((char*)bad0[i].data(),K*4);owner.resize(N);for(auto&x:owner)in.read((char*)x.data(),8);allowedPhase.resize(N);paid.resize(G);in.read((char*)allowedPhase.data(),4*N);in.read((char*)paid.data(),4*G);nbr.resize(N);
 for(int i=0;i<NE;i++){int v[3];in.read((char*)v,12);nbr[v[0]].push_back({v[1],(uint8_t)v[2]});nbr[v[1]].push_back({v[0],(uint8_t)v[2]});}
 vector<vector<int>>seeds(ns,vector<int>(N));for(auto&x:seeds)in.read((char*)x.data(),4*N);if(!in)return 2;
 cout<<D<<" bodies "<<N<<" owner roots "<<G<<" signed tails "<<K<<" graph edges "<<NE<<endl;
 vector<M> warm(N);if(argc==7){ifstream state(argv[6]); for(auto&v:warm)state>>v;if(!state)return 2;}
 const int record=(D==26?4652:13548)-freebase;int stop=0;
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<A;i++){
  Work w;mt19937 gen(seed+i*11);const int thresh=16*D;vector<M> saved(N);int localbest=-300;
  if(argc==7 && i%5){for(int j=0;j<N;j++)w.action(j,warm[j]);} else if(i%9){auto&x=seeds[i%ns];for(int j=0;j<N;j++)if(x[j]>=0)w.action(j,3u<<(x[j]&~1));}
  int zero=0,j=0;
  for(int step=0;step<iters;step++){
   if(!(step&4095)){
    #pragma omp atomic read
    j=stop;
    if(j)break;
   }
   double frac=(step%1000000)/1000000.;int a=gen()%N;M m=w.chosen(a,gen,step%5!=0),old=w.S[a];
   if(m==old){if((gen()&32767)!=0)continue; m=0;}
   auto [change, ds]=w.plan(a,m);
   // Delay changes to neighbour counters until the ejection is accepted.
   double heat=.09+.95*pow(1-frac,3.8);
   bool accept=(change>0)||(change==0&&((ds>=0)||(gen()%10==0)))||(change<0&&(gen()%1000000)<int(1000000*exp(change/heat)));
   if(accept){for(int j=0;j<(int)w.loc.size();j++) w.action(w.loc[j],M(w.back[j])); w.action(a,m);}
   if(w.score>localbest){
    localbest=w.score;zero=step;
    #pragma omp critical
    if(w.score>best){
     best=w.score;cout<<"best "<<best<<" points "<<w.size<<" seed "<<i<<" step "<<step<<endl;
     ofstream f(argv[5]);for(int i=0;i<N;i++)f<<w.S[i]<<' ';f<<'\n';
     if(best>record){
      #pragma omp atomic write
      stop=1;
     }
    }
   }
  }
 }
 cout<<"final gain "<<best<<" target gain "<<record+1<<endl;
}
