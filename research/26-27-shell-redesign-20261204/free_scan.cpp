#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <cstdint>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using R=array<int16_t,24>;using T=array<int16_t,3>;using M=uint32_t;
struct Pat {R p;vector<T> ts;};
struct Rec {int pat,g,t,k;array<int,12> parents;};
int main(int argc,char**argv){
 if(argc!=5)return 2;ifstream f(argv[1],ios::binary),c(argv[2],ios::binary);int D,N,G,B,H,dim,cap=stoi(argv[3]);array<int,12>I,J;
 f.read((char*)&D,4);f.read((char*)&N,4);f.read((char*)&G,4);c.read((char*)&dim,4);c.read((char*)&B,4);c.read((char*)&H,4);
 if(!f||!c||dim!=D||cap>12||cap<0)return 2;
 f.read((char*)I.data(),48);f.read((char*)J.data(),48);vector<M> W(G);f.read((char*)W.data(),4*G);vector<Pat>P(N);
 for(auto&v:P){f.read((char*)v.p.data(),48);int n;f.read((char*)&n,4);v.ts.resize(n);for(auto&t:v.ts)f.read((char*)t.data(),6);}
 if(!f)return 3;vector<R>X(B);vector<T>Y(B);vector<int>ix(B);c.read((char*)ix.data(),B*4);
 for(int x=0;x<B;x++){c.read((char*)X[x].data(),48);c.read((char*)Y[x].data(),(D-24)*2);}if(!c)return 3;
 vector<int> ord(B);int count[13]{};iota(ord.begin(),ord.end(),0);
 auto tnorm=[&](int i){int z=0;for(int a:Y[i])z+=a*a;return z;};
 sort(ord.begin(),ord.end(),[&](int i,int j){return tnorm(i)>tnorm(j);});
 vector<vector<Rec>> results(N);
 #pragma omp parallel for schedule(dynamic,2)
 for(int p=0;p<N;p++){
  const auto &v=P[p];int nt=v.ts.size();vector<vector<int16_t>> td(B,vector<int16_t>(nt));
  for(int x:ord)for(int t=0;t<nt;t++)for(int k=0;k<D-24;k++)td[x][t]+=v.ts[t][k]*Y[x][k];
  for(int g=0;g<G;g++){
   R b;for(int k=0;k<24;k++)b[k]=W[g]>>k&1?-v.p[k]:v.p[k]; int na=nt;array<int,128> live;array<Rec,128> rr;
   if(nt>128)abort();for(int t=0;t<nt;t++){live[t]=t;rr[t]={p,g,t,0,{}};}
   for(int x:ord){
    const auto &ex=X[x]; int dot=0;
    #pragma omp simd reduction(+:dot)
    for(int k=0;k<24;k++)dot+=b[k]*ex[k];
    for(int q=0;q<na;){int t=live[q];auto& r=rr[t]; if(dot+td[x][t]>32){if(r.k==cap){live[q]=live[--na];continue;}r.parents[r.k++]=ix[x];}q++;}
    if(!na)break;
   }
   for(int q=0;q<na;q++)results[p].push_back(rr[live[q]]);
  }
 }
 ofstream out(argv[4],ios::binary);
 for(auto&v:results)for(auto&r:v){count[r.k]++;array<int,41> z{};for(int k=0;k<24;k++)z[k]=(W[r.g]>>k&1?-1:1)*P[r.pat].p[k]; for(int k=0;k<D-24;k++)z[24+k]=P[r.pat].ts[r.t][k];z[27]=r.k;z[28]=r.pat;for(int k=0;k<r.k;k++)z[29+k]=r.parents[k];out.write((char*)z.data(),41*4);}
 cout<<"shapes "<<N<<" labels "<<G<<" tails per shape (min,max) ";int mit=1000,mat=0;for(auto&r:P){mit=min(mit,(int)r.ts.size());mat=max(mat,(int)r.ts.size());}cout<<mit<<' '<<mat<<" bins ";for(int j=0;j<=cap;j++)cout<<count[j]<<' ';cout<<endl;
}
