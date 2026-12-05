#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
constexpr int SZ=18;
struct bits{
 array<uint64_t,SZ> a{};
 bool any()const{for(auto v:a)if(v)return true;return false;}
 void set(int k){a[k>>6]|=1ULL<<(k&63);}
 void clear(int k){a[k>>6]&=~(1ULL<<(k&63));}
 int pop(){for(int i=0;i<SZ;i++)if(a[i]){int k=__builtin_ctzll(a[i]);a[i]&=a[i]-1;return 64*i+k;}return -1;}
 bits operator&(const bits&b)const{bits c;for(int i=0;i<SZ;i++)c.a[i]=a[i]&b.a[i];return c;}
 void wipe(const bits&b){for(int i=0;i<SZ;i++)a[i]&=~b.a[i];}
};
vector<bits> adj;vector<vector<int>> no;vector<int> best;int N,goal,bestn;
uint64_t nodes=0,cap;int done=0;
void expand(bits S,vector<int>& path){
 if(done)return;
 if(++nodes>cap){done=1;return;}
 vector<int> v,co;bits W=S;int k=0;
 while(W.any()){
  k++;bits p=W;
  while(p.any()){
   int x=p.pop();p.wipe(adj[x]);W.clear(x);v.push_back(x);co.push_back(k);
  }
 }
 for(int i=int(v.size())-1;i>=0;i--){
  if(co[i]+int(path.size())<=bestn||done)return;
  int x=v[i];path.push_back(x);bits P=S&adj[x];S.clear(x);
  if(!P.any()){
   if(int(path.size())>bestn){bestn=path.size();best=path;cerr<<"exact improvement "<<bestn<<" at "<<nodes<<endl;}
   if(bestn>=goal){done=1;return;}
  }else expand(P,path);
  path.pop_back();
 }
}
int main(int argc,char**argv){
 if(argc!=8)return 2;
 ifstream f(argv[1],ios::binary);f.read((char*)&N,4);adj.resize(N);no.resize(N);unsigned char x;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){f.read((char*)&x,1);if(x)adj[i].set(j);else if(i!=j)no[i].push_back(j);}
 if(!f||N>SZ*64)return 3;
 int trials=stoi(argv[2]),steps=stoi(argv[3]),seed=stoi(argv[4]);goal=stoi(argv[5]);cap=stoull(argv[6]);
 #pragma omp parallel for schedule(dynamic)
 for(int r=0;r<trials;r++){
  mt19937 gen(seed+r*5153);vector<int>C(N),tab(N),loc;vector<uint8_t>sel(N);int best_local=0;
  auto put=[&](int i){sel[i]=1;loc.push_back(i);for(int j:no[i])C[j]++;};
  auto remove=[&](int i,int s){sel[i]=0;tab[i]=s+3+gen()%16;for(int j:no[i])C[j]--;};
  for(int s=0;s<steps;s++){
   int q=-1,score=100;
   for(int a=0;a<45;a++){
    int i=gen()%N;if(sel[i]||tab[i]>s)continue;
    int d=C[i];if(d<score){q=i;score=d;if(!score)break;}
   }
   if(q<0)continue;
   if(score>1 && gen()%14){
    for(int i=0;i<N;i++)if(!sel[i]&&tab[i]<=s&&C[i]<score){score=C[i];q=i;if(!score)break;}
    if(score>1&&gen()%4){int j=loc[gen()%loc.size()];remove(j,s);loc.erase(find(loc.begin(),loc.end(),j));continue;}
   }
   for(int i:no[q])if(sel[i])remove(i,s);
   loc.erase(remove_if(loc.begin(),loc.end(),[&](int i){return !sel[i];}),loc.end());put(q);
   if(int(loc.size())<=best_local)continue;best_local=loc.size();
   #pragma omp critical
   if(best_local>bestn){bestn=best_local;best=loc;cout<<"heuristic "<<bestn<<" trial "<<r<<" step "<<s<<endl;}
  }
 }
 if(cap>0 && bestn<goal){bits P;for(int i=0;i<N;i++)P.set(i);vector<int> path;expand(P,path);}
 ofstream o(argv[7]);for(int i:best)o<<i<<' ';o<<'\n';
 cout<<"best "<<bestn<<" nodes "<<nodes<<" stopped "<<done<<endl;
}
