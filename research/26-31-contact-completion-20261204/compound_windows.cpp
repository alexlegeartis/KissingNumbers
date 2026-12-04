#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <vector>
using namespace std;
using R=array<int,65>;using Bit=uint64_t;
bool above(int64_t a,int64_t b){if(b==0)return a>0;if(b>0)return a>=0||2*b*b>a*a;return a>0&&a*a>2*b*b;}
bool allowed(const R&a,const R&b,int D){int64_t x=-64LL*a[62]*b[62],y=0;
 #pragma omp simd reduction(+:x,y)
 for(int i=0;i<31;i++){x+=1LL*a[i]*b[i]+2LL*a[31+i]*b[31+i];y+=1LL*a[i]*b[31+i]+1LL*a[31+i]*b[i];}
 return !above(x,y);
}
struct Find {using Bits=vector<Bit>; vector<Bits>E;vector<int>goal;int blocks,need;bool timed=false;long long nodes=0;
 int early(const Bits&x){for(int i=0;i<blocks;i++)if(x[i])return 64*i+__builtin_ctzll(x[i]);return -1;}
 void drop(Bits&b,int j){b[j>>6]&=~(1ULL<<(j&63));}
 bool search(Bits p,vector<int>&s){if(int(s.size())==need){goal=s;return true;}if(++nodes>70000){timed=true;return false;}
  vector<int>seq,col;auto left=p;int d=0;
  for(int j=early(left);j>=0;j=early(left)){auto cand=left;++d;
   for(int z=early(cand);z>=0;z=early(cand)){
    seq.push_back(z);col.push_back(d);drop(left,z);drop(cand,z);for(int i=0;i<blocks;i++)cand[i]&=~E[z][i];
   }
  }
  for(int j=seq.size()-1;j>=0;j--){if(int(s.size())+col[j]<need||timed)return false;int z=seq[j]; auto q=p;for(int i=0;i<blocks;i++)q[i]&=E[z][i];s.push_back(z);if(search(move(q),s))return true;s.pop_back();drop(p,z);}
  return false;
 }
 Find(const vector<int>&s,const vector<R>&v,int n,int d){need=n;blocks=(s.size()+63)/64;E.assign(s.size(),Bits(blocks));Bits p(blocks);for(int i=0;i<(int)s.size();i++){p[i>>6]|=1ULL<<(i&63);for(int j=0;j<i;j++)if(allowed(v[s[i]],v[s[j]],d)){E[i][j>>6]|=1ULL<<(j&63);E[j][i>>6]|=1ULL<<(i&63);}}vector<int>x;search(move(p),x);}
};
int main(int argc,char**argv){
 if(argc!=6 && argc!=7)return 2;
 ifstream in(argv[1],ios::binary);
 int D,N,M,K,lim=stoi(argv[2]),mode=stoi(argv[3]),seed=stoi(argv[4]);
 for(auto*p:{&D,&N,&M,&K})in.read((char*)p,4);
 vector<R>A(N);in.read((char*)A.data(),sizeof(R)*N);
 vector<vector<int>> cut(N),inv(M),test(M);
 int k;
 for(int j=0;j<N;j++){
  for(int i=0;i<K;i++){in.read((char*)&k,4);if(k>=0){cut[j].push_back(k);inv[k].push_back(j);}}
  sort(cut[j].begin(),cut[j].end());
 }
 if(!in)return 2;
 if(!N)return 0;
 vector<int> kinds[6];
 for(int j=0;j<N;j++){
  int t=A[j][63];if(t<0||t>=6)return 2;kinds[t].push_back(j);
  if(cut[j].empty()){ofstream f(argv[5]);f<<j<<'\n';cout<<"WIN one donor without blockers"<<endl;return 0;}
  int billed=*min_element(cut[j].begin(),cut[j].end(),[&](int a,int b){return inv[a].size()<inv[b].size();});
  test[billed].push_back(j);
 }
 vector<int> enabled;for(int j=0;j<6;j++)if(!kinds[j].empty())enabled.push_back(j);
 int win=0;uint64_t total=0,mixed=0,passed=0,timed=0,too_large=0;
 cout<<D<<"D donors "<<N<<" pay rows "<<M<<" max window "<<lim<<endl;
 #pragma omp parallel for schedule(dynamic,64)
 for(int h=0;h<mode;h++){
  int over;
  #pragma omp atomic read
  over=win;
  if(over)continue;
  mt19937 gen(seed+h*61);
  int family=argc==7?stoi(argv[6]):enabled[h%enabled.size()];
  const auto&t=kinds[family]; if(t.empty())continue;
  int j=t[gen()%t.size()];vector<int> W=cut[j];
  const int turns=4+gen()%22;
  for(int y=0;y<turns;y++){
   int root=W[gen()%W.size()];auto&L=inv[root];int best=-1;
   for(int z=0;z<5;z++){
    int v=L[gen()%L.size()];if(best<0||(A[v][63]!=A[j][63]&&A[best][63]==A[j][63]))best=v;
   }
   vector<int> C;set_union(W.begin(),W.end(),cut[best].begin(),cut[best].end(),back_inserter(C));
   if(int(C.size())<=lim)W=move(C);
  }
  vector<char> mark(M);for(int x:W)mark[x]=1;
  #pragma omp atomic
  total++;
  vector<int> q; int mask=0;
  for(int x:W)for(int z:test[x]){
   if(all_of(cut[z].begin(),cut[z].end(),[&](int u){return mark[u];})){q.push_back(z);mask|=1<<A[z][63];}
  }
  if(__builtin_popcount(mask)<2 && enabled.size()>1)continue;
  #pragma omp atomic
  mixed++;
  if(q.size()<=W.size())continue;
  if(q.size()>1800){
   #pragma omp atomic
   too_large++;
   continue;
  }
  #pragma omp atomic
  passed++;
  Find f(q,A,int(W.size())+1,D);
  if(f.timed){
   #pragma omp atomic
   timed++;
  }
  if(!f.goal.empty()){
   #pragma omp critical
   if(!win){
    ofstream ff(argv[5]);for(int x:f.goal)ff<<q[x]<<' ';ff<<'\n';
    cout<<"WIN "<<f.goal.size()<<" for "<<W.size()<<endl;
    #pragma omp atomic write
    win=1;
   }
  }
 }
 cout<<"windows "<<total<<" mixed "<<mixed<<" clique tests "<<passed<<" branch caps "<<timed<<" large skipped "<<too_large<<" win "<<win<<endl;
}
