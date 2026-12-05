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
using R=array<int,60>;using Bit=uint64_t;
bool above(int64_t a,int64_t b){if(b==0)return a>0;if(b>0)return a>=0||2*b*b>a*a;return a>0&&a*a>2*b*b;}
bool allowed(const R&a,const R&b,int D){int64_t x=-64LL*a[54]*b[54],y=0;
 #pragma omp simd reduction(+:x,y)
 for(int i=0;i<27;i++){x+=1LL*a[i]*b[i]+2LL*a[27+i]*b[27+i];y+=1LL*a[i]*b[27+i]+1LL*a[27+i]*b[i];}
 return !above(x,y);
}
struct Find {using Bits=vector<Bit>; vector<Bits>E;vector<int>goal;int blocks,need;bool timed=false;long long nodes=0;
 int early(const Bits&x){for(int i=0;i<blocks;i++)if(x[i])return 64*i+__builtin_ctzll(x[i]);return -1;}
 void drop(Bits&b,int j){b[j>>6]&=~(1ULL<<(j&63));}
 bool search(Bits p,vector<int>&s){if(int(s.size())==need){goal=s;return true;}if(++nodes>150000){timed=true;return false;}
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
 if(argc!=6)return 2;ifstream in(argv[1],ios::binary);int D,M,N,K,lim=stoi(argv[2]),mode=stoi(argv[3]),seed=stoi(argv[4]);for(auto*p:{&D,&M,&N,&K})in.read((char*)p,4);
 vector<int> owner(M);in.read((char*)owner.data(),4*M);vector<R>A(N);for(auto&a:A)in.read((char*)a.data(),240); vector<vector<int>> cut(N);int a;
 for(auto&v:cut){for(int i=0;i<K;i++){in.read((char*)&a,4);if(a>=0)v.push_back(a);}std::sort(v.begin(),v.end());}if(!in)return 2;
 vector<vector<int>> unique, adj(M), windowOwner(M); map<vector<int>,int> check;for(auto&r:cut)if(!check.count(r)){int i=unique.size(); unique.push_back(r);check[r]=i;for(int u:r)windowOwner[u].push_back(i);}
 vector<int> deg(M);for(auto&r:cut)for(int z:r)deg[z]++;
 for(int j=0;j<N;j++){
  const auto&c=cut[j];if(c.empty()){cout<<"unpaid "<<A[j][55]<<endl;return 0;}
  int x=*min_element(c.begin(),c.end(),[&](int i,int j){return deg[i]<deg[j];});adj[x].push_back(j);
 }
 int win0=0;uint64_t total=0,passed=0,timed=0; int n0=unique.size();cout<<D<<" core donors "<<N<<" pay rows "<<M<<" distinct donor toll sets "<<n0<<" mode "<<mode<<endl;
 #pragma omp parallel for schedule(dynamic,8)
 for(int h=0;h<(mode==0?n0:mode);h++){
  mt19937 gen(seed+h);vector<vector<int>> cand;int id=h%n0;
  if(mode==0){const auto&u=unique[id];cand.push_back(u);for(int p:u)for(int j:windowOwner[p])if(j>id){auto&v=unique[j];if(*find_first_of(u.begin(),u.end(),v.begin(),v.end())!=p)continue;
    vector<int> z;set_union(u.begin(),u.end(),v.begin(),v.end(),back_inserter(z));if(int(z.size())<=lim)cand.push_back(move(z));
   }
  }else{
   vector<int>u=unique[gen()%n0];
   int d=1+gen()%7;for(int i=0;i<d;i++){
    int a=u[gen()%u.size()];auto& r=windowOwner[a];const auto& v=unique[r[gen()%r.size()]];vector<int> z;set_union(u.begin(),u.end(),v.begin(),v.end(),back_inserter(z));if(int(z.size())<=lim)u=move(z);
   }
   cand.push_back(move(u));
  }
  vector<char> marked(M);long long tests=0,done=0,slow=0;
  for(auto&c:cand){
   if((int)c.size()>lim)continue;
   int seen;
   #pragma omp atomic read
   seen=win0;
   if(seen)break;
   ++tests;for(auto j:c)marked[j]=1;vector<int> ok;
   for(int j:c)for(int q:adj[j]){bool y=true;for(int u:cut[q])if(!marked[u]){y=false;break;}if(y)ok.push_back(q);}
   for(int j:c)marked[j]=0;if(ok.size()<=c.size())continue;
   ++done;
   Find f(ok,A,int(c.size())+1,D);slow+=f.timed;
   if(!f.goal.empty()){
    #pragma omp critical
    if(!win0){
     #pragma omp atomic write
     win0=1;
     ofstream ff(argv[5]);for(auto x:c)ff<<owner[x]<<' ';ff<<'\n';for(auto x:f.goal)ff<<A[ok[x]][55]<<' ';ff<<'\n';cout<<"WIN "<<c.size()<<" for "<<f.goal.size()<<endl;
    }
   }
  }
  #pragma omp atomic
  total+=tests;
  #pragma omp atomic
  passed+=done;
  #pragma omp atomic
  timed+=slow;
 }
 cout<<"windows checked "<<total<<" clique tests "<<passed<<" branch caps "<<timed<<" win "<<win0<<endl;
}
