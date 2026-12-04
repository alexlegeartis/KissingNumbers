// Search signed, rational and quadratic donors jointly with their true blocker charges.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
using R=array<int,65>;

bool positive(int64_t a,int64_t b){
 if(!b)return a>0;
 if(b>0)return a>=0 || 2*b*b>a*a;
 return a>0 && a*a>2*b*b;
}
struct Problem{
 int d,n,m,k;
 vector<R> xyz;
 vector<vector<int>> cut,inv;
 bool allowed(int i,int j) const{
  const auto&a=xyz[i]; const auto&b=xyz[j];
  int64_t p=-64LL*a[62]*b[62],q=0;
  #pragma omp simd reduction(+:p,q)
  for(int z=0;z<31;z++){
   p+=1LL*a[z]*b[z]+2LL*a[31+z]*b[31+z];
   q+=1LL*a[31+z]*b[z]+1LL*a[z]*b[31+z];
  }
  return !positive(p,q);
 }
 bool read(const string&name){
  ifstream f(name,ios::binary);
  for(auto p:{&d,&n,&m,&k})f.read((char*)p,4);
  if(!f||n<0||m<0||k<0)return false;
  xyz.resize(n);cut.resize(n);inv.resize(m);
  f.read((char*)xyz.data(),sizeof(R)*n);
  for(int i=0;i<n;i++)for(int j=0;j<k;j++){
   int v;f.read((char*)&v,4);
   if(v<0)continue;
   if(v>=m)return false;
   cut[i].push_back(v);inv[v].push_back(i);
  }
  return bool(f);
 }
};

int main(int argc,char**argv){
 if(argc!=6)return 2;
 Problem g;if(!g.read(argv[1]))return 2;
 const int trials=stoi(argv[2]),nsteps=stoi(argv[3]),seed=stoi(argv[4]);
 cout<<g.d<<"D donors "<<g.n<<" paid rows "<<g.m<<endl;
 if(!g.n)return 0;
 int best=-1;
 #pragma omp parallel for schedule(dynamic,1)
 for(int trial=0;trial<trials;trial++){
  mt19937 gen(seed+trial*117797);
  vector<int> current, fee(g.m), paid, erase;
  vector<unsigned char> in(g.n);
  vector<int> place(g.m,-1);
  auto alter=[&](int owner,int v){
   if(!fee[owner] && v>0){place[owner]=paid.size();paid.push_back(owner);}
   if(fee[owner]==1 && v<0){const int j=place[owner];paid[j]=paid.back();place[paid[j]]=j;paid.pop_back();place[owner]=-1;}
   fee[owner]+=v;
  };
  const double heat0=(trial%7)*.15+.16;
  int score=0,local=-1,epoch=220000+(trial%5)*45000;
  for(int step=0;step<nsteps;step++){
   int a=gen()%g.n,b=-1;
   if(!paid.empty()&&(gen()%7)<3){
    const auto&L=g.inv[paid[gen()%paid.size()]];a=L[gen()%L.size()];
   }
   if(in[a])continue;
   if((gen()%4)!=0 && !g.cut[a].empty()){
    const auto&L=g.inv[g.cut[a][gen()%g.cut[a].size()]];
    for(int q=0;q<4;q++){
     int j=L[gen()%L.size()];if(j!=a&&!in[j]&&g.allowed(a,j)){b=j;break;}
    }
   }
   int inc=1+(b>=0);
   erase.clear();
   for(int i=0;i<int(current.size());i++){
    int j=current[i];if(!g.allowed(a,j)||(b>=0&&!g.allowed(b,j)))erase.push_back(i);
   }
   if(int(erase.size())>inc+9)continue;
   int old=paid.size();
   for(int j:g.cut[a])alter(j,1);
   if(b>=0)for(int j:g.cut[b])alter(j,1);
   for(int i:erase)for(int j:g.cut[current[i]])alter(j,-1);
   int delta=inc-int(erase.size())+old-int(paid.size());
   double frac=double(step%epoch)/epoch,heat=.055+heat0*(1-frac)*(1-frac)*(1-frac);
   if(delta>=0 || (gen()%1000000)<int(1000000*exp(delta/heat))){
    for(int i:erase)in[current[i]]=false;
    for(auto i=erase.rbegin();i!=erase.rend();i++){current[*i]=current.back();current.pop_back();}
    current.push_back(a);in[a]=true;if(b>=0){current.push_back(b);in[b]=true;}
    score+=delta;
    if(score>local){
     local=score;
     #pragma omp critical
     if(score>best){
      best=score;
      cout<<"gain "<<score<<" donors "<<current.size()<<" costs "<<paid.size()<<" trial "<<trial<<" step "<<step<<endl;
      ofstream f(argv[5]);for(int i:current)f<<i<<' ';f<<'\n';
     }
    }
   }else{
    for(int i:erase)for(int j:g.cut[current[i]])alter(j,1);
    if(b>=0)for(int j:g.cut[b])alter(j,-1);
    for(int j:g.cut[a])alter(j,-1);
   }
  }
 }
 cout<<"final gain "<<best<<endl;
}
