#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;
using R=array<int16_t,16>;
struct Edge{int other,delta;};
int main(int argc,char**argv){
 if(argc!=5)return 2;ifstream f(argv[1],ios::binary);int n,A,K,rounds=stoi(argv[2]),seed=stoi(argv[3]);array<int,12>I,J;array<uint32_t,2048>W;
 f.read((char*)&n,4);f.read((char*)&A,4);f.read((char*)&K,4);f.read((char*)I.data(),48);f.read((char*)J.data(),48);f.read((char*)W.data(),8192);
 vector<R>Z(n);for(auto&r:Z)f.read((char*)r.data(),32);vector<int>toll(n);f.read((char*)toll.data(),4*n);if(!f||any_of(toll.begin(),toll.end(),[](int j){return j!=0;}))return 3;
 vector<vector<array<int,2048>>> b(n,vector<array<int,2048>>(n));
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int h=0;h<2048;h++){
  int x=12;for(int a:J)if(W[h]>>a&1)x-=2;
  for(int k=0;k<12;k++)x+=(W[h]>>I[k]&1?-1:1)*Z[i][k]*Z[j][k];b[i][j][h]=x;
 }
 int N=2048*n,global=0;
 #pragma omp parallel for schedule(dynamic,1)
 for(int s=0;s<rounds;s++){
  mt19937 gen(seed+s);array<int,3> ch{};
  if(s<24){for(int k=0;k<K;k++)if((s>>k)&1){int q=I[(s/8+3*k+1)%12]; for(int p=0;p<11;p++)ch[k]|=((W[1<<p]>>q)&1)<<p;}}
  else for(int k=0;k<K;k++)ch[k]=(gen()&7)?gen()%2048:0;
  vector<vector<Edge>> E(n);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int h=0;h<2048;h++)if(i!=j||h){
   int x=b[i][j][h];for(int k=0;k<K;k++)x+=(__builtin_parity(h&ch[k])?-1:1)*Z[i][12+k]*Z[j][12+k];
   if(x>16)E[i].push_back({j,h});
  }
  vector<int> degree(N);vector<char> in(N);int count=0;
  auto alter=[&](int k,int dv){in[k]=dv==1;count+=dv;int a=k/2048,g=k&2047;for(auto[p,h]:E[a])degree[p*2048+(g^h)]+=dv;};
  vector<int> v(N);iota(v.begin(),v.end(),0);
  for(int i=0;i<100;i++){
   if(i%19==0&&i){for(int j=0;j<N;j++)if(in[j]&&(gen()%32)<13)alter(j,-1);}
   else if(i){
    int x=-1,k=0;do{x=gen()%N;k++;}while(!in[x]&&k<10000);
    if(in[x]){alter(x,-1);int a=x/2048,g=x&2047;for(auto[p,h]:E[a])if(gen()%8==0){auto z=p*2048+(g^h);if(!degree[z]&&!in[z])alter(z,1);}}
   }
   shuffle(v.begin(),v.end(),gen);
   for(int z:v)if(!in[z]&&!degree[z])alter(z,1);
   #pragma omp critical
   if(count>global){
    global=count;cout<<"best "<<count<<" iteration "<<s<<' '<<i<<endl;
    ofstream out(argv[4]);out<<K<<' '<<n<<' '<<count<<'\n';for(int k:ch)out<<k<<' ';out<<'\n';for(int z=0;z<N;z++)if(in[z])out<<(z/2048)<<' '<<(z%2048)<<'\n';
   }
  }
 }
}
