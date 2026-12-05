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
using namespace std;
struct State{int c=0,w=0;array<int,22> data{};vector<uint8_t> forbid[2];};
vector<State> states;vector<int> le,seed,base;vector<uint8_t> Q;vector<vector<uint64_t>>bad;
int N,M,K,W,best=-1;vector<int> choice;
bool link(int i,int j){return (bad[i][j>>6]>>(j&63))&1;}
int gain(int s){return s<0?0:states[s].w;}
int main(int argc,char**argv){
 if(argc!=7)return 2;
 ifstream f(argv[1],ios::binary);for(auto p:{&N,&M,&K,&W})f.read((char*)p,4);
 const int T=stoi(argv[2]),steps=stoi(argv[3]),randomseed=stoi(argv[4]),warm=stoi(argv[5]);
 le.resize(N+1);seed.resize(N);Q.resize(N*N);base.resize(N,-1);states.resize(M);
 f.read((char*)le.data(),4*(N+1));f.read((char*)seed.data(),4*N);f.read((char*)Q.data(),N*N);
 for(int i=0;i<N;i++)for(int s=le[i];s<le[i+1];s++){
  auto&p=states[s];p.c=i;f.read((char*)p.data.data(),4*22);p.w=0;for(int u:p.data)if(u<K)p.w++;
  p.w-=16;if(p.w==0)base[i]=s;
 }
 vector<vector<uint8_t>> B(2,vector<uint8_t>(W*(K+1)));
 for(auto&i:B)f.read((char*)i.data(),W*K);
 if(!f)return 3;
 for(auto&s:states)for(int t=0;t<2;t++){
  auto&b=s.forbid[t];b.assign(W+1,0);
  for(auto u:s.data)if(u<K){auto*p=B[t].data()+W*u;for(int k=0;k<W;k++)b[k]|=p[k];}
 }
 const size_t words=(M+63)/64;bad.resize(M);
 #pragma omp parallel for schedule(dynamic,4)
 for(int i=0;i<M;i++){
  bad[i].assign(words,0);auto&s=states[i];
  if(s.w==0)continue;
  for(int j=0;j<M;j++){
   auto&t=states[j];if(s.c==t.c||t.w==0)continue;
   int cat=Q[s.c*N+t.c]==32;auto&b=s.forbid[cat];
   for(int u:t.data){if(u==K)break;if((b[u>>3]>>(u&7))&1){bad[i][j>>6]|=1ull<<(j&63);break;}}
  }
 }
 cout<<"graph built "<<M<<" states over "<<N<<" charts"<<endl;
 vector<int> warmstate(N,-1);if(warm){ifstream in(argv[6]);for(auto&j:warmstate)in>>j;if(!in)return 2;}
 for(int i=0;i<N;i++)if(seed[i]>=0)seed[i]+=le[i];
 vector<int> active;for(int c=0;c<N;c++)if(le[c]<le[c+1])active.push_back(c);
 #pragma omp parallel for schedule(dynamic,1)
 for(int rep=0;rep<T;rep++){
  mt19937 gen(randomseed+6523*rep);vector<int> s=warm&&rep%7!=0?warmstate:seed;int score=0;
  for(int i=0;i<N;i++)if(s[i]>=0){score+=gain(s[i]);for(int j=0;j<i;j++)if(s[j]>=0&&link(s[i],s[j]))abort();}
  int bk=-1;vector<int> tryc,drop,trial,pre;int period=20000+(rep%9)*5000;
  for(int k=0;k<=steps;k++){
   if(score>bk){bk=score;
    #pragma omp critical
    if(bk>best){best=bk;choice=s;cout<<"best "<<best<<" trial "<<rep<<" step "<<k<<endl;ofstream o(argv[6]);for(int c:s)o<<c<<' ';o<<'\n';}
   }
   int c=active[gen()%active.size()];int st=-1,pa=-1,change=-100000;
   double temp=(rep%4==0?.55:rep%4==1?1.4:rep%4==2?2.3:3.5)*pow(1.0-double(k%period)/period,2.4)+.07;
   if((gen()%7)==0){ // a coordinated pair with pooled deletions
    int b=active[gen()%active.size()];if(b==c)continue;
    for(int h=0;h<12;h++){
     int a0=le[c]+gen()%(le[c+1]-le[c]);int b0=le[b]+gen()%(le[b+1]-le[b]);
     if(link(a0,b0))continue;
     int d=gain(a0)+gain(b0)-gain(s[c])-gain(s[b]);trial.clear();
     for(int i:active)if(i!=c&&i!=b&&s[i]>=0&&(link(a0,s[i])||link(b0,s[i]))){d-=gain(s[i]);trial.push_back(i);}
     if(d>change){change=d;st=a0;pa=b0;drop=trial;}
    }
   }else{
    const int m=gen()%4==0?30:10;
    for(int h=0;h<m;h++){
     int a0=le[c]+gen()%(le[c+1]-le[c]);if(s[c]==a0)continue;
     int d=gain(a0)-gain(s[c]);trial.clear();
     for(int i:active)if(i!=c&&s[i]>=0&&link(a0,s[i])){d-=gain(s[i]);trial.push_back(i);}
     if(d>change){change=d;st=a0;drop=trial;}
    }
   }
   if(st<0||change==0&&gen()%2||change<0&&double(gen()%1000000)>1000000*exp(change/temp))continue;
   score+=change;for(int i:drop)s[i]=base[i];s[c]=st;if(pa>=0)s[states[pa].c]=pa;
  }
 }
 cout<<"done "<<best<<endl;
}
