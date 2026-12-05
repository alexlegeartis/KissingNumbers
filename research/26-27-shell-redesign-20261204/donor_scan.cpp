#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I=int16_t;
struct Pat {array<int,4> axis; array<int,4> delta; int n,kind;};
struct Rec {int g,p,t,k;array<int,12> ids;};
int main(int argc,char**argv){
 if(argc!=4)return 2;
 ifstream f(argv[1],ios::binary);int D,N,G;f.read((char*)&D,4);f.read((char*)&N,4);f.read((char*)&G,4);int K=D-24,max=stoi(argv[2]);if(!f||max<0||max>12)return 2;
 vector<int> ox(N);vector<I> X(N*D),sg(G*24);vector<int> old(G*24);
 f.read((char*)ox.data(),N*4);f.read((char*)X.data(),N*D*2);f.read((char*)old.data(),G*24*4);f.read((char*)sg.data(),G*24*2);if(!f)return 2;
 vector<Pat> P;for(int a=0;a<24;a++)for(int b=a+1;b<24;b++)P.push_back({{a,b},{-2,-2},2,0});
 for(int a=0;a<24;a++)for(int b=a+1;b<24;b++)for(int c=0;c<24;c++)if(c!=a&&c!=b)P.push_back({{a,b,c},{-1,-1,-2},3,1});
 if(K==3){
  for(int a=0;a<24;a++)for(int b=0;b<24;b++)if(a!=b)P.push_back({{a,b},{-1,-3},2,2});
  for(int a=0;a<24;a++)for(int b=a+1;b<24;b++)for(int c=b+1;c<24;c++)for(int d=c+1;d<24;d++)P.push_back({{a,b,c,d},{-1,-1,-1,-1},4,3});
 }
 int norm[]{8,10,6,12};vector<array<int,4>> tails;
 for(int k=0;k<4;k++)for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)for(int c=-4;c<=4;c++)if((K==3||c==0)&&a*a+b*b+c*c==norm[k])tails.push_back({a,b,c,k});
 cout<<"points "<<N<<" patterns "<<P.size()<<" tails "<<tails.size()<<endl;
 vector<vector<Rec>> results(G);int bins[4][13]{};long long trials[4]{};vector<int> tailDot(tails.size()*N),bestAbs(N);
 for(int i=0;i<N;i++){for(int k=0;k<24;k++)bestAbs[i]=std::max(bestAbs[i],abs(X[i*D+k]));for(int j=0;j<(int)tails.size();j++)for(int k=0;k<K;k++)tailDot[j*N+i]+=tails[j][k]*X[i*D+24+k];}
 #pragma omp parallel for schedule(dynamic,4)
 for(int g=0;g<G;g++){
  vector<int> b(N),rank(N);vector<I> y(N*24);auto*s=sg.data()+24*g;auto*o=old.data()+24*g;
  for(int i=0;i<N;i++)for(int k=0;k<24;k++){I v=s[k]*X[i*D+k];b[i]+=v;y[i*24+k]=v;}
  vector<pair<int,Rec>> avail[4];int locBins[4][13]{};
  for(int p=0;p<(int)P.size();p++){
   auto& pat=P[p];Rec r{g,p,0,0,{}};for(int k=0;k<pat.n;k++)if(o[pat.axis[k]]>=0)r.ids[r.k++]=o[pat.axis[k]];
   if(r.k<=max)avail[pat.kind].push_back({p,r});
  }
  for(int t=0;t<(int)tails.size();t++){
   int kind=tails[t][3];if(avail[kind].empty())continue;
   vector<int> all;for(int i=0;i<N;i++){rank[i]=b[i]+tailDot[t*N+i];if(rank[i]+4*bestAbs[i]>32)all.push_back(i);}
   sort(all.begin(),all.end(),[&](int i,int j){return rank[i]>rank[j];});
   for(auto [p,r]:avail[kind]){
    auto&pat=P[p];r.t=t;
    for(int i:all){
     auto*q=y.data()+i*24;int d=rank[i];for(int a=0;a<pat.n;a++)d+=q[pat.axis[a]]*pat.delta[a];
     if(d>32){if(r.k==max){++r.k;break;}r.ids[r.k++]=ox[i];}
    }
    if(r.k<=max){results[g].push_back(r);locBins[kind][r.k]++;}
   }
  }
  #pragma omp critical
  {for(int k=0;k<4;k++){trials[k]+=avail[k].size();for(int j=0;j<=max;j++)bins[k][j]+=locBins[k][j];}}
 }
 for(int k=0;k<4;k++){cout<<"kind "<<k<<" trials before tails "<<trials[k]<<" bins";for(int j=0;j<=max;j++)cout<<' '<<bins[k][j];cout<<endl;}
 ofstream out(argv[3],ios::binary);
 for(auto&rs:results)for(auto&r:rs){auto&pat=P[r.p];auto&tail=tails[r.t];array<int,41> row{};for(int j=0;j<24;j++)row[j]=sg[r.g*24+j];for(int j=0;j<pat.n;j++)row[pat.axis[j]]*=1+pat.delta[j];for(int j=0;j<K;j++)row[24+j]=tail[j];row[27]=r.k;row[28]=pat.kind;for(int j=0;j<r.k;j++)row[29+j]=r.ids[j];out.write((char*)row.data(),41*4);}
}
