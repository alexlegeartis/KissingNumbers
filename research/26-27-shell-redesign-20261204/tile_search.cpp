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
using R=array<int16_t,16>;
struct Frame {vector<R> X;vector<int> best;int stock,n;};
inline int inner(const R&a,const R&b){int d=0;
 #pragma omp simd reduction(+:d)
 for(int i=0;i<16;i++)d+=a[i]*b[i];return d;}
int main(int argc,char**argv){
 if(argc!=6)return 2;ifstream f(argv[1],ios::binary);int d,N,old;f.read((char*)&d,4);f.read((char*)&N,4);f.read((char*)&old,4);vector<R>A(N);for(auto&q:A)f.read((char*)q.data(),32);if(!f)return 3;
 vector<int> best(old);iota(best.begin(),best.end(),0);int num=stoi(argv[2]),rounds=stoi(argv[3]),seed=stoi(argv[4]);
 #pragma omp parallel for schedule(dynamic,1)
 for(int s=0;s<num;s++){
  mt19937 gen(seed+s);vector<int> x;
  if(s%3==0){x.resize(old);iota(x.begin(),x.end(),0);}else if(s%3==1){x={int(gen()%N)};}else{
   #pragma omp critical
   x=best;
   if(s%2==0)shuffle(x.begin(),x.end(),gen);
   if(x.size()>6)x.resize(x.size()-(3+gen()%5));
  }
  for(int outer=0;outer<10;outer++){
   // On a failed anneal, restore an actual clique before using its size.
   for(;;){vector<int> degree(x.size());for(int i=0;i<(int)x.size();i++)for(int j=0;j<i;j++)if(inner(A[x[i]],A[x[j]])>4){degree[i]++;degree[j]++;}auto worst=max_element(degree.begin(),degree.end());if(worst==degree.end()||!*worst)break;x.erase(x.begin()+(worst-degree.begin()));}
   vector<int> cand;for(int z=0;z<N;z++){bool yes=true;for(int y:x)if(inner(A[z],A[y])>4){yes=false;break;}if(yes)cand.push_back(z);}
   while(!cand.empty()){
    int t=cand[gen()%cand.size()];x.push_back(t);
    cand.erase(remove_if(cand.begin(),cand.end(),[&](int j){return inner(A[t],A[j])>4;}),cand.end());
   }
   #pragma omp critical
   {if(x.size()>best.size()){
     best=x;cout<<"best "<<x.size()<<" worker "<<s<<" after "<<outer<<endl;
     ofstream o(argv[5]);for(int y:x){o<<y;for(int t:A[y])o<<' '<<t;o<<'\n';}
   }}
   x.push_back(gen()%N); vector<int> bad(x.size());int pos=-1;
   for(int it=0;it<rounds;it++){
    fill(bad.begin(),bad.end(),0);int E=0;
    for(int i=0;i<(int)x.size();i++)for(int j=0;j<i;j++){int b=inner(A[x[i]],A[x[j]])>4;bad[i]+=b;bad[j]+=b;E+=b;}
    if(!E)break;
    int r=gen()%(2*E),p=0;for(;r>=bad[p];p++)r-=bad[p];
    if(p==pos&&gen()%5<3)continue;
    int opt=x[p],c=bad[p]+1;
    if(it%13==0&&E>2)c+=2;
    for(int t=0;t<208;t++){
     int y=gen()%N;int cost=0;
     for(int j=0;j<(int)x.size()&&cost<c;j++)if(p!=j)cost+=inner(A[y],A[x[j]])>4;
     if(cost<c){opt=y;c=cost;if(!c)break;}
    }
    x[p]=opt;pos=p;
    if(it==rounds-1){int m=max_element(bad.begin(),bad.end())-bad.begin();x.erase(x.begin()+m);if(x.size()>8&&outer%2==0)x.erase(x.begin()+(gen()%x.size()));}
   }
  }
 }
}
