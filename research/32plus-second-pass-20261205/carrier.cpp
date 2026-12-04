#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
struct Span {
 vector<unsigned> a={0},b;array<unsigned,20> e={};
 void add(unsigned x){
  for(int j=19;j>=0;j--)if(x>>j&1){if(!e[j]){e[j]=x;b.push_back(x);break;}x^=e[j];}
  assert(x);size_t n=a.size();for(size_t i=0;i<n;i++)a.push_back(a[i]^x);
 }
 unsigned rem(unsigned x)const{for(int j=19;j>=0;j--)if(e[j]&&(x>>j&1))x^=e[j];return x;}
 vector<unsigned> canon()const{auto q=e;for(int j=0;j<20;j++)if(q[j])for(int i=j+1;i<20;i++)if(q[i]>>j&1)q[i]^=q[j];vector<unsigned> r;for(unsigned x:q)if(x)r.push_back(x);return r;}
};
struct Q {
 int n,d,target,steps;vector<vector<U>> E;int cap;vector<int> best,cur;
 void comb(vector<U> P){
  if(steps++>=cap||best.size()>=size_t(target))return;
  vector<pair<int,int>> C;vector<U>B;
  int color=0;
  auto any=[](const vector<U>&p){for(U x:p)if(x)return true;return false;};
  while(any(P)){
   color++;B=P;
   for(int i=0;i<d;i++)while(B[i]){
    int j=countr_zero(B[i]),x=64*i+j;U bit=U(1)<<j;
    C.emplace_back(x,color);P[i]^=bit;B[i]^=bit;
    auto& Z=E[x];for(int k=i;k<d;k++)B[k]&=~Z[k];
   }
  }
  for(auto [x,c]:C)P[x/64]|=U(1)<<(x%64);
  for(auto p=C.rbegin();p!=C.rend();p++){
   auto [x,c]=*p;
   if(cur.size()+c<=best.size())return;
   cur.push_back(x);
   if(cur.size()>best.size())best=cur;
   if(best.size()>=size_t(target)){cur.pop_back();return;}
   auto&Z=E[x];int cnt=0;vector<U>V(d);
   for(int j=0;j<d;j++){V[j]=P[j]&Z[j];cnt+=popcount(V[j]);}
   if(cnt&&cnt+cur.size()>best.size())comb(move(V));
   cur.pop_back();
   P[x/64]&=~(U(1)<<(x%64));
   if(steps>=cap||best.size()>=size_t(target))return;
  }
 }
};
int main(int argc,char**argv){
 vector<uint8_t>D(1<<20);ifstream f(argv[1],ios::binary);f.read((char*)D.data(),D.size());assert(f);
 vector<unsigned>P;ifstream g(argv[2]);for(unsigned x;g>>x;)P.push_back(x);assert(P.size()==80);
 int rank=stoi(argv[3]),trials=stoi(argv[4]),cap=stoi(argv[5]);int aim=81/(1<<rank)+((81%(1<<rank))!=0);
 Span R;for(unsigned x:P)if(R.rem(x))R.add(x);assert(R.a.size()==256);
 set<unsigned>S(P.begin(),P.end());vector<unsigned>per;
 for(unsigned x:P)if(all_of(P.begin(),P.end(),[&](unsigned y){return S.count(x^y);}))per.push_back(x);
 assert(per.size()==16);
 set<vector<unsigned>> done;int global=0;
 #pragma omp parallel for schedule(dynamic)
 for(int trial=0;trial<trials;trial++){
  mt19937 gen(344656+951371*trial);
  Span V;
  for(;;){
   V=Span();
   int r=trial%5;
   while(int(V.b.size())<rank){
    unsigned x=0;
    for(int k=0;k<20000;k++){
     x=(r<2&&int(V.b.size())<rank-1)?per[gen()%per.size()]:(r%2?R.a[gen()%256]:(gen()&((1u<<20)-1)));
     if(V.rem(x)&&all_of(V.a.begin(),V.a.end(),[&](unsigned y){return D[x^y]>=16;}))break;
     x=0;
    }
    if(!x)break;
    V.add(x);
   }
   if(int(V.b.size())<rank)continue;
   auto r0=V.canon();
   bool unique=false;
   #pragma omp critical
   unique=done.insert(r0).second;
   if(unique)break;
  }
  vector<unsigned char> ok(D.size());
  vector<unsigned> E;
  for(unsigned x=0;x<D.size();x++){
   bool quotient=true;
   for(unsigned u:V.b)if(x>>(31-countl_zero(u))&1){quotient=false;break;}
   if(!quotient)continue;
   if(!x||!all_of(V.a.begin(),V.a.end(),[&](unsigned u){return D[x^u]>=16;}))continue;
   E.push_back(x);ok[x]=1;
  }
  if(E.size()<size_t(aim-1))continue;
  vector<int> degree(E.size());
  for(size_t a=0;a<E.size();a++)for(size_t b=a+1;b<E.size();b++)if(ok[E[a]^E[b]]){degree[a]++;degree[b]++;}
  vector<int> I(E.size());iota(I.begin(),I.end(),0);
  sort(I.begin(),I.end(),[&](int a,int b){return degree[a]>degree[b];});
  vector<unsigned>A;for(int j:I)A.push_back(E[j]);
  Q q{};q.n=A.size();q.d=(q.n+63)/64;q.target=aim-1;q.cap=cap;
  q.E.assign(q.n,vector<U>(q.d));
  for(int i=0;i<q.n;i++)for(int j=i+1;j<q.n;j++)if(ok[A[i]^A[j]]){q.E[i][j/64]|=U(1)<<(j%64);q.E[j][i/64]|=U(1)<<(i%64);}
  vector<U> pos(q.d,~U(0));if(q.n%64)pos.back()=(U(1)<<(q.n%64))-1;
  q.comb(move(pos));
  int found=(1+q.best.size())*(1<<rank);
  #pragma omp critical
  {
   if(found>global){
    global=found;
    cout<<"FOUND "<<found<<" trial "<<trial<<" graph "<<A.size()<<" nodes "<<q.steps<<" basis";
    for(unsigned t:V.b)cout<<" "<<t;
    cout<<" reps 0";for(int i:q.best)cout<<" "<<A[i];cout<<endl;
   }
   if(trial%200==0)cout<<"SCAN "<<trial<<" found "<<found<<" graph "<<A.size()<<" nodes "<<q.steps<<endl;
  }
 }
 cout<<"BEST "<<global<<endl;
}
