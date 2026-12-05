#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using R=array<int16_t,24>;using M=uint32_t;using B=uint64_t;
struct Xrow {array<int16_t,27> v;int id;};
struct T {int cs,den,axis,sign,id;};
struct Shape {R mag;vector<M> g,phase;int kind;};
struct Result {array<int,28> a;};
int pack(M a,M s){int j=0,r=0;while(s){M v=s&-s;if(a&v)r|=1u<<j;s^=v;++j;}return r;}
M unpack(M a,M s){M x=0;while(s){M v=s&-s;if(a&1)x|=v;s^=v;a>>=1;}return x;}
int rootsqrt(int q){int a=sqrt(q);while((a+1)*(a+1)<=q)++a;while(a*a>q)--a;return a;}
int main(int argc,char**argv){
 if(argc!=4)return 2;ifstream in(argv[1],ios::binary);int d,N,C,n,nh,ng,part=stoi(argv[2]);
 for(auto*p:{&d,&N,&C,&n,&nh,&ng})in.read((char*)p,4);
 if(!in||part<0||part>2)return 2;vector<M>H(nh),G(ng);vector<int>ids(N);vector<Xrow> X(N);
 in.read((char*)H.data(),nh*4);in.read((char*)G.data(),ng*4);in.read((char*)ids.data(),N*4);
 for(int i=0;i<N;i++){in.read((char*)X[i].v.data(),54);X[i].id=ids[i];}if(!in)return 2;
 vector<T>TT;for(auto [m,q]:vector<pair<int,int>>{{5,1},{11,2},{39,7}})for(int j=0;j<d-24;j++)for(int s:{-1,1})TT.push_back({m,q,j,s,int(TT.size())});
 vector<array<int,3>> tail;vector<int>tid(N);for(int i=0;i<N;i++){
  const auto&x=X[i].v;array<int,3>t{x[24],x[25],x[26]};auto p=find(tail.begin(),tail.end(),t);tid[i]=p-tail.begin();if(p==tail.end())tail.push_back(t);
 }
 array<array<B,181>,128> bad{};if(tail.size()>128||TT.size()>=64)abort();
 vector<vector<int>> lim(tail.size(),vector<int>(TT.size()));vector<int> lmin(tail.size(),1000);
 for(int j=0;j<(int)tail.size();j++)for(auto t:TT){
  int lt=rootsqrt(32*(48*t.den*t.den+t.cs*t.cs))-t.sign*t.cs*tail[j][t.axis];int den=t.den;int q=lt/den;if(lt<0&&lt%den)--q;lim[j][t.id]=q;lmin[j]=min(lmin[j],q);
  for(int s=max(-90,q+1);s<=90;s++)bad[j][s+90]|=1ULL<<t.id;
 }
 vector<Shape> menu;
 auto make_even=[&](M support,M all,int parity){
  Shape p{};p.kind=0; bool has=__builtin_popcount(support)!=__builtin_popcount(all);
  for(int k=0;k<24;k++)p.mag[k]=(support>>k&1)?2:(all>>k&1)?4:0;
  vector<int> Q;for(M g:H)Q.push_back(pack(g,all));sort(Q.begin(),Q.end());Q.erase(unique(Q.begin(),Q.end()),Q.end());
  vector<char> seen(1<<__builtin_popcount(all));int mask=pack(support,all);
  for(int m=0;m<int(seen.size());m++)if(!seen[m]&&__builtin_parity(m&mask)==parity){p.g.push_back(unpack(m,all));for(int g:Q){if(__builtin_parity(g&mask))abort();seen[m^g]=1;}}
  for(int z:Q)p.phase.push_back(unpack(z,all));menu.push_back(move(p));
 };
 if(part==0)for(M w:G)if(__builtin_popcount(w)==8)for(int j=0;j<24;j++)if(!(w>>j&1))make_even(w,w|(1u<<j),1);
 if(part==1)for(M w:G)if(__builtin_popcount(w)==12)make_even(w,w,0);
 if(part==2){
  vector<char> seen(1<<24);vector<M> reps;
  for(M g:G)if(!seen[g]){reps.push_back(g);for(M h:H)seen[g^h]=1;}if(reps.size()*H.size()!=G.size())abort();
  for(int i=0;i<24;i++){
   Shape p{};p.kind=1;p.mag.fill(1);p.mag[i]=5;p.g=reps;p.phase=H;menu.push_back(move(p));
   for(int j=i+1;j<24;j++)for(int k=j+1;k<24;k++){
    Shape p{};p.kind=2;p.mag.fill(1);p.mag[i]=p.mag[j]=p.mag[k]=-3;p.g=reps;p.phase=H;menu.push_back(move(p));
   }
  }
 }
 cout<<d<<" part "<<part<<" shapes "<<menu.size()<<" core "<<C<<" others "<<n-C<<" old heads excluded "<<N-n<<" axial phases "<<TT.size()<<endl;
 const B full=(1ULL<<TT.size())-1;vector<vector<Result>> out(menu.size());long long reps=0,images=0,surv=0;vector<int64_t> slots(TT.size()),strict(TT.size());
 vector<int> order(C);iota(order.begin(),order.end(),0);
 // The strongest axial cut rows are encountered first. Only the ordering, not
 // the inclusion of stock, depends on this cheap, global heuristic.
 sort(order.begin(),order.end(),[&](int a,int b){return lmin[tid[a]]<lmin[tid[b]];});
 #pragma omp parallel for schedule(dynamic,2)
 for(int k=0;k<(int)menu.size();k++){
  auto&p=menu[k];long long base=0;R body;
  for(M g:p.g){
   for(int j=0;j<24;j++)body[j]=(g>>j&1)?-p.mag[j]:p.mag[j]; B live=full;
   for(int i:order){int b=0;const auto& y=X[i].v;
    #pragma omp simd reduction(+:b)
    for(int j=0;j<24;j++)b+=body[j]*y[j];
    const int a=tid[i];if(b>lmin[a]){if(b< -90||b>90)abort();live&=~bad[a][b+90];if(!live)break;}
   }
   if(!live)continue;base+=__builtin_popcountll(live);
   for(M h:p.phase){
    for(int j=0;j<24;j++)body[j]=((g^h)>>j&1)?-p.mag[j]:p.mag[j];B left=live;
    for(int i=C;i<n;i++){
     int b=0;const auto& y=X[i].v;
     #pragma omp simd reduction(+:b)
     for(int j=0;j<24;j++)b+=body[j]*y[j];
     int a=tid[i];if(b>lmin[a]){left&=~bad[a][b+90];if(!left)break;}
    }
    while(left){int t=__builtin_ctzll(left);left&=left-1;
     const auto u=TT[t];int off=0;
     for(int i=n;i<N;i++){
      const auto& y=X[i].v;if(y[24+u.axis]==8*u.sign)continue;int b=0;
      #pragma omp simd reduction(+:b)
      for(int j=0;j<24;j++)b+=body[j]*y[j];
      if(b>lim[tid[i]][t])++off;
     }
     Result r{};for(int j=0;j<24;j++)r.a[j]=body[j];r.a[24]=t;r.a[25]=off;r.a[26]=p.kind;r.a[27]=k;
     out[k].push_back(r);
    }
   }
  }
  #pragma omp critical
  {reps+=p.g.size();images+=p.g.size()*p.phase.size();surv+=base;}
 }
 ofstream f(argv[3],ios::binary);
 for(auto&z:out)for(auto&r:z){slots[r.a[24]]++;strict[r.a[24]]+=(r.a[25]==0);f.write((char*)r.a.data(),112);}
 cout<<"all bodies "<<images<<" representatives "<<reps<<" representative phases surviving "<<surv<<endl;
 for(auto&t:TT)cout<<t.id<<' '<<t.cs<<'/'<<t.den<<' '<<t.axis<<' '<<t.sign<<" candidates "<<slots[t.id]<<" strict other axes "<<strict[t.id]<<endl;
}
