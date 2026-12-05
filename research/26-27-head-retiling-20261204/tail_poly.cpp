#include <algorithm>
#include <array>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using R=array<int16_t,27>;using M=uint32_t;using V=array<int,3>;
struct Sub {int a,b,c;V u,v,w;int den;};
int pack(M a,M s){int j=0,r=0;while(s){M v=s&-s;if(a&v)r|=1u<<j;s^=v;++j;}return r;}
V cross(const V&a,const V&b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
int dot(const V&a,const V&b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
int main(int argc,char**argv){
 if(argc!=5)return 2;ifstream in(argv[1],ios::binary);int d,n,core,nh,no,nt,mode=stoi(argv[2]),cut=stoi(argv[3]);for(auto*p:{&d,&n,&core,&nh,&no,&nt})in.read((char*)p,4);
 if(!in||cut<0)return 2;int K=d-24;
 vector<M>H(nh),O(no);vector<int>owner(n);vector<R>A(n);vector<array<int,4>> T(nt);
 in.read((char*)H.data(),nh*4);in.read((char*)O.data(),no*4);in.read((char*)owner.data(),n*4);
 for(auto &a:A)in.read((char*)a.data(),54);for(auto&t:T)in.read((char*)t.data(),16);if(!in)return 2;
 vector<V> Nt;vector<int>tid(n),idxold;
 for(int i=0;i<n;i++){
  const auto&x=A[i];V t{x[24]/4,x[25]/4,x[26]/4};if(dot(t,t)!=2)abort();
  int lead=0;while(!t[lead])++lead;if(t[lead]<0){tid[i]=-1;continue;}
  auto p=find(Nt.begin(),Nt.end(),t);tid[i]=p-Nt.begin();if(p==Nt.end())Nt.push_back(t);
 }
 const int m=Nt.size();if(m!=(K==2?2:6))abort();vector<Sub> S;
 if(K==2){V w{0,0,1};for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){
  int d=dot(Nt[a],cross(Nt[b],w));if(d)S.push_back({a,b,-1,cross(Nt[b],w),cross(w,Nt[a]),{},d});
 }}else for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){
  auto u=cross(Nt[b],Nt[c]);int d=dot(Nt[a],u);if(d)S.push_back({a,b,c,u,cross(Nt[c],Nt[a]),cross(Nt[a],Nt[b]),d});
 }
 auto radial=[&](const array<int,6>&B,V*vx,int*den){
  if(any_of(B.begin(),B.begin()+m,[](int a){return a>32;}))return 0;
  if(all_of(B.begin(),B.begin()+m,[](int a){return a>=16;}))return 0;
  array<int,6>L;for(int a=0;a<m;a++)L[a]=32-B[a];
  int flag=0;for(auto u:S)for(int z=0;z<(1<<K);z++){
    int a=(z&1)?-L[u.a]:L[u.a],b=(z&2)?-L[u.b]:L[u.b],c=K==3?((z&4)?-L[u.c]:L[u.c]):0;
    int d=abs(u.den);V p{};for(int j=0;j<K;j++)p[j]=u.u[j]*a+u.v[j]*b+u.w[j]*c;
    int nm=dot(p,p);if(nm<256*d*d)continue;if(nm==256*d*d&&count_if(p.begin(),p.end(),[](int a){return a!=0;})==1)continue;
    bool ok=true;for(int j=0;j<m;j++)if(abs(dot(p,Nt[j]))>L[j]*d){ok=false;break;}
    if(ok){*vx=p;*den=u.den;return (nm>256*d*d)?2:1;}
  }return 0;
 };
 cout<<"rows "<<n<<" invariant "<<core<<" tail constraints "<<m<<" vertex bases "<<S.size()<<endl;
 vector<vector<array<int,35>>> out(no);long long checks=0,images=0,surv=0;array<long long,3> bins{};
 #pragma omp parallel for schedule(dynamic,1)
 for(int h=0;h<no;h++){
  vector<int> idx;M s=((1u<<24)-1)^O[h];for(int j=0;j<24;j++)if(s>>j&1)idx.push_back(j);int ns=idx.size();if(ns!=16&&ns!=4&&ns!=1)abort();int amp=ns==16?1:ns==4?2:4;
  vector<int> Q;for(M g:H)Q.push_back(pack(g,s));sort(Q.begin(),Q.end());Q.erase(unique(Q.begin(),Q.end()),Q.end());
  vector<char> seen(1<<ns);vector<int> reps;
  for(int m=0;m<(1<<ns);m++)if((!mode||!__builtin_parity(m))&&!seen[m]){
   reps.push_back(m);for(int g:Q){if(mode&&__builtin_parity(g))abort();seen[m^g]=1;}
  }
  vector<array<int16_t,16>> P(n);vector<int> order, oldrank(n);
  for(int i=0;i<n;i++)if(tid[i]>=0){
   int z=0,m=0;for(int j=0;j<ns;j++){int t=A[i][idx[j]];P[i][j]=t;z+=t*t;m+=amp*abs(t);}
   if(i<core&&m>=16-cut)order.push_back(i); oldrank[i]=-z;
  }
  sort(order.begin(),order.end(),[&](int a,int b){return oldrank[a]<oldrank[b];});
  int stat=0;
  for(int f:reps){
   array<int16_t,16> x;for(int j=0;j<ns;j++)x[j]=f>>j&1?-amp:amp;
   array<int,6>B;B.fill(-128);int covered=0;
   for(int i:order){int b=0,a=tid[i];if(B[a]>=16&&cut==0)continue;const auto& y=P[i];
    #pragma omp simd reduction(+:b)
    for(int j=0;j<ns;j++)b+=x[j]*y[j];
    if(cut==0&&B[a]<16&&b>=16)++covered;
    B[a]=max(B[a],b);
    if(covered==m)break;
   }
   V p{};int d=1;if(!radial(B,&p,&d))continue;++stat;B.fill(-128);
   for(int code:Q){
    int z=f^code;for(int j=0;j<ns;j++)x[j]=z>>j&1?-amp:amp;
    for(int i=0;i<n;i++)if(tid[i]>=0){int b=0;const auto& y=P[i];
     #pragma omp simd reduction(+:b)
     for(int j=0;j<ns;j++)b+=x[j]*y[j];
     B[tid[i]]=max(B[tid[i]],b);
    }
    int c=radial(B,&p,&d);if(c){array<int,35> rr{};for(int j=0;j<ns;j++)rr[idx[j]]=x[j];
      for(int k=0;k<3;k++)rr[24+k]=p[k];rr[27]=d;rr[28]=c;copy(B.begin(),B.begin()+m,rr.begin()+29);out[h].push_back(rr);
    }
    // The full maxima above depend on the representative of the H-orbit,
    // not merely on the invariant core's common bound.
    B.fill(-128);
   }
  }
  #pragma omp critical
  {checks+=reps.size();surv+=stat;images+=reps.size()*Q.size();}
 }
 ofstream f(argv[4],ios::binary);
 for(auto& ls:out)for(auto&r:ls){bins[r[28]]++;f.write((char*)r.data(),140);}
 cout<<"all bodies "<<images<<" representative bodies "<<checks<<" representative exceptions "<<surv<<" full equal-norm nonaxes "<<bins[1]<<" full above-norm corners "<<bins[2]<<endl;
}
