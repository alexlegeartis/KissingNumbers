#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
U mono(int m){U a=0;for(int x=0;x<64;x++)if((x&m)==m)a|=U(1)<<x;return a;}
int main(int argc,char**argv){
 vector<int> C,I(64,-1);vector<U>qb,M;
 for(int m=0;m<64;m++){
  if(popcount(unsigned(m))<=2)qb.push_back(mono(m));
  if(popcount(unsigned(m))==3){I[m]=C.size();C.push_back(m);M.push_back(mono(m));}
 }
 int N=1<<20;
 vector<unsigned>x(N),y(N);
 for(int j=0;j<20;j++){
  int a=C[j],r=((a<<1)&63)|(a>>5);
  unsigned v=(1u<<j)^((a&1)&&!(a&2)?1u<<I[a^3]:0u);
  for(unsigned k=0;k<1u<<j;k++){
   x[k+(1u<<j)]=x[k]^(1u<<I[r]);y[k+(1u<<j)]=y[k]^v;
  }
 }
 vector<U> Q={0};
 for(U q:qb){size_t n=Q.size();for(size_t i=0;i<n;i++)Q.push_back(Q[i]^q);}
 vector<unsigned char> D(N,255);vector<unsigned> W;
 for(int a=0;a<N;a++)if(D[a]==255){
  U z=0;for(unsigned r=a;r;r&=r-1)z^=M[countr_zero(r)];
  int d=64;for(U u:Q)d=min(d,popcount(u^z));
  W={unsigned(a)};D[a]=d;
  for(size_t j=0;j<W.size();j++)for(unsigned k:{x[W[j]],y[W[j]]})if(D[k]==255){D[k]=d;W.push_back(k);}
  cout<<a<<" "<<d<<" "<<W.size()<<endl;
 }
 ofstream f(argv[1],ios::binary);f.write((char*)D.data(),D.size());
}
