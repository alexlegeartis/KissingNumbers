#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
struct Cos{
 array<U,36> p={};vector<int> free;array<unsigned,36>S={};
 unsigned syn(U x)const{
  for(int j=35;j>=0;j--)if(p[j]&&(x>>j&1))x^=p[j];
  unsigned s=0;for(size_t i=0;i<free.size();i++)s|=((x>>free[i])&1)<<i;return s;
 }
 U word(unsigned y)const{U s=0;for(size_t i=0;i<free.size();i++)s|=U(y>>i&1)<<free[i];return s;}
 Cos(const vector<U>& C){
  for(U x:C){
   while(x){int j=63-countl_zero(x);if(!p[j]){p[j]=x;break;}x^=p[j];}
   assert(x);
  }
  for(int i=0;i<36;i++)if(!p[i])free.push_back(i);
  for(int i=0;i<36;i++)S[i]=syn(U(1)<<i);
 }
 vector<uint8_t> bfs() const{
  const int n=1<<free.size();
  vector<uint8_t> d(n,255);vector<unsigned> q(n);
  d[0]=0;
  unsigned r=1;
  for(unsigned j=0;j<r;j++){
   unsigned x=q[j];uint8_t y=d[x]+1;
   for(unsigned v:S)if(d[x^v]==255){d[x^v]=y;q[r++]=x^v;}
  }
  assert(r==unsigned(n));return d;
 }
};
int maxmatch(const int *edges,int n,vector<int>*cov=nullptr){
 array<int,12> m;m.fill(-1);
 auto aug=[&](auto&&self,int x,int&v)->bool{
  for(int e=edges[x]&~v;e;e&=e-1){int j=countr_zero(unsigned(e));if(v>>j&1)continue;v|=1<<j;
   if(m[j]<0||self(self,m[j],v)){m[j]=x;return true;}
  }return false;
 };
 int z=0,left=0;
 for(int i=0;i<n;i++){int v=0;if(aug(aug,i,v))z++;else left|=1<<i;}
 if(cov){
  left=0;for(int j=0;j<n;j++)if(m[j]>=0)left|=1<<m[j];left=((1<<n)-1)^left;
  int right=0;
  while(true){
   int r=right,l=left;
   for(int i=0;i<n;i++)if(left>>i&1)right|=edges[i];
   for(int j=0;j<n;j++)if((right>>j&1)&&m[j]>=0)left|=1<<m[j];
   if(r==right&&l==left)break;
  }
  for(int i=0;i<n;i++)if(left>>i&1)cov->push_back(i);
  for(int j=0;j<n;j++)if(!(right>>j&1))cov->push_back(n+j);
 }
 return z;
}
int main(int argc,char**argv){
 vector<U>K={22107734017,40657289218,44821725188,33731903496,63733579792,40410611744,58870480960,37175705728,26757562624,23359209984,63939019776,732710912,50480025600,43911241728,66115174400,14182383616};
 int dim=stoi(argv[1]);unsigned cap=stoi(argv[2]);unsigned seed=stoi(argv[3]);
 vector<U>P=dim==38?vector<U>{0,144977367,2282006927,2430449496ull}:vector<U>{0,10788069,2147489082,2158266847,134589843,144781686};
 if(dim==38)P[3]=P[1]^P[2];
 int n=2*P.size();
 vector<pair<int,int>> pq;
 for(int i=0;i<36;i++)for(int j=i+1;j<36;j++)pq.emplace_back(i,j);
 mt19937 gen(seed);shuffle(pq.begin(),pq.end(),gen);
 cap=min(cap,(unsigned)pq.size());atomic<int> ntest=0;
 int best=n;
 #pragma omp parallel for schedule(dynamic)
 for(size_t t=0;t<cap;t++){
  auto [i,j]=pq[t];U e=(U(1)<<i)|(U(1)<<j);
  auto odd=[&](U x){return popcount(x&e)&1;};
  U k=*find_if(K.begin(),K.end(),odd);assert(k);
  vector<U> J;for(U x:K)if(x!=k)J.push_back(odd(x)?x^k:x);
  Cos C(J);auto d=C.bfs();
  vector<U> A,F;
  for(U x:P){A.push_back(x);A.push_back(x^k);}
  for(U x:A)F.push_back(odd(x)?x^e:x);
  array<array<unsigned,12>,12>s={};
  array<array<int,12>,12>lim={};
  for(int p=0;p<n;p++)for(int q=0;q<n;q++){
   s[p][q]=C.syn(A[p]^F[q]);
   int u=p/2,v=q/2;
   lim[p][q]=u==v?10:(dim==38?((u^v)==3):((u^v)==1))?6:8;
  }
  int top=n,bad=0;
  for(unsigned x=0;x<d.size();x++){
   bool must=true;
   for(int p=0;p<n;p+=2){
    bool m=d[x^s[p][p]]<10&&d[x^s[p+1][p+1]]<10;
    bool a=d[x^s[p][p+1]]<10&&d[x^s[p+1][p]]<10;
    if(!m&&!a){must=false;break;}
   }
   if(must)continue;
   bad++;
   int E[12]={};
   for(int p=0;p<n;p++)for(int q=0;q<n;q++)if(d[x^s[p][q]]<lim[p][q])E[p]|=1<<q;
   int M=maxmatch(E,n),z=2*n-M;
   if(z>top){top=z;
    #pragma omp critical
    if(z>best){best=z;vector<int>I;maxmatch(E,n,&I);
     cout<<"GAIN "<<z<<" for "<<dim<<" on "<<i<<","<<j<<" reflection "<<C.word(x)<<" kernelparam "<<k<<" kept";
     for(int it:I)cout<<" "<<it;
     cout<<endl;
    }
   }
  }
  int k0=++ntest;
  #pragma omp critical
  if(k0%10==0||k0==int(cap))cout<<"scanned "<<k0<<" / "<<cap<<" rank 15 j radius "<<int(*max_element(d.begin(),d.end()))<<" tested "<<bad<<" potential "<<top<<endl;
 }
 cout<<"BEST "<<best<<endl;
}
