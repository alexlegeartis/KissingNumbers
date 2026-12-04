#define main carrier_subspace_main
#include "carrier.cpp"
#undef main
using H=__uint128_t;
int pc(H x){return popcount(U(x))+popcount(U(x>>64));}
int main(int argc,char**argv){
 vector<uint8_t>D(1<<20);ifstream f(argv[1],ios::binary);f.read((char*)D.data(),D.size());assert(f);
 vector<unsigned>P;ifstream g(argv[2]);for(unsigned x;g>>x;)P.push_back(x);assert(P.size()==80);
 int runs=stoi(argv[3]),cap=stoi(argv[4]);
 vector<H>M(D.size());vector<unsigned>E;
 array<int,81> count={};set<unsigned>S(P.begin(),P.end());
 for(unsigned x=0;x<D.size();x++){
  H m=0;for(int j=0;j<80;j++)if(D[x^P[j]]<16)m|=H(1)<<j;
  M[x]=m;
  if(!S.count(x)){count[pc(m)]++;if(pc(m)<=24)E.push_back(x);}
 }
 cout<<"price profile";for(int i=0;i<30;i++)cout<<" "<<i<<":"<<count[i];cout<<" total pool "<<E.size()<<endl;
 vector<unsigned>L;for(unsigned x:E)if(pc(M[x])<=14)L.push_back(x);
 if(L.empty())L=E;
 int best=80;
 #pragma omp parallel for schedule(dynamic)
 for(int trial=0;trial<runs;trial++){
  mt19937 gen(11567+trial*758259);
  unsigned a=L[gen()%L.size()];
  H cut=M[a];
  int target=13+trial%26;
  for(int rounds=0;pc(cut)<target&&rounds<12;rounds++){
   int u=-1,score=-1000;
   for(int j=0;j<80;j++){
    unsigned x=E[gen()%E.size()];
    int s=3*pc(cut&M[x])-2*pc(M[x]&~cut);
    if(!(M[x]&~cut)||D[a^x]<16||pc(cut|M[x])>target+3)continue;
    if(s>score)score=s,u=x;
   }
   if(u<0)break;
   cut|=M[u];
  }
  while(pc(cut)<target){cut|=H(1)<<(gen()%80);}
  vector<unsigned>A,keep;
  for(unsigned i=0;i<80;i++)if(cut>>i&1)A.push_back(P[i]);else keep.push_back(P[i]);
  for(unsigned x:E)if(!(M[x]&~cut))A.push_back(x);
  if(A.size()>5000||A.size()<=size_t(pc(cut)))continue;
  Q q{};q.n=A.size();q.d=(q.n+63)/64;q.target=84-keep.size();q.cap=cap;
  q.E.assign(q.n,vector<U>(q.d));
  for(int i=0;i<q.n;i++)for(int j=i+1;j<q.n;j++)if(D[A[i]^A[j]]>=16){q.E[i][j/64]|=U(1)<<(j%64);q.E[j][i/64]|=U(1)<<(i%64);}
  for(int i=0;i<pc(cut);i++)q.best.push_back(i);
  vector<U> pos(q.d,~U(0));if(q.n%64)pos.back()=(U(1)<<(q.n%64))-1;
  q.comb(move(pos));
  int found=q.best.size()+keep.size();
  #pragma omp critical
  if(found>best){best=found;cout<<"FOUND "<<best<<" trial "<<trial<<" graph "<<q.n<<" cut "<<pc(cut)<<" nodes "<<q.steps<<endl;
   cout<<"LABELS";for(unsigned x:keep)cout<<" "<<x;for(int i:q.best)cout<<" "<<A[i];cout<<endl;}
 }
 cout<<"BEST "<<best<<endl;
}
