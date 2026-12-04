#define main carrier_subspace_main
#include "carrier.cpp"
#undef main
int main(int argc,char**argv){
 vector<uint8_t>D(1<<20);ifstream f(argv[1],ios::binary);f.read((char*)D.data(),D.size());assert(f);
 vector<unsigned>P;ifstream g(argv[2]);for(unsigned x;g>>x;)P.push_back(x);assert(P.size()==80);
 vector<unsigned> allowed;for(unsigned x=0;x<D.size();x++)if(D[x]>=16)allowed.push_back(x);
 set<unsigned>S(P.begin(),P.end());vector<unsigned>per;
 for(unsigned x:P)if(all_of(P.begin(),P.end(),[&](unsigned y){return S.count(x^y);}))per.push_back(x);
 assert(per.size()==16);
 map<unsigned,vector<unsigned>> groups;
 for(unsigned p:P){
  unsigned u=p;for(unsigned j:per)u=min(u,p^j);
  groups[u].push_back(p);
 }
 vector<vector<unsigned>>G;for(auto&[i,p]:groups){assert(p.size()==16);G.push_back(p);}
 assert(G.size()==5);
 int k=stoi(argv[3]),cap=stoi(argv[4]);
 #pragma omp parallel for schedule(dynamic)
 for(unsigned o=0;o<32;o++)if(popcount(o)==k){
  vector<unsigned>C,E;
  for(int j=0;j<5;j++)if(o>>j&1)C.insert(C.end(),G[j].begin(),G[j].end());
  for(unsigned e=0;e<D.size();e++)if(all_of(C.begin(),C.end(),[&](unsigned x){return D[x^e]>=16;}))E.push_back(e);
  {
   #pragma omp critical
   cout<<"POOL "<<o<<" "<<E.size()<<endl;
  }
  vector<int> degree(E.size());
  for(size_t a=0;a<E.size();a++)for(size_t b=a+1;b<E.size();b++)if(D[E[a]^E[b]]>=16){degree[a]++;degree[b]++;}
  vector<int>I(E.size());iota(I.begin(),I.end(),0);
  sort(I.begin(),I.end(),[&](int a,int b){return degree[a]>degree[b];});
  vector<unsigned>A;for(int j:I)A.push_back(E[j]);
  Q q{};q.n=A.size();q.d=(q.n+63)/64;q.target=81-16*k;q.cap=cap;
  q.E.assign(q.n,vector<U>(q.d));
  for(int i=0;i<q.n;i++)for(int j=i+1;j<q.n;j++)if(D[A[i]^A[j]]>=16){q.E[i][j/64]|=U(1)<<(j%64);q.E[j][i/64]|=U(1)<<(i%64);}
  vector<U> pos(q.d,~U(0));if(q.n%64)pos.back()=(U(1)<<(q.n%64))-1;
  q.comb(move(pos));
  #pragma omp critical
  {
   cout<<"SIZE "<<o<<" "<<q.best.size()+C.size()<<" graph "<<q.n<<" nodes "<<q.steps<<endl;
   if(q.best.size()+C.size()>80){
    cout<<"LABELS";for(unsigned x:C)cout<<" "<<x;for(int i:q.best)cout<<" "<<A[i];cout<<endl;
   }
  }
 }
}
