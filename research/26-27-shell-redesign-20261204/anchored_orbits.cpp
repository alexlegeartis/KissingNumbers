#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;
using Mask=uint32_t;
struct Orbit {array<int,24> a;array<int,3> t,chi;Mask support;int kind;int phase=0;};
vector<Orbit> V;vector<Mask> golay;vector<int> marks;vector<array<uint8_t,4096>> minima[2];
int shortened=-1;array<uint8_t,4096> outsideMin;array<bool,4096> insidePossible{};Mask drop=0;int dropped=0;vector<int> octadPatterns;
vector<int> idx;int K,m,mode;
int pc(Mask x){return __builtin_popcount(x);}
int first(Mask x){return __builtin_ctz(x);}
int compress(Mask x,Mask s){int j=0,v=0;while(s){Mask t=s&(-s);if(t&x)v|=(1<<j);s^=t;++j;}return v;}
void prep(){
 vector<Mask> word;for(Mask v:golay){Mask s=0;for(int i=0;i<m;i++)if(v>>marks[i]&1)s|=(1u<<i);word.push_back(s);}
 idx.assign(1<<m,-1);
 for(Mask u=0;u<(1u<<m);u++){
  idx[u]=minima[0].size();array<uint8_t,4096> q[2];for(auto& r:q)r.fill(30);
  for(int j=0;j<(int)golay.size();j++){
   int phosphor=shortened<0?0:((word[j]>>shortened)&1);
   int s=compress(word[j],u); q[phosphor][s]=min(q[phosphor][s],(uint8_t)pc(golay[j]));
  }
  for(int f=0;f<2;f++)minima[f].push_back(q[f]);
 }
 outsideMin.fill(30);
 for(int j=0;j<(int)golay.size();j++){
  int t=pc(golay[j]),u=word[j];if(t>pc(u))outsideMin[u]=min(outsideMin[u],(uint8_t)t);
  if(t==pc(u))insidePossible[u]=true;
  if(t==8){if(drop && (u&drop)==drop)++dropped;else octadPatterns.push_back(u);}
 }
 sort(octadPatterns.begin(),octadPatterns.end());
 octadPatterns.erase(unique(octadPatterns.begin(),octadPatterns.end()),octadPatterns.end());
}
void append(const vector<pair<int,int>>&change,const array<int,3>&t,const array<int,3>&ch,int k){
 Orbit o; o.a.fill(1);o.support=0;o.t=t;o.chi=ch;o.kind=k;
 for(auto [i,b]:change){o.a[i]=b;o.support|=1u<<i;}
 for(int i=0;i<K;i++)if(o.t[i]==0||o.chi[i]==shortened)o.chi[i]=-1;
 V.push_back(o);
}
void build(){
 array<int,3> Z{};array<int,3> C{-1,-1,-1};
 for(int a=0;a<m;a++)append({{a,-3}},Z,C,0);
 int skeleton=V.size();
 vector<array<int,3>> axis[33];
 for(int x=-5;x<=5;x++)for(int y=-5;y<=5;y++)for(int z=-5;z<=5;z++){
  if(K==2&&z)continue;
  int t=x*x+y*y+z*z;if(t<=32 && t>0)axis[t].push_back({x,y,z});
 }
 long long bodies=0, screened=0; array<int,12> p{};
 auto rec=[&](auto&& self,int i,int norm,int sum,int big)->void{
  if(norm+(24-m)>32)return;
  if(i!=m){
   for(int a:{-3,-2,-1,0,1,2,3}){
    if(abs(a)+big>4)continue;
    p[i]=a;self(self,i+1,norm+a*a,sum+a,max(big,abs(a)));
   }
   return;
  }
  int tnorm=32-norm-(24-m);if(tnorm<=0||axis[tnorm].empty()||sum>m-4)return;
  ++screened;
  if(mode<2){
   int deficit=m-sum;if(deficit!=4)return;
   if(any_of(p.begin(),p.begin()+m,[](int a){return a>1;}))return;
  }
  // Price the entire retained even-sign bank on every octad.
  for(int s:octadPatterns){
   int q=8-pc(s),parity=0,low=pc(s)==8?4:1;
   Mask z=s;while(z){int i=first(z);z&=z-1; q+=abs(p[i]);parity^=(p[i]<0);low=min(low,abs(p[i]));}
   if(q-2*parity*low>8)return;
  }
  // Check unmarked long spikes against every Golay difference. If the
  // difference has a nonzero outside bit the adversary takes the spike there.
  int base=24-m+sum;
  for(int s=0;s<(1<<m);s++){
   int t=outsideMin[s];if(t>=30&&!insidePossible[s])continue;
   int h=0; Mask z=s;while(z){int i=first(z);z&=z-1;h+=p[i];}
   if(t<30&&base-2*(h+t-pc(s))+4>16)return;
   if(insidePossible[s]&&base-2*h-4>16)return;
  }
  // Weight >=1 on every original Golay character gives exact self-separation.
  // For a shortened zero the missing bit never distinguishes two orbit members.
  vector<int> erase;vector<pair<int,int>> change;
  for(int j=0;j<m;j++)if(p[j]!=1){change.emplace_back(j,p[j]);if(!p[j]&&j!=shortened)erase.push_back(j);}
  if((int)erase.size()>K)return;
  ++bodies;
  for(auto t:axis[tnorm]){
   vector<int> free; for(int j=0;j<K;j++)if(t[j])free.push_back(j);
   if(free.size()<erase.size())continue;
   auto ch=C;auto fill=[&](auto&& self,int pos,int used)->void{
    if(pos==(int)erase.size()){
     append(change,t,ch,1);
     if(mode==1 || mode==2){
      // Optional character on one otherwise-unused signed tail coordinate.
      for(int q:free)if(!((used>>q)&1))for(auto [z,_]:change)if(z!=shortened){
       auto ex=ch;ex[q]=z;append(change,t,ex,1);
      }
     }
     return;
    }
    for(auto q:free)if(!((used>>q)&1)){ch[q]=erase[pos];self(self,pos+1,used|(1<<q));ch[q]=-1;}
   };
   fill(fill,0,0);
  }
 };
 rec(rec,0,0,0,1);
 cout<<"screened bodies "<<screened<<" clear bodies "<<bodies<<" seed "<<skeleton<<endl;
 if(shortened>=0){
  int n=V.size();for(int j=0;j<n;j++){auto z=V[j];z.phase=1;V.push_back(z);}
  // Keep the 2m original state vertices first for clique lower bounds.
  vector<Orbit> ordered;
  for(int p=0;p<2;p++)for(int j=0;j<m;j++)ordered.push_back(V[p*n+j]);
  for(int p=0;p<2;p++)for(int j=m;j<n;j++)ordered.push_back(V[p*n+j]);
  V.swap(ordered);
 }
}
bool legal(const Orbit&a,const Orbit&b){
 // The three character differences have an image in a binary space of
 // dimension at most three. Golay projection onto <=6 bits is surjective.
 Mask U=a.support|b.support;int u[12],delta[12],n=0;int base=24;
 int qeff[12]{},t[3]{};int tabTail[8];
 while(U){auto q=U&(-U);U^=q;int i=first(q);u[n]=i;int d=a.a[i]*b.a[i]-1;delta[n]=d;base+=d;++n;}
 for(int j=0;j<K;j++)t[j]=a.t[j]*b.t[j];
 int variants=1;
 for(int i=0;i<n;i++){
  int d=0,z=0;for(int j=0;j<K;j++)if(t[j]){
   if((a.chi[j]==u[i])^(b.chi[j]==u[i]))d|=1<<j;
   if(b.chi[j]==u[i])z|=1<<j;
  }
  qeff[i]=z;
  if(d && u[i]!=shortened){int r=variants;while(r){int j=first(r);r&=r-1;variants |= 1<<(j^d);}}
 }
 int P=8;
 for(int j=0;j<P;j++){
  int z=variants,best=-32;while(z){int k=first(z)^j;z&=z-1;int val=0;for(int l=0;l<K;l++)val+=((k>>l)&1)?-t[l]:t[l];best=max(best,val);}
  tabTail[j]=best;
 }
 int phase=a.phase^b.phase;
 if(!phase&&base+tabTail[0]>16)return false;
 auto &limits=minima[phase][idx[a.support|b.support]];
 if(phase&&limits[0]<30&&base-2*limits[0]+tabTail[0]>16)return false;
 int ws=0,hs=0;
 for(int j=1;j<(1<<n);j++){
  int k=first(j);
  // Reflected Gray code enumerates one changed mark per step.
  int s=j^(j>>1); if(s>>k&1)ws+=delta[k];else ws-=delta[k]; hs^=qeff[k];
  if(limits[s]<30){int val=base-2*(limits[s]+ws)+tabTail[hs];if(val>16)return false;}
 }
 return true;
}
using Bits=vector<uint64_t>;
vector<Bits> E;int blocks,goal,bestN;long long nodes=0;vector<int> best;double seconds;chrono::steady_clock::time_point start;bool timed=false;
int get(const Bits&P){for(int k=0;k<blocks;k++)if(P[k])return k*64+__builtin_ctzll(P[k]);return -1;}
void erase(Bits&P,int j){P[j>>6]&=~(1ULL<<(j&63));}
void inter(Bits&a,const Bits&b){for(int k=0;k<blocks;k++)a[k]&=b[k];}
int count(const Bits&a){int n=0;for(auto u:a)n+=__builtin_popcountll(u);return n;}
void solve(Bits P,vector<int>&sel){
 if(timed||bestN>=goal)return;
 if((++nodes&32767)==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>seconds){timed=true;return;}
 if(sel.size()>size_t(bestN)){bestN=sel.size();best=sel;cout<<"best "<<bestN<<" after "<<nodes<<endl;}
 if((int)sel.size()+count(P)<=bestN)return;
 vector<int> order,col;Bits left=P;int c=0;
 for(int j=get(left);j>=0;j=get(left)){
  Bits can=left;++c;
  for(int v=get(can);v>=0;v=get(can)){
   order.push_back(v);col.push_back(c);erase(can,v);erase(left,v);for(int k=0;k<blocks;k++)can[k]&=~E[v][k];
  }
 }
 for(int p=int(order.size())-1;p>=0;p--){
  if((int)sel.size()+col[p]<=bestN||timed||bestN>=goal)return;
  int v=order[p];Bits Q=P;inter(Q,E[v]);sel.push_back(v);solve(move(Q),sel);sel.pop_back();erase(P,v);
 }
}
int main(int argc,char**argv){
 if(argc!=8 && argc!=9)return 2;if(argc==9)drop=stoul(argv[8]);shortened=stoi(argv[7]);ifstream in(argv[1]);K=stoi(argv[2]); mode=stoi(argv[3]);goal=stoi(argv[4]);seconds=stod(argv[5]);int n;in>>m;if(m>12||m<2||shortened>=m)return 2;marks.resize(m);for(int&i:marks)in>>i;in>>n;golay.resize(n);for(auto&j:golay)in>>j;
 prep();build();int N=V.size();blocks=(N+63)/64;E.assign(N,Bits(blocks));
 cout<<"marked "<<m<<" templates "<<N<<" tables "<<minima[0].size()<<" dropped octads "<<dropped<<endl;if(N>125000){cout<<"graph limit"<<endl;return 3;}
 #pragma omp parallel for schedule(dynamic,4)
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j&&legal(V[i],V[j]))E[i][j>>6]|=1ULL<<(j&63);
 long long sum=0; for(auto&p:E)sum+=count(p); cout<<"edges "<<sum/2<<endl;
 for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(((E[i][j>>6]>>(j&63))&1)!=((E[j][i>>6]>>(i&63))&1)){cerr<<"Asymmetric edge "<<i<<" "<<j<<endl;return 4;}
 bestN=m*(shortened>=0?2:1);best.resize(bestN);iota(best.begin(),best.end(),0);
 Bits P(blocks);for(int i=0;i<N;i++)P[i>>6]|=1ULL<<(i&63);
 // Repeatedly reduce vertices whose degree cannot improve the starting clique.
 for(;;){int change=0;for(int i=get(P),j=i;i>=0&&j<N;i=-1){for(int u=j;u<N;u++)if((P[u>>6]>>(u&63))&1){auto z=E[u];inter(z,P);if(count(z)<bestN){erase(P,u);++change;}}}if(!change)break;}
 cout<<"core "<<count(P)<<endl;
 start=chrono::steady_clock::now();vector<int> sel;
 // An improved clique contains a new donor.  Use the common signed tail
 // permutation and, for an index-two split, interchange the two Golay halves.
 for(int v=0;v<N && !timed && bestN<goal;v++){
  const auto &b=V[v];if(!b.kind||b.phase||!((P[v>>6]>>(v&63))&1))continue;
  bool canonical=true;
  for(int j=0;j<K;j++){
   if(b.t[j]<0||(j&&b.t[j]>b.t[j-1])||(j&&b.t[j]==b.t[j-1]&&b.chi[j]<b.chi[j-1])){canonical=false;break;}
  }
  if(!canonical)continue;
  auto Q=P;inter(Q,E[v]);sel={v};solve(move(Q),sel);
 }
 cout<<"final "<<bestN<<" nodes "<<nodes<<" timed "<<timed<<endl;
 ofstream out(argv[6]);out<<m<<' '<<bestN<<'\n';for(int a:marks)out<<a<<' ';out<<'\n';for(int j:best){auto &v=V[j];for(int c:v.a)out<<c<<' ';for(int x:v.t)out<<x<<' ';for(int x:v.chi)out<<x<<' ';out<<v.kind<<' '<<v.phase<<'\n';}
}
