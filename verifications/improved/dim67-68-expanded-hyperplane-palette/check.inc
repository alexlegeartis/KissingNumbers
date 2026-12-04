{
 constexpr bool dim68 = DIM == 68;
 constexpr int nt = dim68 ? 24 : 6;
 // Each atlas body has entries +/- sqrt(2), with a norm-eight 24-cell head.
 using W=uint32_t;
 auto mono=[](unsigned m){W w=0;for(unsigned i=0;i<32;i++)if((i&m)==m)w|=W(1)<<i;return w;};
 auto span=[](const vector<W>& b){
  vector<W> s={0};
  for(W g:b){size_t n=s.size();for(size_t i=0;i<n;i++)s.push_back(g^s[i]);}
  return s;
 };
 vector<W> qb,cb32,K={~W(0)};
 for(unsigned m=0;m<32;m++)(popcount(m)<=2?qb:cb32).push_back(mono(m));
 for(unsigned i=0;i<5;i++)K.push_back(mono(1u<<i));
 auto gf=[](unsigned a,unsigned b){
  unsigned r=0;
  for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&32)a^=37;}
  return r;
 };
 for(unsigned j=0;j<5;j++){
  W t=0;
  for(unsigned i=0;i<32;i++){
   unsigned x=gf(gf(gf(i,i),i),1u<<j),c=0;
   for(unsigned k=0;k<5;k++){c^=x;x=gf(x,x);}
   assert(c<=1);t|=c<<i;
  }
  K.push_back(t);
 }
 auto Q32=span(qb),X32=span(cb32),KH=span(K);
 auto K0=K;K0.pop_back();
 auto KT=span(K0);
 set<W> fk(KH.begin(),KH.end()),tk(KT.begin(),KT.end());
 assert(fk.size()==2048&&tk.size()==1024);
 for(W k:KH)assert(k==0||popcount(k)>=12);
 auto repr=[&](const set<W>& basis){
  vector<W> a;
  for(W q:Q32)
   if(none_of(a.begin(),a.end(),[&](W w){return basis.count(w^q);}))a.push_back(q);
  return a;
 };
 auto Pfull=repr(fk),Pthin=repr(tk);
 assert(Pfull.size()==32&&Pthin.size()==64);
 vector<array<int,4>> T;
 for(int i=0;i<4;i++)for(int s:{-2,2}){array<int,4>x={};x[i]=s;T.push_back(x);}
 for(int i=0;i<16;i++){array<int,4>x;for(int j=0;j<4;j++)x[j]=2*((i>>j)&1)-1;T.push_back(x);}
 auto dot=[](const auto& a,const auto& b){int x=0;for(int j=0;j<4;j++)x+=a[j]*b[j];return x;};
 for(size_t t=0;t<24;t++){
  assert(dot(T[t],T[t])==4);
  for(size_t j=0;j<t;j++)assert(dot(T[t],T[j])<=2);
 }
 vector<U> HP;
 vector<int> HC;
 ifstream geo("hyperplane_heads.txt");
 for(int m,k,g,a;geo>>m>>k>>g>>a;){
  U h=0;
  for(unsigned i=0;i<64;i++)if((popcount(i&unsigned(m))&1)==k)h|=U(1)<<i;
  assert(popcount(h)==32&&a==15);
  HP.push_back(h);HC.push_back(g);
 }
 assert(geo.eof()&&HP.size()==126);
 vector<U> marks(80);
 ifstream ms("triple_assignment.txt");int ng;ms>>ng;assert(ng==21);
 for(int j=0;j<ng;j++){
  int t,x,y,z;ms>>t>>x>>y>>z;
  assert(ms&&t>=0&&t<80&&!marks[t]);
  marks[t]=(U(1)<<x)|(U(1)<<y)|(U(1)<<z);
 }
 vector<pair<U,array<int,4>>> Dg;
 ifstream di("donors68.txt");
 for(int g;di>>g;){
  array<int,4>x;
  for(int& v:x)di>>v;
  assert(di);Dg.push_back({eval(g),x});
 }
 assert(di.eof()&&Dg.size()==(dim68?22:10));
 auto dg_safe=[&](int h,int g){
  W w=X32[g];
  array<bool,24> a;
  a.fill(true);
  for(auto [v,t]:Dg){
   int best=32;
   W z=w^_pext_u64(v,HP[h]);
   for(W q:Q32)best=min(best,popcount(W(q^z)));
   int n=6400+dot(t,t);
   for(size_t j=0;j<24;j++){
    int u=320-20*best+dot(T[j],t);
    a[j]=a[j]&&(u<=0||u*u<=9*n);
   }
  }
  return a;
 };
 using Frame=array<int,5>; // row, high phase, tail, quadratic index, kernel flag
 set<Frame> base,full;
 map<pair<int,int>,array<bool,24>> dg;
 for(int h:selected_heads){
  int g=dim68?(h==89?138:h==72||h==73?686:HC[h]):(h==38?4650:HC[h]);
  auto a=dg_safe(h,g);
  dg[{h,g}]=a;
  for(int i=0;i<nt;i++)if(a[i])base.insert({h,g,i,i,0});
 }
 assert(base.size()==(dim68?1058:264));full=base;
 ifstream wi("witness.txt");
 int na,nr,nd,ns;
 wi>>na>>nr>>nd>>ns;
 assert(wi&&na>=0&&nr>=0&&nd>=0&&ns>=0);
 for(int i=0;i<na+nr;i++){
  Frame w;for(int& x:w)wi>>x;
  auto [h,g,t,q,f]=w;
  assert(wi&&h>=0&&h<126&&g>=0&&g<65536&&t>=0&&t<nt&&f>=0&&f<=1&&q>=0&&q<(f?64:32));
  if(i<na)assert(full.insert(w).second);
  else{assert(base.count(w));assert(full.erase(w)==1);}
 }
 set<int> paid,old_paid=dim68?set<int>{3492,10263,10678,24486,25856,26583}:set<int>{34391,36283};
 for(int i=0;i<nd;i++){
  int b;wi>>b;
  assert(wi&&b>=0&&size_t(b)<B.size()&&!old_paid.count(b)&&paid.insert(b).second);
 }
 map<int,unsigned> shifts;
 for(int i=0;i<ns;i++){
  int bank;unsigned off;wi>>bank>>off;
  assert(wi&&bank>=0&&size_t(bank)<B.size()&&!paid.count(bank)&&!old_paid.count(bank));
  assert(off&&off<65536&&!(popcount(off)&1)&&shifts.emplace(bank,off).second);
 }
 int extra;assert(!(wi>>extra)&&wi.eof());
 for(auto [ij,ab]:guards){
  auto [i,j]=ij;auto [a,b]=ab;
  assert(!shifts.count(i)||!(popcount(shifts.at(i)&a)&1));
  assert(!shifts.count(j)||!(popcount(shifts.at(j)&b)&1));
 }

 for(auto [h,g,t,q,f]:full){
  auto key=make_pair(h,g);
  if(!dg.count(key))dg[key]=dg_safe(h,g);
  assert(dg[key][t]);
 }
 // Exhaustive coset test, including all weight-four representatives, not only a
 // nearest neighbour. The marked triple gates require that all of them avoid
 // the three marked coordinates of their particular mother.
 for(auto [key,safe]:dg){
  auto [h,g]=key;
  for(size_t j=0;j<C.size();j++){
   W v=X32[g]^_pext_u64(eval(C[j]),HP[h]), m=_pext_u64(marks[j],HP[h]);
   for(W q:Q32){
    W e=q^v;
    int d0=popcount(e);
    assert(d0>=4&&!(d0&1)&&(d0!=4||!(e&m)));
   }
  }
 }
 vector<pair<Frame,W>> F;
 int N=0;
 for(auto w:full){
  auto [h,g,t,q,f]=w;
  W p=X32[g]^(f?Pthin[q]:Pfull[q]);
  N+=(f?1024:2048);
  F.push_back({w,p});
 }
 // Affine 4-flat intersection. Any coordinate half is a 3-flat, which
 // annihilates all quadratics. The full flat does too.
 U half[6]={};
 for(unsigned i=0;i<64;i++)for(unsigned j=0;j<6;j++)if(i>>j&1)half[j]|=U(1)<<i;
 for(size_t i=0;i<F.size();i++)for(size_t j=0;j<i;j++){
  const auto [v,a]=F[i];const auto [w,b]=F[j];
  auto [h,g,t,q,f]=v;auto [k,l,s,r,e]=w;
  if(h==k){
   int bound=64+2*dot(T[t],T[s]);
   for(W u:(f&&e?KT:KH))assert(bound-4*popcount(W(u^a^b))<=36);
  }else if(t==s){
   U I=HP[h]&HP[k];
   if(!I)continue;
   assert(popcount(I)==16);
   auto parity=[&](U p){return (popcount(W(a&_pext_u64(p,HP[h])))^popcount(W(b&_pext_u64(p,HP[k]))))&1;};
   bool pass=parity(I);
   for(U p:half)pass=pass||parity(p&I);
   assert(pass);
  }
 }
 // The remaining old supports (unit poles and norm-four signed points)
 // are harmless by magnitudes. Two tail sites contribute at most two,
 // leaving at most two body sites, and the all-tail support at most four.
 assert(4*4*2<=72&&2*2*2<=36&&32+4<=36&&32-4+8<=36);
 for(auto& b:B)b.h.complete();
 struct Sparse {unsigned offset;vector<unsigned> zero;};
 vector<Sparse> forms;
 vector<V> translates(B.size());ifstream ts("trans.txt");
 for(int i,t;ts>>i>>t;){assert(i>=0&&size_t(i)<B.size());translates[i]=t;}
 assert(ts.eof()&&B.size()==68275);
 for(size_t i=0;i<B.size();i++){
  const Code& c=B[i].h;
  unsigned a[16]={}, rhs[16]={};
  for(unsigned j=1;j<c.n;j++){
   unsigned u=c.row[j],v=(c.s>>j)&1;
   while(u){
    int k=countr_zero(u);
    if(!a[k]){a[k]=u;rhs[k]=v;break;}
    u^=a[k];v^=rhs[k];
   }
   assert(u||!v);
  }
  auto lift=[&](unsigned x,bool base){
   for(int k=15;k>=0;k--)if(a[k]&&((popcount(x&a[k])&1)^(base?rhs[k]:0)))x^=1u<<k;
   return x;
  };
  Sparse f{lift(0,true)^translates[i],{}};
  for(int k=0;k<16;k++)if(!a[k])f.zero.push_back(lift(1u<<k,false));
  assert(f.zero.size()>=11);
  forms.push_back(move(f));
 }
 set<int> live_bad,old_bad;
 auto inspect=[&](const vector<pair<Frame,W>>& a,set<int>& bad){
  for(const auto& [v,p]:a){
   auto [h,g,t,q,f]=v;U hp=HP[h];
   for(size_t i=0;i<B.size();i++){
    const auto& b=B[i];
    if(b.t>=(1u<<(DIM-64)))continue;
    U I=b.b&hp;int ov=popcount(I);
    if(ov+4<=12||bad.count(i))continue;
    int nb=popcount(b.b),j=nb,total=ov;
    unsigned ovm=_pext_u64(I,b.b),overlap=ovm,ones=ovm,sn=0;
    for(int k=0;k<4;k++)if(b.t>>k&1){
     int x=T[t][k];
     if(x){
      total+=abs(x);overlap|=1u<<j;
      if(abs(x)==1)ones|=1u<<j;
      if(x<0)sn|=1u<<j;
     }
     j++;
    }
    assert(j==16&&total<=16);
    if(total<=12)continue;
    unsigned ls[16]={};
    auto reduce=[&](unsigned u){
     while(u){
      unsigned k=countr_zero(u);
      if(!ls[k])break;
      u^=ls[k];
     }
     return u;
    };
    auto add=[&](unsigned x){if(unsigned z=reduce(x))ls[countr_zero(z)]=z;};
    for(unsigned x:forms[i].zero)add(x&overlap);
    W mask=_pext_u64(I,hp);
    auto place=[&](W x){return unsigned(_pdep_u64(_pext_u64(x,mask),ovm));};
    for(W x:(f?K0:K))add(place(x));
    unsigned x=((forms[i].offset^sn)&overlap)^place(p);
    bool hit=!reduce(x);
    if(total>14)for(unsigned z=ones;z&&!hit;z&=z-1)hit=!reduce(x^(z&-z));
    if(hit)bad.insert(i);
   }
  }
 };
 vector<pair<Frame,W>> F0;
 for(auto v:base){auto [h,g,t,q,f]=v;F0.push_back({v,X32[g]^Pfull[q]});}
 inspect(F0,old_bad);
 assert(old_bad==old_paid);
 for(auto [i,shift]:shifts)forms[i].offset^=shift;
 inspect(F,live_bad);
 for(int i:old_paid)live_bad.erase(i);
 assert(live_bad==paid);
 int delta=N-int(2048*base.size()+2048*paid.size());
 assert(delta>0);
 cout<<"RESULT "<<na<<" "<<nr<<" "<<paid.size()<<" "<<shifts.size()<<" "<<delta<<" "<<(dim68?486115098:454420744)+delta<<endl;
}
