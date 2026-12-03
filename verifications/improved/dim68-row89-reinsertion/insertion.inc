 using W=uint32_t;
 auto mon=[](int i){W w=0;for(int k=0;k<32;k++)if((k&i)==i)w|=W(1)<<k;return w;};
 vector<W> qb,cb32;
 for(int i=0;i<32;i++)(popcount(unsigned(i))<=2?qb:cb32).push_back(mon(i));
 auto span=[](const vector<W>&bs){vector<W>A={0};for(auto b:bs){auto n=A.size();for(size_t j=0;j<n;j++)A.push_back(A[j]^b);}return A;};
 const auto Q32=span(qb),X32=span(cb32);
 auto gf=[](unsigned a,unsigned b){unsigned c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c;};
 vector<W> K={~W(0)};for(int i=0;i<5;i++)K.push_back(mon(1<<i));
 for(int i=0;i<5;i++){W w=0;for(unsigned x=0;x<32;x++){
   unsigned z=gf(gf(gf(x,x),x),1u<<i),t=0;
   for(int j=0;j<5;j++){t^=z;z=gf(z,z);}assert(t<=1);w|=t<<x;
 }K.push_back(w);}
 auto H=span(K);set<W> coset(H.begin(),H.end());
 vector<W> phases;for(W q:Q32){if(phases.size()==24)break;bool fresh=true;for(W a:phases)if(coset.count(a^q)){fresh=false;break;}if(fresh)phases.push_back(q);}
 assert(phases.size()==24);
 vector<array<int,4>> tails;
 for(int i=0;i<4;i++)for(int z:{-2,2}){array<int,4> h={};h[i]=z;tails.push_back(h);}
 for(int i=0;i<16;i++){array<int,4>h;for(int j=0;j<4;j++)h[j]=2*((i>>j)&1)-1;tails.push_back(h);}
 {
 // Independent angular witnesses for the changed 89th atlas plane.
 vector<U> marks(80);
 ifstream ms("triple_assignment.txt");int ng;ms>>ng;assert(ng==21);
 for(int j=0;j<ng;j++){int t,x,y,z;ms>>t>>x>>y>>z;assert(ms&&t>=0&&t<80&&!marks[t]);marks[t]=(U(1)<<x)|(U(1)<<y)|(U(1)<<z);}
 assert(selected_heads.count(89));
 U R=0;for(unsigned x=0;x<64;x++)if(popcount(x&45u)&1)R|=U(1)<<x;
 W old=X32[1607], nw=X32[138];assert(nw==0x88c04800u);
 int n4=0,n6=0,w4=0;
 for(size_t j=0;j<C.size();j++){
   W b=_pext_u64(eval(C[j]),R)^nw,M=_pext_u64(marks[j],R);int best=32;
   for(W w:Q32){W s=w^b;int d=popcount(s);assert(d>=4&&!(d&1));best=min(best,d);if(d==4){assert(!(s&M));w4++;}}
   n4+=best==4;n6+=best==6;
 }
 assert(n4==12&&n6==68&&w4==96);
 ifstream ds("donors68.txt");
 array<bool,24> omitted{};int n=0;
 for(unsigned l;ds>>l;){
   array<int,4> t{};for(int &x:t)ds>>x;assert(ds);
   W v=_pext_u64(eval(l),R);int a=32,b=32;for(W q:Q32){a=min(a,popcount(W(v^old^q)));b=min(b,popcount(W(v^nw^q)));}
   assert(b==6);int norm=6400;for(int x:t)norm+=x*x;
   for(size_t j=0;j<24;j++){
    int tu=0;for(int k=0;k<4;k++)tu+=t[k]*tails[j][k];
    int p=10*(32-2*b)+tu, w=10*(32-2*a)+tu;
    assert(p<=0||p*p<=9*norm);omitted[j]=omitted[j]||(w>0&&w*w>9*norm);
   }
   n++;
 }
 assert(ds.eof()&&n==22&&all_of(omitted.begin(),omitted.end(),[](bool x){return x;}));
 ifstream heads("hyperplane_heads.txt");
 int a=0, dis=0, overlap=0;
 for(int m,k,g,u;heads>>m>>k>>g>>u;a++){
   if(!selected_heads.count(a)||a==89)continue;
   U G=0;for(unsigned x=0;x<64;x++)if((popcount(x&unsigned(m))&1)==k)G|=U(1)<<x;
   U I=G&R;if(!I){dis++;continue;}
   assert(popcount(I)==16);overlap++;bool pass=false;
   auto f=[&](U J){
     W rp=_pext_u64(J,R),sg=_pext_u64(J,G);
     if((popcount(rp&nw)^popcount(sg&X32[g]))&1){for(W t:qb)assert(!(popcount(t&rp)&1)&&!(popcount(t&sg)&1));pass=true;}
   };
   f(I);for(unsigned j=0;j<6;j++){U J=0;for(U u=I;u;u&=u-1){int x=countr_zero(u);if(x&(1<<j))J|=U(1)<<x;}f(J);}
   assert(pass);
 }
 assert(heads.eof()&&a==126&&dis==1&&overlap==44);
 cout<<"GEOMETRY 80 dense; 96 marked minimum masks; 22 DG; 44 overlapping atlas; 24 old fibres absent"<<endl;
 }

 vector<V> translates(B.size());ifstream ts("trans.txt");for(int i,t;ts>>i>>t;){assert(i>=0&&size_t(i)<B.size());translates[i]=t;}
 assert(B.size()==68275);
 ifstream lf("hyperplane_heads.txt");int at=0;
 for(int m,k,g,a;lf>>m>>k>>g>>a;at++){
  if(at!=89&&!selected_heads.count(at))continue;
  if(at!=89&&at!=*selected_heads.begin())continue;
  if(at==89){assert(m==45&&k==1&&g==1607);g=138;assert(X32[g]==0x88c04800u);}
  U hyp=0;for(int i=0;i<64;i++)if((popcount(unsigned(i&m))&1)==k)hyp|=U(1)<<i;
  for(size_t bank=0;bank<B.size();bank++){
   auto &b=B[bank];U I=b.b&hyp;
   if(popcount(I)+4<=12)continue;
   unsigned nb=popcount(b.b);
   for(size_t tail=0;tail<24;tail++){
    auto ht=tails[tail];unsigned ip=_pext_u64(I,b.b), sn=0,ones=ip;
    int total=popcount(I);unsigned ix=nb;
    for(int j=0;j<4;j++)if((b.t>>j)&1){
      if(ht[j]){ip|=1u<<ix; total+=abs(ht[j]); if(abs(ht[j])==1)ones|=1u<<ix;if(ht[j]<0)sn|=1u<<ix;}ix++;
    }
    assert(ix==16&&total<=16);
    if(total<=12)continue;
    vector<tuple<unsigned,W,int>> rows;
    for(unsigned z=1;z<b.h.n;z++){
     unsigned h=b.h.row[z];if(h&~ip)continue;
     W bp=_pext_u64(_pdep_u64(h&((1u<<nb)-1u),b.b),hyp);
     bool use=true;for(W u:K)if(popcount(u&bp)&1){use=false;break;}
     if(use)rows.emplace_back(h,bp,((b.h.s>>z)&1)^(popcount(h&(translates[bank]^sn))&1));
    }
    for(size_t phase=tail;phase==tail;phase++){
     // Dual of the projected relative-sign space equals the intersection
     // of shortened sparse dual and the annihilator of the atlas sign code.
     unsigned bad=0;array<unsigned,16> images={}; unsigned nrow=0;
     for(auto [h,u,v]:rows){
      unsigned bit=1u<<nrow++;
      if(v^(popcount(u&(phases[phase]^X32[g]))&1))bad|=bit;
      for(unsigned j=h;j;j&=j-1)images[countr_zero(j)]|=bit;
     }
     // Scale the dot by sqrt(2). The bound is 12, and B<=16.
     // Only zero and possibly one unit disagreement can violate it.
     bool conflict=(bad==0);
     if(total>14)for(unsigned j=ones;j;j&=j-1)if(images[countr_zero(j)]==bad)conflict=true;
     if(conflict)cout<<"CLASH "<<at<<" "<<tail<<" "<<phase<<" "<<bank<<"\n";
    }
   }
  }
 }
