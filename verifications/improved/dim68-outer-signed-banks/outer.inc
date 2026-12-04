 // Additional zero-tail sparse sign banks. The rows below certify their
 // atlas guards independently of the frozen signed sparse stock.
 ifstream oo("outer_witness.txt");
 vector<U> new_supports;
 int outer_count;
 oo>>outer_count;assert(oo&&outer_count>0);
 for(int i=0;i<outer_count;i++){
  U w;unsigned rank_count,signs;
  oo>>w>>rank_count>>signs;
  assert(oo&&popcount(w)==16&&rank_count>=2&&rank_count<=32);
  Code chart;
  for(unsigned j=0;j<rank_count;j++){
   unsigned x,p;oo>>x>>p;
   assert(oo&&x<=65535&&p<=1);
   if(j==0)assert(!x&&!p);
   else if(j==1)assert(x==65535&&!p);
   else assert(chart.ins(V(x),p)>=0);
  }
  assert(chart.n==rank_count&&chart.s==signs);
  // All unweighted dense owners have even signs when restricted to w.
  for(U q:cb)assert(!(popcount(w&q)&1));
  for(unsigned g:C)assert(!(popcount(w&eval(g))&1));
  // Existing signed sparse points are unit on their supports. With a
  // zero-tail bank their common magnitude bound is the body intersection.
  for(size_t j=0;j<B.size();j++)if(!old_paid.count(j)&&!paid.count(j))
   assert(popcount(w&B[j].b)<=8);
  for(U z:new_supports)assert(popcount(w&z)<=8);
  new_supports.push_back(w);
  // Each norm-72 atlas ray has magnitude sqrt(2) on every common body
  // site. At overlap 14 one mismatch suffices; at overlap 16, enforce
  // an even mismatch count as well. Orthogonality to affine functions
  // ensures that intersections have even size in the first place.
  for(const auto& [v,p]:F){
   auto [h,g,t,q,f]=v;
   U I=w&HP[h];int m=popcount(I);
   if(m<=12)continue;
   assert(m==14||m==16);
   auto project=[&](V a){return W(_pext_u64(_pdep_u64(a,w),HP[h]));};
   if(m==16){
    W e=project(65535);
    for(W a:(f?K0:K))assert(!(popcount(a&e)&1));
    assert(!(popcount(e&p)&1));
   }
   bool separated=false;
   for(unsigned j=2;j<chart.n;j++){
    U z=_pdep_u64(chart.row[j],w);
    if((z&I)!=z)continue;
    W e=project(chart.row[j]);
    bool flat=true;
    for(W a:(f?K0:K))flat &= !(popcount(a&e)&1);
    separated |= flat&&((popcount(e&p)&1)!=((chart.s>>j)&1));
   }
   assert(separated);
  }
  chart.complete();
  int words=0;
  for(unsigned j=0;j<65536;j++){
   bool allowed=true;
   for(unsigned k=1;k<chart.n;k*=2)
    allowed &= (popcount(j&chart.row[k])&1)==((chart.s>>k)&1);
   words+=allowed;
  }
  assert(words==2048);
 }
 unsigned junk;assert(!(oo>>junk)&&oo.eof());
 // Against a weighted diagonal triple the raw dot is bounded by the
 // old zero-tail gate. If the large mark is present, even total parity
 // forces a mismatch against the one sign reversal. Check every mask.
 using I64=int64_t;
 constexpr I64 den=100000;
 constexpr I64 prof[3][5]={{-558229,105952,154047,40547,40547},
                          {160809,-557420,100000,40547,40547},
                          {103127,157232,-557870,-40547,-40547}};
 for(int j=0;j<3;j++){
  I64 n=61*den*den;
  for(auto a:prof[j])n+=a*a;
  for(int m=0;m<8;m++){
   I64 s=16*den-(m>>j&1)*2*den;
   for(int k=0;k<3;k++)if(m>>k&1)s+=abs(prof[j][k])-den;
   assert(4*s*s<=16*n);
  }
 }
 // Flat DG has ordinary magnitudes one, so its dot is at most 16,
 // and its squared norm is at least 64. Against four-site signs and
 // unit poles the counts of common coordinates suffice.
 assert(4*16*16<=16*64&&4*4*4<=16*4&&4<=16);
 cout<<"OUTER "<<outer_count<<" "<<(486115098+delta+2048*outer_count)<<endl;
