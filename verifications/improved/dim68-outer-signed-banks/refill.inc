 // Refill the paid sparse supports pointwise. Adjacent paid supports use
 // the old shared guard values, exactly as with all retained sparse banks.
 vector<vector<V>> invariant(B.size());
 for(auto [ij,ab]:guards){
  auto [i,j]=ij;auto [a,b]=ab;
  invariant[i].push_back(a);invariant[j].push_back(b);
 }
 set<int> omitted=old_paid;
 omitted.insert(paid.begin(),paid.end());
 auto safe_atlas=[&](const Support& b){
  vector<unsigned char> safe(65536,1);
  unsigned nb=popcount(b.b);
  for(const auto& [v,p]:F){
   auto [h,g,t,q,f]=v;
   U I=HP[h]&b.b;int ov=popcount(I);
   if(ov+4<=12)continue;
   unsigned body=_pext_u64(I,b.b),overlap=body,ones=body,sn=0;
   int j=nb,total=ov;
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
   auto red=[&](unsigned u){
    for(int k=0;k<16;k++)if(ls[k]&&(u>>k&1))u^=ls[k];
    return u;
   };
   W mask=_pext_u64(I,HP[h]);
   auto put=[&](W a){return unsigned(_pdep_u64(_pext_u64(a,mask),body));};
   for(W x:(f?K0:K))if(unsigned y=red(put(x)))ls[countr_zero(y)]=y;
   unsigned value=red(sn^put(p));
   vector<unsigned> cancel={value};
   if(total>14)for(unsigned d=ones;d;d&=d-1)cancel.push_back(value^red(d&-d));
   sort(cancel.begin(),cancel.end());
   cancel.erase(unique(cancel.begin(),cancel.end()),cancel.end());
   for(unsigned u=0;u<65536;u++)if(safe[u]&&binary_search(cancel.begin(),cancel.end(),red(u&overlap)))safe[u]=0;
  }
  return safe;
 };
 int refill=0;
 for(int i:omitted){
  const auto& b=B[i];
  // The added six banks have zero tail. Never use an ambiguous
  // interface with them in the pointwise refill.
  if(any_of(new_supports.begin(),new_supports.end(),[&](U x){return popcount(x&b.b)>8;}))continue;
  const auto& z=forms[i];
  auto safe=safe_atlas(b);
  // Choose an entire canonical Hamming coset, then keep only its safe points.
  // Read its syndrome relative to the old literal translated chart. The
  // chart stays full rank, so each syndrome gives at most 2,048 points.
  assert(b.h.n==32);
  array<int,32> cost={};
  auto sym=[&](unsigned u){
   unsigned j=0;for(int e=0;e<5;e++)j|=(popcount(u&b.h.row[1u<<e])&1)<<e;
   return j;
  };
  array<int,32> reps;reps.fill(-1);
  for(unsigned u=0;u<65536;u++){
   if(popcount(u)&1)continue;
   if(any_of(invariant[i].begin(),invariant[i].end(),[&](V a){return popcount(a&u)&1;}))continue;
   reps[sym(u)]=u;
  }
  unsigned off=sym(z.offset);
  for(unsigned u=0;u<65536;u++)if(safe[u]){
   unsigned s=off^sym(u);
   if(reps[s]>=0)cost[s]++;
  }
  auto q=max_element(cost.begin(),cost.end());
  if(*q)cout<<"REFILL_BANK "<<i<<" "<<*q<<" "<<reps[q-cost.begin()]<<endl;
  refill+=*q;
 }
 cout<<"REFILL "<<refill<<" "<<(486115098+delta+2048*outer_count+refill)<<endl;
