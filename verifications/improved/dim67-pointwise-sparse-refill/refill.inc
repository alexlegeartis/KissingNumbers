
 // Replay literal selected translations and all atlas relative errors.
 const long long baseline=454682888;
 assert(454420744LL+delta==baseline);
 const vector<array<int,3>> witness={
  {330,1920,65535},{20743,1792,65535},{33009,1792,65535},{33675,1920,65535},
  {34391,2048,65278},{34533,1792,65535},{35014,1792,65535},{36283,2048,65272}
 };
 const set<int> omitted={330,20743,33009,33675,34391,34533,35014,36283};
 for(int x:old_paid)assert(omitted.count(x));
 for(int x:paid)assert(omitted.count(x));
 assert(omitted.size()==old_paid.size()+paid.size());
 auto project=[](unsigned u,U J,unsigned jt,const Support& b){
   unsigned low=_pext_u64(J,b.b);
   unsigned high=_pext_u64(jt,b.t);
   return unsigned(_pext_u64(u,low|(high<<popcount(b.b))));
 };
 vector<vector<unsigned>> selected;
 long long tally=0;
 for(auto [i,n,z]:witness){
  assert(omitted.count(i));
  const auto& b=B[i];const auto& ref=forms[i];unsigned nb=popcount(b.b);
  assert(b.t<8&&!(popcount(unsigned(z))&1)&&nb+popcount(b.t)==16);
  assert(b.h.n==32 && ref.zero.size()==11);
  // Preserve every dangerous old sparse-sparse interface in the literal inventory.
  for(int j=0;j<(int)B.size();j++){
   if(j==i||B[j].t>=8)continue;
   int overlap=popcount(b.b&B[j].b)+popcount(b.t&B[j].t);
   if(overlap<=8)continue;
   assert(overlap<=10);
   auto it=guards.find({max(i,j),min(i,j)});assert(it!=guards.end());
   unsigned guard=i>j?it->second.first:it->second.second;
   assert(popcount(guard)==8&&!(popcount(guard&unsigned(z))&1));
   assert(!shifts.count(j)||!(popcount((i>j?it->second.second:it->second.first)&shifts.at(j))&1));
  }
  vector<unsigned> words={ref.offset^unsigned(z)};
  for(unsigned a:ref.zero){
    auto last=words.size(); for(size_t k=0;k<last;k++)words.push_back(words[k]^a);
  }
  assert(words.size()==2048&&set<unsigned>(words.begin(),words.end()).size()==2048);
  for(unsigned u:words){
    assert((popcount(u)&1)==(popcount(ref.offset)&1));
    assert(!popcount(u^words.front())||popcount(u^words.front())>=4);
  }
  vector<unsigned char> safe(words.size(),1);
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
   W mask=_pext_u64(I,HP[h]);
   vector<unsigned char> bad(65536);
   for(W image:(f?KT:KH)){
    unsigned word=sn|unsigned(_pdep_u64(_pext_u64(p^image,mask),body));
    bad[word]=1;
    if(total>14)for(unsigned e=ones;e;e&=e-1)bad[word^(e&-e)]=1;
   }
   for(size_t k=0;k<words.size();k++)if(bad[words[k]&overlap])safe[k]=0;
  }
  vector<unsigned> survive;
  for(size_t k=0;k<words.size();k++)if(safe[k])survive.push_back(words[k]);
  assert(int(survive.size())==n);
  for(size_t j=0;j<selected.size();j++){
   const auto& d=B[witness[j][0]];
   U cm=b.b&d.b;unsigned ct=b.t&d.t;int ov=popcount(cm)+popcount(ct);
   if(ov<=8)continue;
   set<unsigned> a,c;
   for(unsigned u:survive)a.insert(project(u,cm,ct,b));
   for(unsigned u:selected[j])c.insert(project(u,cm,ct,d));
   for(unsigned u:a)for(unsigned w:c)assert(ov-2*popcount(u^w)<=8);
  }
  selected.push_back(move(survive));tally+=n;
  cout<<"REFILL_BANK "<<i<<" "<<n<<"\n";
 }
 cout<<"REFILL "<<tally<<" "<<baseline+tally<<"\n";
