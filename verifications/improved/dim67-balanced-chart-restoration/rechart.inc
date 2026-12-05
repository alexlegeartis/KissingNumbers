
 // Replay literal selected translations and all atlas relative errors.
 const long long baseline=454682888; // Expanded atlas before any pointwise refill.
 assert(454420744LL+delta==baseline);
 const vector<array<int,3>> witness={
  {330,2048,65535},{20743,2048,65535},{33009,2048,65535},{33675,2048,65535},
  {34391,2048,65278},{34533,2048,65535},{35014,2048,65535},{36283,2048,65272}
 };
 const map<int,array<unsigned,10>> new_checks={
  {330, {65535,0,14691,0,7890,0,38310,0,60962,1}},
  {20743, {65535,0,33975,0,52329,0,8571,0,18315,0}},
  {33009, {65535,0,29412,0,39573,0,15792,0,19623,0}},
  {33675, {65535,0,37686,0,54414,0,22890,0,43418,1}},
  {34533, {65535,0,22170,0,7026,0,25401,0,3135,0}},
  {35014, {65535,0,31506,0,60705,0,42390,0,49980,0}}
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
 long long tally=0, gross_add=0, gross_remove=0;
 const map<int,int> old_sizes={{330,1920},{20743,1792},{33009,1792},{33675,1920},{34391,2048},{34533,1792},{35014,1792},{36283,2048}};
 for(auto [i,n,z]:witness){
  assert(omitted.count(i));
  const auto& b=B[i];const auto& ref=forms[i];unsigned nb=popcount(b.b);
  assert(b.t<8&&!(popcount(unsigned(z))&1)&&nb+popcount(b.t)==16);
  assert(b.h.n==32 && ref.zero.size()==11);
  vector<unsigned> words;
  if(new_checks.count(i)){
   const auto& r=new_checks.at(i);Code chart;
   assert(r[0]==65535&&r[1]==unsigned(popcount(ref.offset)&1));
   chart.s=2*r[1];
   for(int j=1;j<5;j++)assert(chart.ins(r[2*j],r[2*j+1])==1);
   assert(chart.n==32);
   for(unsigned u=0;u<65536;u++){
    bool ok=true;for(int j=0;j<5;j++)ok &= (popcount(u&r[2*j])&1)==r[2*j+1];
    if(ok)words.push_back(u);
   }
  }else {
   words={ref.offset^unsigned(z)};
   for(unsigned a:ref.zero){
    const auto last=words.size();for(size_t k=0;k<last;k++)words.push_back(words[k]^a);
   }
  }
  // Preserve every dangerous old sparse-sparse interface in the literal inventory.
  for(int j=0;j<(int)B.size();j++){
   if(j==i||B[j].t>=8)continue;
   int overlap=popcount(b.b&B[j].b)+popcount(b.t&B[j].t);
   if(overlap<=8)continue;
   assert(overlap<=10);
   auto it=guards.find({max(i,j),min(i,j)});assert(it!=guards.end());
   unsigned guard=i>j?it->second.first:it->second.second;
   assert(popcount(guard)==8);
   for(unsigned a:words)assert(!(popcount((a^ref.offset)&guard)&1));
   assert(!shifts.count(j)||!(popcount((i>j?it->second.second:it->second.first)&shifts.at(j))&1));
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
  int common=0;
  for(unsigned x:survive){
   bool belongs=true;for(unsigned k=1;k<32;k*=2)
    belongs=belongs&&!(popcount((x^ref.offset^unsigned(z))&unsigned(b.h.row[k]))&1);
   common+=belongs;
  }
  assert(common<=old_sizes.at(i)&&common<=n);
  gross_remove+=old_sizes.at(i)-common;gross_add+=n-common;
  cout<<"RECHART_BANK "<<i<<" "<<old_sizes.at(i)<<" "<<n<<" "<<common<<"\n";
  selected.push_back(move(survive));tally+=n;
  cout<<"REFILL_BANK "<<i<<" "<<n<<"\n";
 }
 assert(tally==16384&&gross_add-gross_remove==tally-15104);
 cout<<"RECHART_TOTAL "<<tally<<" "<<baseline+tally<<" "<<gross_add<<" "<<gross_remove<<"\n";
