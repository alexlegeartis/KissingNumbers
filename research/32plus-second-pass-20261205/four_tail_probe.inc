 // Also try new four-tail supports, independent of the old bank phases.
 ifstream ff("four_tail_supports.txt");
 vector<U> four;
 int extra_four=0;
 uint64_t word_cap=0;
 for(U w;ff>>w;){
  assert(popcount(w)==12);
  for(U a:four)assert(popcount(a&w)+4<=8);
  four.push_back(w);
  bool ok=true;
  for(const auto& b:B)if(popcount(b.b&w)+popcount(b.t)>8){ok=false;break;}
  if(!ok||any_of(new_supports.begin(),new_supports.end(),[&](U a){return popcount(a&w)>8;}))continue;
  auto safe=safe_atlas(Support{w,15,Code()});
  vector<unsigned> yes;
  for(unsigned u=0;u<65536;u++)if(safe[u])yes.push_back(u);
  mt19937 gen(uint32_t(w)^uint32_t(w>>32));
  array<int,16> x;
  array<unsigned,4> best_rows{};
  int best=0,best_coset=-1;
  for(int t=0;t<40;t++){
   iota(x.begin(),x.end(),0);
   if(t)shuffle(x.begin(),x.end(),gen);
   array<unsigned,4> cols={};
   for(unsigned j=0;j<16;j++)for(int k=0;k<4;k++)if(j>>k&1)cols[k]|=1u<<x[j];
   array<int,32> hist={};
   for(unsigned u:yes){
    unsigned s=popcount(u)&1;
    for(int k=0;k<4;k++)s|=(popcount(u&cols[k])&1)<<(k+1);
    hist[s]++;
   }
   auto it=max_element(hist.begin(),hist.end());
   if(*it>best){best=*it;best_coset=it-hist.begin();best_rows=cols;}
  }
  if(best){
   extra_four+=best;word_cap++;
   cout<<"FOUR_BANK "<<w<<" "<<best<<" "<<best_coset;
   for(unsigned j:best_rows)cout<<" "<<j;
   cout<<endl;
  }
 }
 assert(ff.eof()&&four.size()==480);
 // Every norm-64 ordinary parent, weighted triple, or flat off-axis
 // donor clears every sign on these supports by magnitudes.
 for(int j=0;j<3;j++){
  I64 n=61*den*den;
  for(auto a:prof[j])n+=a*a;
  for(int m=0;m<8;m++){
   I64 s=12*den+abs(prof[j][3])+abs(prof[j][4]);
   for(int k=0;k<3;k++)if(m>>k&1)s+=abs(prof[j][k])-den;
   assert(4*s*s<=16*n);
  }
 }
 for(const auto& [v,t]:Dg){
  int dot=120,n=6400;
  for(int a:t){dot+=abs(a);n+=a*a;}
  assert(4*dot*dot<=16*n);
 }
 cout<<"FOUR "<<word_cap<<" "<<extra_four<<" "<<(486115098+delta+2048*outer_count+refill+extra_four)<<endl;
