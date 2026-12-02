# 40D: two exceptional tail coordinates do not save the one-octad bank

Extend the [one-exception gate](dim40-one-weak-coordinate-amplitude-bank-20261202.md) to two arbitrary common exceptional coordinates. Require all remaining 30 tail magnitudes to exceed $\sqrt2-1$, with every sign and amplitude otherwise free. Keep the same comparison against Carder, the prior 1,139,120 stock and the fixed signed body. Allow arbitrary deletions.

We only need $m\ge57$ candidates. The common body forces pairwise nonpositive tails, so $m\le64$. Split their Gram matrix into components of the graph of negative products. Components are orthogonal; each component has nullity at most one by applying Perron–Frobenius to a nonnegative irreducible shift, and a singular size-two component is an antipodal pair. Rank at most 32 requires at least $m-32$ singular components. If $a$ of them are pairs and $s$ are singular, $m\ge2a+3(s-a)$, hence $a\ge2m-96\ge18$.

Use only the at least 36 tails in these antipodal pairs. They have distinct sign patterns on the 30 thick coordinates: equal signs contribute more than $30(\sqrt2-1)^2>4$, whereas the product on both exceptional coordinates can have absolute value at most $8-30(\sqrt2-1)^2<4$ by Cauchy–Schwarz. Those sign patterns have affine dimension at least six. Therefore the rank of uncharged incidence quartets avoiding both exceptions is at most $30-6=24$.

The disjoint-basis method gives at least six charged supports for every owner/exception pair (21 choices attain six as a lower certificate). A charged quartet here is charged by an antipodal pair, so it removes two distinct signed rows on its old support: reversing four outside signs preserves the required parity, and both opposite patterns match the same inherited four signs. Thus the net gain is at most $64-1-2\cdot6=51$, less than 56. No statement about individually varying weak positions, more than two common exceptions, or multiple owners.

## Exact replay

Use the same pinned Smart table as in the one-exception gate, filename `smart`. The printed debit histogram ranges from 6 to 41.

```cpp
#include <bit>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using U=uint64_t;
int main(){
 std::ifstream f("smart"); std::string s; std::getline(f,s);
 std::vector<U> W; while(f>>s) W.push_back(std::stoull(s,nullptr,16));
 if(W.size()!=4267)return 1;
 std::map<int,long> hist, hr, hnone;
 for(U b:W){
  std::vector<U> q;for(U w:W)if(std::popcount(w&b)==4)q.push_back(w&~b);
  for(int j=0;j<40;j++)for(int k=j+1;k<40;k++){
   if((b>>j&1)||(b>>k&1))continue;
   auto p=q;
   if(j>=0){p.clear();for(auto v:q)if(!(v>>j&1)&&!(v>>k&1))p.push_back(v);}
   int charge=0,i=0;
   while(!p.empty()){
    int r=0;std::array<U,40> base{};std::vector<U> rem;
    for(U v:p){
     U u=v;
     while(u){
      int k=std::bit_width(u)-1;
      if(!base[k]){base[k]=u;r++;break;}
      u^=base[k];
     }
     if(!u)rem.push_back(v);
    }
    if(j>=0&&i==0)hr[r]++;
    if(r<=24)break;
    charge+=r-24;std::swap(p,rem);i++;
   }
   (j>=0?hist:hnone)[charge]++;
  }
 }
 long total=0;for(auto [r,n]:hist) total+=n;
 if(total!=2116432||hist.begin()->first!=6||hist.begin()->second!=21)return 2;
 for(const auto *h:{&hist,&hr,&hnone}){for(auto [r,n]:*h)std::cout<<r<<':'<<n<<' ';std::cout<<'\n';}
}
```
