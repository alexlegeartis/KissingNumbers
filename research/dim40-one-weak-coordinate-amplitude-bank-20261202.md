# 40D: varying the real amplitudes at one exceptional coordinate cannot save a single-octad bank

Start from the 1,139,120 stock before the independent 39-point central exchange, as in the [one-owner analysis](negative-results-20261130.md#40d-one-signed-smart-octad-cannot-fund-a-full-walsh-replacement). Use any one signed Smart octad for the common body of every candidate. Independently for every candidate choose an arbitrary real tail of squared norm 8 on the other 32 coordinates. Allow one common exceptional coordinate with no lower magnitude bound; on the other 31 require every candidate to have each magnitude strictly greater than $\sqrt2-1$. All signs are free; all magnitudes may vary. This entire class fails to exceed Carder's 1,139,175, irrespective of any existing rows that are deleted.

Suppose there are $m$ candidates. The common body makes all pairwise tail products nonpositive, hence $m\le64$. If $m\le56$, removing only the owner already caps the gain at 55. Otherwise, all thick sign patterns on the 31 regular coordinates are distinct: coinciding patterns contribute more than $31(\sqrt2-1)^2>4$ there, while the magnitude of the exceptional-coordinate product is less than $8-31(\sqrt2-1)^2<4$. Thus their binary affine span has dimension at least 6.

Examine every old octad whose support meets the owner in four positions and whose outside quartet avoids the exceptional coordinate. If a candidate's signs on the quartet complete the required old even parity, some old signed row matching the four common positions has dot strictly above $4+4(\sqrt2-1)=4\sqrt2$. A quartet that charges no deletion must therefore enforce one linear parity equation on all candidate sign patterns. All such incidence rows have rank at most $31-6=25$. In any independent set of incidence rows of rank $r$, at least $r-25$ must be charged. Use successive disjoint greedy bases, keeping multiplicities from distinct old supports. Across all $4267\cdot32=136544$ owner/exceptional-coordinate choices, the sum of those debits is at least nine. Therefore $m-1-9\le54$ even at $m=64$; no improvement.

This test is not an exclusion of arbitrary-amplitude tails with two or more exceptional positions, replacements with multiple owners, or the coupled central exchange. No record-table changes.

## Exact replay
Download the [Smart table](https://aeb.win.tue.nl/codes/cwc/d8/a40.8.8.4267H) to `smart`. SHA-256: `0566ebf4da8b4997c9a782ea537ba3f35125d9c53201fa0cd94551a803ac47e2`. The first replay line is the one-exception debit histogram; it starts at 9 with multiplicity 3. The total is checked below.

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
  for(int j=-1;j<40;j++){
   if(j>=0&&(b>>j&1))continue;
   auto p=q;
   if(j>=0){p.clear();for(auto v:q)if(!(v>>j&1))p.push_back(v);}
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
    if(r<=25)break;
    charge+=r-25;std::swap(p,rem);i++;
   }
   (j>=0?hist:hnone)[charge]++;
  }
 }
 long total=0;for(auto [r,n]:hist) total+=n;
 if(total!=136544||hist.begin()->first!=9||hist.begin()->second!=3)return 2;
 for(const auto *h:{&hist,&hr,&hnone}){for(auto [r,n]:*h)std::cout<<r<<':'<<n<<' ';std::cout<<'\n';}
}
```
