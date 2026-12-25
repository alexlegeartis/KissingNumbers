// Exhaust the internally saturated four-pair model described in README.md.
// Build with g++ -O3 -std=c++20 check.cpp -o check
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

using Bits = unsigned;
using Boundary = array<uint32_t,6>;
using Counts = array<int,14>;
const array<Bits,14> planes = {0x17,0x2e,0x39,0x4b,0x5c,0x65,0x72,
                              0x8d,0x9a,0xa3,0xb4,0xc6,0xd1,0xe8};
void check(bool b) { if (!b) throw runtime_error("invariant failed"); }
vector<Bits> bits(Bits v) {
    vector<Bits> out;
    while (v) { out.push_back(v & -v); v &= v-1; }
    return out;
}
Bits expand(Bits x, Bits mask) {
    Bits out=0;
    while (mask) {
        if (x&1) out |= mask & -mask;
        mask &= mask-1;
        x >>= 1;
    }
    return out;
}
Bits compress(Bits x, Bits mask) {
    Bits out=0, b=1;
    while (mask) {
        if (x&(mask & -mask)) out |= b;
        mask &= mask-1;
        b <<= 1;
    }
    return out;
}
// Low nibble A, high nibble B. Swap labels 0 and 1 on reversed planes.
const array<Bits,6> pairs4={3,5,6,9,10,12};
const array<Bits,12> outer={0x53,0xa3,0x65,0x95,0x36,0xc6,
                             0x39,0xc9,0x6a,0x9a,0x5c,0xac};
Bits middle(int i) { return pairs4[i] | ((15^pairs4[i])<<4); }
bool reversed(int i) { return i!=0 && i!=1 && i!=4 && i!=5; }
Bits transpose01(Bits x) { return (x&~3u) | ((x&1)<<1) | ((x&2)>>1); }
Bits oriented(Bits x,int i) {
    return reversed(i) ? transpose01(x&15) | (transpose01(x>>4)<<4) : x;
}
Bits globalMask(Bits s,int i) {
    return expand(s&15, planes[i]) | (expand(s>>4, planes[i])<<8);
}
vector<Bits> supports(int i) {
    vector<Bits> v;
    for (int j=0;j<6;j++) v.push_back(middle(j));
    for (auto s:outer) v.push_back(oriented(s,i));
    sort(v.begin(),v.end(),[](int a,int b){
        return pair(a&15,a>>4)<pair(b&15,b>>4);
    });
    return v;
}
// One entry per signed boundary triple. The four triples on a label
// pair are ordered by the missing site, then by the three signs.
pair<int,uint32_t> mark(Bits triple,Bits h) {
    Bits pairMask=(triple|(triple>>4))&15;
    int j=find(pairs4.begin(),pairs4.end(),pairMask)-pairs4.begin();
    check(j<6);
    Bits mask=pairMask*17;
    int missing=popcount(mask & ((mask^triple)-1));
    return {j,1u<<(8*missing+compress(h,triple))};
}
struct Edge { int a,b; Bits support,left,right; };
vector<Edge> edges;
// For each of the 6 middle placements, precompute the uncovered signs
// on each incident triple. Adjacent middles must leave the same multiset
// of signs on their two shared sites.
struct Choice {
    array<vector<Bits>,12> holes;
    array<int,12> signature{};
};
vector<Choice> choices[6];
int chosen[6];
set<Boundary> tables[4];
void fillOuter(int e,Boundary state,int c) {
    if (e==12) { tables[c].insert(state); return; }
    auto [a,b,s,l,r]=edges[e];
    const auto &left=choices[a][chosen[a]].holes[e];
    auto right=choices[b][chosen[b]].holes[e];
    do {
        Boundary next=state;
        bool ok=true;
        for (int i=0;i<c && ok;i++) {
            if ((left[i]^right[i]) & l & r) { ok=false; break; }
            for (Bits bit:bits(l&r)) {
                auto [j,bm]=mark(s^bit,left[i]|right[i]);
                if (next[j]&bm) { ok=false; break; }
                next[j]|=bm;
            }
        }
        if (ok) fillOuter(e+1,next,c);
    } while (next_permutation(right.begin(),right.end()));
}
void fillMiddle(int depth,int c) {
    if (depth==6) { fillOuter(0,{},c); return; }
    for (int j=0;j<int(choices[depth].size());j++) {
        bool ok=true;
        for (int e=0;e<12;e++) {
            auto [a,b,s,l,r]=edges[e];
            if (b==depth && choices[a][chosen[a]].signature[e]!=choices[b][j].signature[e]) {
                ok=false; break;
            }
        }
        if (ok) { chosen[depth]=j; fillMiddle(depth+1,c); }
    }
}
void enumeratePlane(int c) {
    for (int i=0;i<6;i++) {
        choices[i].clear();
        for (Bits subset=1;subset<65536;subset++) {
            if (popcount(subset)!=8-c) continue;
            bool ok=true;
            for (int k=0;k<16;k++) if ((subset>>k)&1)
                for (int b:{1,2,4,8}) if ((subset>>(k^b))&1) ok=false;
            if (!ok) continue;
            Choice z;
            for (int e=0;e<12;e++) {
                auto [a,b,s,l,r]=edges[e];
                if (a!=i && b!=i) continue;
                Bits t=(a==i?l:r), seen=0;
                for (int k=0;k<16;k++) if ((subset>>k)&1)
                    seen|=1u<<compress(expand(k,middle(i)),t);
                check(popcount(seen)==8-c);
                for (int k=0;k<8;k++) if (!((seen>>k)&1)) {
                    Bits h=expand(k,t);
                    z.holes[e].push_back(h);
                    z.signature[e]+=1<<(3*compress(h,l&r));
                }
            }
            choices[i].push_back(z);
        }
    }
    fillMiddle(0,c);
    cout<<"c="<<c<<" boundary states "<<tables[c].size()<<endl;
}
void setup() {
    set<int> reached={0};
    for (auto s:outer) {
        vector<int> adj;
        for (int i=0;i<6;i++) if (popcount(middle(i)&s)==3) adj.push_back(i);
        check(adj.size()==2);
        int a=adj[0],b=adj[1];
        edges.push_back({a,b,s,s&middle(a),s&middle(b)});
    }
    for (int step=0;step<6;step++) for (auto &e:edges) {
        if (reached.count(e.a)) reached.insert(e.b);
        if (reached.count(e.b)) reached.insert(e.a);
    }
    check(reached.size()==6);
}
vector<Bits> labels;
array<array<int,3>,28> incident;
array<array<int,6>,14> pairIndex;
array<array<int,3>,28> side;
vector<Counts> symmetry;
Counts counts{};
int rawCases=0;
set<Counts> canonical;
void geometries() {
    set<Bits> all;
    map<Bits,int> triples;
    for (int i=0;i<14;i++) for (auto s:supports(i)) {
        auto x=globalMask(s,i);
        check(all.insert(x).second);
        for (Bits b:bits(x)) triples[x^b]++;
    }
    check(all.size()==252 && triples.size()==448);
    for (auto [x,n]:triples) {
        int distinct=popcount((x|(x>>8))&255);
        check(n==(distinct==3?2:3));
    }
    for (Bits x=1;x<256;x++) if (popcount(x)==2) labels.push_back(x);
    array<int,28> degree{};
    for (int i=0;i<14;i++) for (int j=0;j<6;j++) {
        auto t=expand(pairs4[j],planes[i]);
        int k=find(labels.begin(),labels.end(),t)-labels.begin();
        int slot=degree[k]++;
        check(slot<3);
        pairIndex[i][j]=k;
        incident[k][slot]=i;
        side[k][slot]=j;
    }
    for (int n:degree) check(n==3);
    array<int,8> p={0,1,2,3,4,5,6,7};
    do {
        auto perm=[&](Bits s) {
            Bits v=0;
            for (int j=0;j<8;j++) if ((s>>j)&1) v|=1u<<p[j];
            return v;
        };
        Counts act{};
        bool ok=true;
        for (int i=0;i<14;i++) {
            act[i]=find(planes.begin(),planes.end(),perm(planes[i]))-planes.begin();
            if (act[i]==14) { ok=false; break; }
        }
        if (!ok) continue;
        for (Bits x:all) if (!all.count(perm(x&255)|(perm(x>>8)<<8))) {
            ok=false; break;
        }
        if (ok) symmetry.push_back(act);
    } while (next_permutation(p.begin(),p.end()));
    cout<<"Permutations "<<symmetry.size()<<endl;
}
// Test the known feasible case independently. Digits 0 through 3 specify
// the two parities. 8 means even total parity, a dot means empty.
map<Bits,int> multiplicity;
void baseline() {
    const string rows[14]={
      "312332101101033320", "..8..8.8..8.8..8..", "003210032032321011",
      "..8.8..8..8..8.8..", "223310321210120122", "..8..8.8..8.8..8..",
      "201303032103323031", "023121101121121302", "..8.8..8..8..8.8..",
      "201323230210212031", "..8.8..8..8..8.8..", "223010303303010322",
      "..8.8..8..8..8.8..", "021123010121032213"};
    set<pair<Bits,Bits>> used;
    int total=0,inside=0;
    for (int i=0;i<14;i++) {
        int j=0;
        for (Bits s:supports(i)) {
            char type=rows[i].at(j++);
            if (type=='.') continue;
            Bits x=globalMask(s,i);
            for (Bits k=0;k<16;k++) {
                Bits h=expand(k,x);
                int tag=(popcount(h&255)%2)+2*(popcount(h>>8)%2);
                if (type=='8' ? popcount(h)%2!=0 : type!='0'+tag) continue;
                total++;
                multiplicity[x]++;
                for (Bits b:bits(x)) {
                    Bits t=x^b;
                    check(used.emplace(t,h&t).second);
                    inside+=popcount((t|(t>>8))&255)==3;
                }
            }
        }
    }
    check(total==864 && inside==2688);
    cout<<"Control "<<total<<" words, "<<inside<<" internal triples"<<endl;
}
void countCases(int d,int sum,array<int,28>& left) {
    if (d==14) {
        if (sum<=32) return;
        ++rawCases;
        Counts best=counts;
        for (auto &p:symmetry) {
            Counts t;
            for (int j=0;j<14;j++) t[j]=counts[p[j]];
            best=min(best,t);
        }
        canonical.insert(best);
        return;
    }
    int bound=0;
    for (int i=d;i<14;i++) {
        int cap=8;
        for (int j:pairIndex[i]) cap=min(cap,left[j]);
        bound+=cap;
    }
    if (bound+sum<=32) return;
    int spill=0;
    for (int k=0;k<28;k++) if (incident[k][2]<d) spill+=left[k];
    if (spill>28*8-33*6) return;
    int cap=8;
    for (int j:pairIndex[d]) cap=min(cap,left[j]);
    for (int k=0;k<=cap;k++) {
        counts[d]=k;
        for (int j:pairIndex[d]) left[j]-=k;
        countCases(d+1,sum+k,left);
        for (int j:pairIndex[d]) left[j]+=k;
    }
}
// Encode the four projections for each pair in one 32-bit mask.
// Change the order of local sites or flip selected signs.
Boundary transform(Boundary in,bool swap01,Bits flip) {
    Boundary out{};
    for (int j=0;j<6;j++) {
        Bits full=17*pairs4[j];
        Bits r=in[j];
        const auto site=bits(full);
        while (r) {
            int k=countr_zero(r);
            Bits t=full^site[k/8], h=expand(k%8,t);
            if (swap01) { t=oriented(t,2); h=oriented(h,2); }
            auto [u,b]=mark(t,h^(flip&t));
            out[u]|=b;
            r&=r-1;
        }
    }
    return out;
}
using Row=array<int,6>;
struct Domain {
    vector<Row> rows;
    array<vector<int>,8> flip;
};
Domain blocks[4][2];
map<Bits,int> id[4];
vector<Bits> values[4];
vector<array<int,3>> disjoint[4][4][4];
void prepare() {
    for (int c=0;c<=3;c++) {
        for (int rev=0;rev<2;rev++) {
            auto &q=blocks[c][rev];
            map<Boundary,int> pos;
            for (auto &s:tables[c]) {
                Boundary t=transform(s,rev,0);
                pos.emplace(t,q.rows.size());
                Row a;
                for (int i=0;i<6;i++) {
                    if (id[c].emplace(t[i],id[c].size()).second) values[c].push_back(t[i]);
                    a[i]=id[c].at(t[i]);
                    check(popcount(t[i])==4*c);
                }
                q.rows.push_back(a);
            }
            check(q.rows.size()==pos.size());
            for (auto &s:tables[c]) {
                Boundary t=transform(s,rev,0);
                for (int i=0;i<8;i++) q.flip[i].push_back(pos.at(transform(t,false,1u<<i)));
            }
        }
        check(values[c].size()<=512);
    }
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) {
        if (a+b+c>8) continue;
        auto &q=disjoint[a][b][c];
        for (auto x:values[a]) for (auto y:values[b]) if (!(x&y))
            for (auto z:values[c]) if (!((x|y)&z))
                q.push_back({id[a].at(x),id[b].at(y),id[c].at(z)});
    }
}
using State=array<vector<int>,14>;
using Support=array<array<bool,512>,3>;
long long nodes=0;
bool search(State &d,Bits fixed) {
    ++nodes;
    // Keep only boundary values extendible over each three-plane constraint.
    bool repeat=true;
    while (repeat) {
        repeat=false;
        for (int k=0;k<28;k++) {
            auto [a,b,c]=incident[k];
            const auto &opt=disjoint[counts[a]][counts[b]][counts[c]];
            Support present{},allowed{};
            for (int j=0;j<3;j++) {
                int i=incident[k][j];
                auto &q=blocks[counts[i]][reversed(i)].rows;
                for (int r:d[i]) present[j][q[r][side[k][j]]]=true;
            }
            for (auto t:opt) {
                if (present[0][t[0]] && present[1][t[1]] && present[2][t[2]])
                    for (int j=0;j<3;j++) allowed[j][t[j]]=true;
            }
            for (int j=0;j<3;j++) {
                int i=incident[k][j];
                auto &q=blocks[counts[i]][reversed(i)].rows;
                auto &v=d[i];
                auto end=remove_if(v.begin(),v.end(),[&](int r){
                    return !allowed[j][q[r][side[k][j]]];
                });
                if (end==v.begin()) return false;
                if (end!=v.end()) { v.erase(end,v.end()); repeat=true; }
            }
        }
    }
    int pick=-1;
    double best=1e10;
    for (int i=0;i<14;i++) if (d[i].size()>1) {
        int fresh=popcount(planes[i]&~fixed);
        double cost=d[i].size();
        for (int t=0;t<fresh;t++) cost/=3.5;
        if (counts[i]==3) cost/=5.5;
        if (cost<best) { best=cost; pick=i; }
    }
    if (pick<0) return true;
    const auto &q=blocks[counts[pick]][reversed(pick)];
    // Flips at labels absent from all earlier decisions preserve those decisions.
    Bits free=compress(planes[pick]&~fixed,planes[pick]);
    vector<bool> seen(q.rows.size());
    for (int r:d[pick]) if (!seen[r]) {
        vector<int> orbit{r};
        seen[r]=true;
        for (Bits bit:bits(17*free)) {
            int m=orbit.size();
            for (int h=0;h<m;h++) {
                int u=q.flip[countr_zero(bit)][orbit[h]];
                if (!seen[u]) { seen[u]=true; orbit.push_back(u); }
            }
        }
        State next=d;
        next[pick]={r};
        if (search(next,fixed|planes[pick])) return true;
    }
    return false;
}
// Second certificate. Allow arbitrary signed octads outside a retained
// family of full supports, keeping the forty stars and all surviving roots.
using Mask = uint64_t;
const Mask limit=1ULL<<40;
using Perm=array<int,8>;
const Perm mate={6,3,5,1,7,2,0,4};
const Perm generators[]={{0,5,4,2,3,7,6,1},{1,0,5,6,7,2,3,4}};
vector<Perm> group={{0,1,2,3,4,5,6,7}};
void generate() {
    for (size_t i=0;i<group.size();i++) for (auto g:generators) {
        Perm t;
        for (int j=0;j<8;j++) t[j]=g[group[i][j]];
        if (find(group.begin(),group.end(),t)==group.end()) group.push_back(t);
    }
    check(group.size()==24);
}
Mask rotateBlock(Mask x) { return ((x<<8)&(limit-1))|(x>>32); }
set<Mask> orbit(Mask s) {
    set<Mask> out;
    for (auto p:group) {
        Mask h=0;
        for (int j=0;j<40;j++) if ((s>>j)&1)
            h|=1ULL<<((j/8)*8+p[j%8]);
        for (int i=0;i<5;i++) { out.insert(h); h=rotateBlock(h); }
    }
    return out;
}
Mask leaves[40];
bool allowedByStars(Mask x,bool strict=true) {
    for (Mask t=x;t;t&=t-1) {
        int n=popcount(x&leaves[countr_zero(t)]);
        // Matching the centre and exactly three leaves is unavoidable.
        // Four leaves may admit a parity cancellation.
        if (n==3 || (strict && n==4)) return false;
    }
    return true;
}
void stars() {
    int removed=0;
    for (int i=0;i<40;i++) {
        for (int j=0;j<5;j++) if (i/8!=j)
            leaves[i]|=1ULL<<(8*j+mate[i%8]);
        check(popcount(leaves[i])==4);
        for (int j=0;j<i;j++) {
            int u=(leaves[i]>>j)&1, v=(leaves[j]>>i)&1;
            removed+=(u||v);
            check(2*(u+v)+popcount(leaves[j]&leaves[i])<=4);
        }
    }
    check(removed==80);
}
const Mask seeds[]={
    0x0000033903ULL, 0x0000054b05ULL, 0x00000a170aULL, 0x000303003aULL,
    0x000505004eULL, 0x000a0a001dULL, 0x0102046310ULL, 0x0102049c10ULL,
    0x0102084071ULL, 0x010208408eULL, 0x010210042dULL, 0x01021004d2ULL,
    0x0102208066ULL, 0x0102208099ULL, 0x01022d1004ULL, 0x0102406c08ULL,
    0x0102409308ULL, 0x0102d21004ULL, 0x0104207840ULL, 0x0104208740ULL,
    0x00000000ffULL, 0x0000001d1dULL, 0x0000001de2ULL, 0x0000002727ULL,
    0x00000027d8ULL, 0x0000170017ULL, 0x00001700e8ULL, 0x00002e002eULL,
    0x00002e00d1ULL, 0x0003052224ULL, 0x00030a8188ULL, 0x0003124150ULL,
    0x0003146088ULL, 0x0003484803ULL, 0x0003489024ULL, 0x0005062122ULL,
    0x00050c1118ULL, 0x00051228c0ULL, 0x0005210622ULL, 0x0005606005ULL,
    0x0005608218ULL, 0x000a098281ULL, 0x000a24240aULL, 0x000a245081ULL,
};
// The baseline has 3785 full supports outside the five paired families.
// The paired families contribute another 180 full and 720 half supports.
void control40() {
    set<Mask> full;
    for (Mask t:seeds) for (Mask x:orbit(t)) {
        check(popcount(x)==8 && allowedByStars(x));
        check(full.insert(x).second);
    }
    map<Mask,int> sample;
    for (auto [x,n]:multiplicity) {
        Mask t=(x&255)*0x1000001ULL+(x&65280)*257ULL;
        check(n==4 || n==8);
        for (int j=0;j<5;j++) {
            check(allowedByStars(t) && sample.emplace(t,n*16).second);
            t=rotateBlock(t);
        }
    }
    int singles=0, halves=0;
    for (auto [x,n]:sample) {
        if (n==128) { ++singles; check(full.erase(x)==1); }
        else ++halves;
        for (auto [y,m]:sample) {
            // Different rotations have different empty blocks.
            bool same=false;
            for (int j=0;j<5;j++) if (!(((x|y)>>(8*j))&255)) same=true;
            if (!same) check(popcount(x&y)<=4);
        }
    }
    check(full.size()==3785 && singles==180 && halves==720);
    for (auto x:full) {
        for (auto y:full) if (x<y) check(popcount(x&y)<=4);
        for (auto [y,n]:sample) check(popcount(x&y)<=4);
    }
    cout<<"Sparse control "<<(full.size()*128+5*864*16)<<" octad points, "
        <<40*16<<" stars, "<<(780-80)*4<<" roots"<<endl;
}
// Rank five-subsets by colex order. Precompute the 56 indices of a
// five-subset of eight so no hashing is needed in the exhaustive loop.
int choose[41][6];
vector<array<int,5>> subsets;
void ranks() {
    for (int i=0;i<=40;i++) {
        choose[i][0]=1;
        if (i) for (int j=1;j<=5;j++) choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
    }
    for (int t=0;t<256;t++) if (popcount(unsigned(t))==5) {
        array<int,5> s;
        int n=0;
        for (int j=0;j<8;j++) if ((t>>j)&1) s[n++]=j;
        subsets.push_back(s);
    }
    check(subsets.size()==56 && choose[40][5]==658008);
}
int rank5(Mask s) {
    int k=1, n=0;
    for (;s;s&=s-1) n+=choose[countr_zero(s)][k++];
    return n;
}
void cover(int select,int expected,bool strict=false) {
    vector<int> cost(choose[40][5]);
    int retained=0;
    for (int i=0;i<20;i++) if (i>=6 || (select>>i&1)) {
        for (Mask x:orbit(seeds[i])) {
            ++retained;
            for (Mask t=x;t;t=(t-1)&x) if (popcount(t)==5) cost[rank5(t)]=-1;
        }
    }
    check(retained==(strict?2040:2080));
    ifstream f("cover"+to_string(select)+".txt");
    check(bool(f));
    int weight=0,w;
    Mask rep;
    while (f>>hex>>rep>>dec>>w) {
        check(rep<limit && popcount(rep)==5 && w>0 && w<=24);
        for (Mask x:orbit(rep)) {
            int j=rank5(x);
            check(cost[j]==0);
            cost[j]=w;
            weight+=w;
        }
    }
    check(f.eof() && weight==24*(4325-retained));
    int n=0,available=0;
    for (Mask x=255;x<limit;) {
        ++n;
        Mask t=x;
        int idx[8];
        for (int j=0;j<8;j++) { idx[j]=countr_zero(t); t&=t-1; }
        int total=0;
        for (auto &s:subsets) {
            int k=idx[s[0]]+choose[idx[s[1]]][2]+choose[idx[s[2]]][3]
                +choose[idx[s[3]]][4]+choose[idx[s[4]]][5];
            if (cost[k]<0) { total=-1; break; }
            total+=cost[k];
        }
        if (total>=0 && allowedByStars(x,strict)) {
            check(total>=24);
            ++available;
        }
        // Next larger integer of the same population count.
        Mask b=x&-x, next=x+b;
        x=next|(((next^x)>>2)>>countr_zero(b));
    }
    check(n==76904685 && available==expected);
    cout<<"Cover "<<select<<", scanned "<<n<<", admissible "<<available
        <<", weight "<<weight<<"/24, octad bound "<<128*(retained+weight/24)<<endl;
}

int main() {
    ios::sync_with_stdio(false);
    setup();
    geometries();
    baseline();
    generate();
    stars();
    control40();
    ranks();
    cover(15,11745);
    cover(29,11605);
    cover(30,10825);
    cover(43,12085);
    cover(57,13905);
    cover(58,13885);
    cover(11,14385,true);
    cover(26,15625,true);
    array<int,28> left;
    left.fill(8);
    countCases(0,0,left);
    cout<<"Improving count vectors "<<rawCases<<", orbits "<<canonical.size()<<endl;
    check(rawCases==5790 && canonical.size()==55);
    for (int c=0;c<4;c++) enumeratePlane(c);
    prepare();
    int solved=0;
    for (auto &v:canonical) {
        counts=v;
        State d;
        for (int j=0;j<14;j++) {
            check(counts[j]<=3);
            d[j].resize(blocks[counts[j]][reversed(j)].rows.size());
            iota(d[j].begin(),d[j].end(),0);
        }
        if (search(d,0)) {
            cout<<"Larger solution found for";
            for (int t:counts) cout<<" "<<t;
            cout<<endl;
            return 1;
        }
        ++solved;
    }
    cout<<"Excluded "<<solved<<" orbits in "<<nodes<<" nodes"<<endl;
    cout<<"Maximum under internal saturation = 864, lift = 13824"<<endl;
}
