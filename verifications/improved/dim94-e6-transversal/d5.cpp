// Exhaust one colour of a 93D palette. A bit in a domain is a two-symbol
// position in the 8 by 8 array of Z8 prefixes. Compile with assertions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using U = uint64_t;
using Vec = array<int,5>;
using Domains = array<U,40>;
U bit(int i) {return U(1) << i;}
int count(U x) {return __builtin_popcountll(x);}
int low(U x) {return __builtin_ctzll(x);}
int dot(Vec a, Vec b) {return inner_product(a.begin(),a.end(),b.begin(),0);}
int sign(int a,int b) {return (a==b)-(a==(b^4));}
int prefix(int a,int b) {return sign(a/8,b/8)+sign(a%8,b%8);}

vector<Vec> roots; // half of the physical D5 vectors
U compatible[5][64], rows[256], cols[256], pos[40];
int gram[40][40];
long long nodes = 0;

// The still-unused opposite pairs in each alphabet are interchangeable.
// One sign of the first unused pair represents all its possibilities.
void init() {
    for(int i=0;i<5;i++) for(int j=0;j<i;j++)
        for(int x : {-1,1}) for(int y : {-1,1}) {
            Vec a{}; a[i]=x; a[j]=y; roots.push_back(a);
        }
    for(int i=0;i<40;i++) for(int j=0;j<40;j++) {
        gram[i][j]=dot(roots[i],roots[j]);
        if(gram[i][j]==1) pos[i]|=bit(j);
    }
    for(int i=0;i<64;i++) for(int j=0;j<64;j++) if(i!=j)
        for(int t=-2;t<=2;t++) if(prefix(i,j)>=t) compatible[2+t][i]|=bit(j);
    for(int i=0;i<256;i++) {
        int x=(i&15)|(i>>4), y=x|(x<<4);
        if(x!=15) y|=1<<low(x^15);
        for(int a=0;a<64;a++) {
            if(y>>(a/8)&1) rows[i]|=bit(a);
            if(y>>(a%8)&1) cols[i]|=bit(a);
        }
    }
}

// Either assign a representative of every allowed prefix orbit, or omit
// this root. The branching heuristic only orders the candidate roots.
bool extend(const Domains& dom, U valid, int need, int row, int col) {
    ++nodes;
    if(need==0) return true;
    if(count(valid)<need) return false;
    int i=-1, score=10000;
    U any=0;
    for(U v=valid;v;v&=v-1) {
        int j=low(v);
        any|=dom[j];
        int x=count(dom[j])*12-count(valid&pos[j]);
        if(x<score) {score=x;i=j;}
    }
    if(count(any)<need) return false;
    valid^=bit(i);
    for(U w=dom[i]&rows[row]&cols[col];w;w&=w-1) {
        int a=low(w);
        Domains d;
        U rem=0;
        for(U v=valid;v;v&=v-1) {
            int j=low(v);
            d[j]=dom[j]&compatible[2+gram[i][j]][a];
            if(d[j]) rem|=bit(j);
        }
        if(extend(d,rem,need-1,row|(1<<(a/8)),col|(1<<(a%8)))) return true;
    }
    return count(valid)>=need && extend(dom,valid,need,row,col);
}

void exclude(const Domains& d,int target,int row,int col) {
    U valid=0;
    for(int i=0;i<40;i++) if(d[i]) valid|=bit(i);
    assert(!extend(d,valid,target,row,col));
}

int main() {
    init();
    // With 26 roots some signed axis occurs at least six times. The three
    // configurations below account for both patterns of the other axes.
    vector<int> star;
    for(int i=0;i<40;i++) if(roots[i][0]==1) star.push_back(i);
    assert(star.size()==8);
    for(int type=0;type<3;type++) {
        vector<int> u(star.begin(),star.begin()+6);
        if(type==2) u[5]=star[6];
        int slot[]={0,4,1,5,2,type==0 ? 6 : 3};
        int col=0;
        Domains d;
        d.fill(~U(0));
        for(int j=0;j<6;j++) {
            for(int t=0;t<j;t++) assert(gram[u[t]][u[j]]<=prefix(slot[t],slot[j]));
            col|=1<<slot[j];
            for(int i=0;i<40;i++) d[i]&=compatible[2+gram[i][u[j]]][slot[j]];
        }
        exclude(d,26-6,1,col);
    }
    cout<<"93D  no small heads, three six-root cases, at most 25 roots\n";
    int cases[5]={}, bound[]={25,19,14,8,6};
    int k;
    while(cin>>k) {
        assert(1<=k && k<=4);
        cases[k]++;
        Domains d;
        d.fill(~U(0));
        for(int j=0;j<k;j++) {
            Vec y; // twice the small head
            for(int& v:y) cin>>v;
            assert(cin);
            for(int i=0;i<40;i++) {
                int h=dot(roots[i],y);
                int threshold=(h<=-2 ? 0 : 1);
                for(int p=-2;p<=1;p++)
                    assert((p>=threshold)==(4*(192+4*h-16*p)*(192+4*h-16*p)<=384*(352+dot(y,y))));
                d[i]&=compatible[2+threshold][j];
            }
        }
        exclude(d,bound[k]+1,1,(1<<k)-1);
    }
    for(int k0=1;k0<=4;k0++) {
        assert(cases[k0]==vector<int>({0,2,8,22,82})[k0]);
        cout<<"93D  "<<k0<<" small heads, "<<cases[k0]<<" cases, at most "<<bound[k0]<<" roots\n";
    }
    cout<<"93D  search nodes "<<nodes<<"\n";
}
