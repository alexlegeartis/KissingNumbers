// Five marked ternary sites, four independent binary chords. Each maximal
// family is given by its distance matrix. The first two marks stay fixed.
#include <cassert>
#include <cstdint>
#include <iostream>
#ifdef NDEBUG
#error Enable assertions
#endif
using U = uint32_t;
int dist[27][27], gram[27][27], inv[101], rows[6];
U near_one[27], far[27];
int low(U x) {return __builtin_ctz(x);}
int count(U x) {return __builtin_popcount(x);}

// A nonzero 6 by 6 minor modulo 101 also has nonzero integer determinant.
bool rank_six(U cols) {
    int a[6][27], rank=0;
    for(U v=cols;v;v&=v-1) {
        int j=low(v);
        for(int i=0;i<6;i++) a[i][j]=(gram[rows[i]][j]+101)%101;
    }
    for(U v=cols;v;v&=v-1) {
        int j=low(v), i=rank;
        while(i<6 && !a[i][j]) i++;
        if(i==6) continue;
        if(i!=rank) for(U w=v;w;w&=w-1) std::swap(a[i][low(w)],a[rank][low(w)]);
        for(int r=rank+1;r<6;r++) if(a[r][j]) {
            int scale=(a[r][j]*inv[a[rank][j]])%101;
            for(U w=v;w;w&=w-1) {
                int k=low(w);
                a[r][k]=(a[r][k]+10201-scale*a[rank][k])%101;
            }
        }
        if(++rank==6) return true;
    }
    return false;
}

bool minor(const U* holes,int depth,U avail,U cols) {
    while(count(avail)>=6-depth) {
        int i=low(avail);
        avail&=avail-1;
        U c=cols&~holes[i];
        if(count(c)<6) continue;
        rows[depth]=i;
        if(depth==5 ? rank_six(c) : minor(holes,depth+1,avail,c)) return true;
    }
    return false;
}

// Normalized diagonal 2, inner product <=1 at h=1, exactly 0 at h=2
// and -1 at h=3. A triple at three mutual distances 3 sums to zero.
int exclude(U s) {
    U holes[27]={};
    for(U u=s;u;u&=u-1) {
        int i=low(u);
        holes[i]=s&near_one[i];
        for(U v=s&far[i];v;v&=v-1) {
            int k=low(v);
            U candidates=s&far[i]&far[k];
            if(!candidates) continue;
            int l=low(candidates);
            for(U w=s&near_one[i];w;w&=w-1) {
                int j=low(w);
                assert(dist[k][j]>=2 && dist[l][j]>=2);
                int value=(dist[k][j]==3)+(dist[l][j]==3);
                if(value>1 || (!holes[i] && gram[i][j]!=value)) return 1;
                gram[i][j]=gram[j][i]=value;
            }
            holes[i]=0;
        }
    }
    // A row determined by a triangle gives the corresponding column.
    for(U u=s;u;u&=u-1) if(!holes[low(u)]) {
        for(U v=s;v;v&=v-1) holes[low(v)]&=~(U(1)<<low(u));
    }
    int sq=17*4;
    for(U u=s;u;u&=u-1) {
        int i=low(u);
        sq+=count(s&far[i]);
        for(U v=s&near_one[i];v;v&=v-1) {
            int j=low(v);
            // A common far neighbour gives <x_i,x_j> >= -1 by Cauchy.
            if((holes[i]>>j)&1) sq+=(far[i]&far[j]&s)?1:4;
            else sq+=gram[i][j]*gram[i][j];
        }
    }
    if(5*sq<34*34) return 2;
    if(minor(holes,0,s,s)) return 3;
    return 0;
}

int main() {
    for(int a=1;a<101;a++) for(int b=1;b<101;b++) if(a*b%101==1) inv[a]=b;
    int n, freq[4]={}, groups=0;
    while(std::cin>>n) {
        assert(n>=17 && n<=27);
        groups++;
        for(int i=0;i<n;i++) {
            near_one[i]=far[i]=0;
            for(int j=0;j<n;j++) {
                std::cin>>dist[i][j];
                assert(std::cin && dist[i][j]>=0 && dist[i][j]<=3);
                gram[i][j]=2-dist[i][j];
                if(dist[i][j]==3) far[i]|=1u<<j;
                if(dist[i][j]==1) near_one[i]|=1u<<j;
            }
        }
        // Gosper's iteration over all 15-subsets of the other n-2 labels.
        for(U b=(1u<<15)-1;b<(1u<<(n-2));) {
            int test=exclude(3|(b<<2));
            assert(test!=0);
            freq[test]++;
            U first=b&-b, next=b+first;
            b=next+(((b^next)/first)>>2);
        }
    }
    assert(groups==109 && freq[1]+freq[2]+freq[3]==24183734);
    std::cout<<"87D  109 maximal families, 24183734 subset tests with multiplicity\n"
             <<"87D  triangle "<<freq[1]<<", trace "<<freq[2]<<", minor "<<freq[3]<<"\n";
}
