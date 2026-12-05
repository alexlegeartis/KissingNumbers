#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
using R=std::array<int32_t,27>;
static inline int64_t dot(const R& a,const R& b){
 int64_t d=0;
 for(int i=0;i<27;i++) d+=int64_t(a[i])*b[i];
 return d;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::ifstream pipe(argv[1],std::ios::binary);
 int32_t n=0,f=0,k=0;pipe.read(reinterpret_cast<char*>(&n),4);pipe.read(reinterpret_cast<char*>(&f),4);
 if(!pipe || n<1 || n>300000 || f<0 || f>n)return 3;
 std::vector<R> arr(n);std::vector<int64_t> norm(n);
 for(int i=0;i<n;i++){
  for(auto &x:arr[i]){pipe.read(reinterpret_cast<char*>(&k),4);if(k<-1000000000||k>1000000000)return 5;x=k;}
  // The verifier limits the squared norm before any comparisons.
  __int128 z=0;for(auto x:arr[i])z+=int64_t(x)*x;
  if(z==0||z>1000000000000000000LL)return 6;
  norm[i]=int64_t(z);
 }
 if(!pipe)return 3;
 uint64_t bad=0,pairs=0;
 #pragma omp parallel for reduction(+:bad,pairs) schedule(static)
 for(int i=f;i<n;i++)for(int j=0;j<i;j++){
  int64_t d=dot(arr[i],arr[j]);
  if(d>0 && 4*__int128(d)*d>__int128(norm[i])*norm[j]) bad++;
  pairs++;
 }
 std::cout << "{\"count\":" << n << ",\"fixed\":" << f << ",\"changed_pairs\":" << pairs
           << ",\"violations\":" << bad << "}" << std::endl;
 return bad?1:0;
}
