'use strict';
const assert=require('node:assert/strict');
const pop32=(x)=>{x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0F0F0F0F,0x01010101)>>>24};
const parity=x=>(pop32(Number(x&0xffffffffn))+pop32(Number(x>>32n)))&1;
let R=0n;for(let i=1n;i<47n;i++)R|=1n<<(i*i%47n);
const mask=(1n<<47n)-1n,G=Array(48).fill(0n);
for(let j=0n;j<47n;j++){let v=((R<<j)|(R>>(47n-j)))&mask;v|=BigInt(parity(v))<<47n;
 for(let i=47;i>=0&&v;i--)if(v&(1n<<BigInt(i))){if(G[i])v^=G[i];else{G[i]=v;break;}}}
const free=G.flatMap((v,i)=>v?[]:[i]);assert.equal(free.length,24);
function syn(i){let z=1n<<BigInt(i);for(let j=47;j>=0;j--)if(G[j]&&(z&(1n<<BigInt(j))))z^=G[j];let s=0;free.forEach((v,k)=>{if(z&(1n<<BigInt(v)))s|=1<<k});return s;}
const C=Array.from({length:48},(_,i)=>syn(i)),seed=[0,...C.slice(0,8)],unit=new Set(C.slice(8));
assert.equal(new Set(seed).size,9);assert.equal(unit.size,40);assert(!unit.has(0));
const X=new Uint8Array(1<<24);X.fill(63);X[0]=0;
for(const c of C.slice(8)){const s=c&-c;for(let a=0;a<X.length;a+=2*s)for(let b=0;b<s;b++){const i=a+b,j=i^c,x=X[i],y=X[j];if(x>y+1)X[i]=y+1;else if(y>x+1)X[j]=x+1;}}
const H=Array(64).fill(0),H9=Array(64).fill(0),V=[],Z=[],one=Array(9).fill(0);
for(let i=0;i<X.length;i++){
 H[X[i]]++;if(X[i]>=10)V.push(i);
 let m=0,d=42;
 for(let j=0;j<seed.length;j++){let v=X[i^seed[j]];if(v<10)m|=1<<j;if(v<d)d=v;}
 H9[d]++;if(d===9)Z.push(i);
 assert(m);
 if((m&(m-1))===0){const j=31-Math.clz32(m);one[j]++;
   assert(i===seed[j] || (j===0&&unit.has(i)));}
}
assert.deepEqual(H.slice(0,12),[1,40,780,9880,91390,658008,3238237,7231427,5057842,489245,358,8]);assert(H.slice(12).every(x=>!x));
assert.deepEqual(H9.slice(0,10),[9,360,7020,88920,822510,4637690,8661332,2557961,1386,28]);assert(H9.slice(10).every(x=>!x));
assert.deepEqual(one,[41,1,1,1,1,1,1,1,1]);
const far=seed.slice(1).flatMap((a,i)=>seed.slice(i+2).map(b=>a^b)).sort((a,b)=>a-b);assert.deepEqual(Z,far);
const A=V.map((x,i)=>V.flatMap((y,j)=>j!==i&&X[x^y]>=10?[j]:[]));assert.equal(V.length,366);assert.equal(A.reduce((s,x)=>s+x.length,0),7278);
const Adj=A.map(r=>new Set(r));let best=[],nodes=0;
function search(P,Q){nodes++;if(Q.length>best.length)best=Q;if(Q.length+P.length<=best.length)return;
 for(let i=0;i<P.length&&Q.length+P.length-i>best.length;i++){const j=P[i];search(P.slice(i+1).filter(x=>Adj[j].has(x)),Q.concat(j));}}
search(V.map((_,i)=>i).sort((a,b)=>A[b].length-A[a].length),[]);assert.equal(best.length+1,9);assert.equal(nodes,38704);
console.log(JSON.stringify({quotientRadius:11,incumbentRadius:9,vertices:V.length,cliquesSearched:nodes,maxBanks:best.length+1},null,2));
