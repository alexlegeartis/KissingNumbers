// Run with node verify-exception.mjs. No external file.
const A=(()=>{
const G=[22107734017,40657289218,44821725188,33731903496,63733579792,40410611744,58870480960,37175705728,26757562624,23359209984,63939019776,732710912,50480025600,43911241728,66115174400,14182383616].map(BigInt);

function kernel(l){let p=31-Math.clz32(l&-l);return G.flatMap((g,i)=>i===p?[]:[g^((l>>i&1)?G[p]:0n)]);}
function bfs(l,keep=false){
const H=kernel(l),a=new Array(36).fill(0n);for(let h of H)for(let k=35;k>=0;k--)if(h>>BigInt(k)&1n){if(a[k])h^=a[k];else{a[k]=h;break;}}
const rem=a.flatMap((x,i)=>x?[]:[i]);if(rem.length!==21)throw Error("invalid quotient");
function reduce(x){for(let k=35;k>=0;k--)if(a[k]&&(x>>BigInt(k)&1n))x^=a[k];return rem.reduce((u,k,i)=>u|Number(x>>BigInt(k)&1n)<<i,0);}
const cols=Array.from({length:36},(_,i)=>reduce(1n<<BigInt(i))),S=1<<21,Q=new Uint32Array(S),D=new Int8Array(S).fill(-1);let len=1;D[0]=0;let hist=[1];
for(let f=0;f<len;f++){let x=Q[f],s=D[x]+1;for(let y of cols){let j=x^y;if(D[j]===-1){D[j]=s;Q[len++]=j;hist[s]=(hist[s]??0)+1;}}}
if(len!==S)throw Error("not filled");const p=31-Math.clz32(l&-l);const e=reduce(G[p]),d10=[];for(let i=0;i<S;i++)if(D[i]===10)d10.push(i);
let W=[];for(let v of d10){let arr=[];for(let i=0;i<S;i++)if(D[i]>=9&&D[i^v]>=9)arr.push([i,D[i],D[i^v]]);W.push({v,c:arr.length,first:arr.slice(0,20)});}
return {l,hist,cols,e,d10,W};
}
return bfs(32769);
})();
if(A.hist.length!==11||A.d10.join()!=="1023,53145"||A.W.some(x=>x.c!==0))throw Error("quotient mismatch");
const B=(()=>{
const roots=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=Array(4).fill(0);v[i]=a;v[j]=b;roots.push(v);}
const n=roots.length, nb=roots.map(u=>roots.reduce((m,v,i)=>m|(v!==u&&u.reduce((s,x,k)=>s+x*v[k],0)>0?1<<i:0),0));
const one=x=>x&&!(x&(x-1)), pc=x=>{let k=0;while(x){x&=x-1;k++;}return k};
let cc=[];
function subsets(k,M,D){if(k>=n){cc.push({M,D,s:pc(M)});return;}subsets(k+1,M,D);
const a=M&nb[k], S=M|1<<k;if(pc(a)>2)return;
for(let u=a;u;u&=u-1)if(pc(S&nb[31-Math.clz32(u&-u)])>2)return;
let C=1<<k,front=C;while(front){let next=0;for(let u=front;u;u&=u-1)next|=S&nb[31-Math.clz32(u&-u)];front=next&~C;C|=front;if(pc(C)>4)return;}
if(pc(a)===2){let v=a&-a, j=31-Math.clz32(v);if(nb[j]&(a^v))return;}
subsets(k+1,S,a?D|a|1<<k:D);}
subsets(0,0,0);
const all=(1<<24)-1;let max=16,w={baseline:"two orthogonal coordinate-pair groups, four isolated roots each, all duplicated"},pairs=0,trim=0; const vsize=Array.from({length:25},()=>[]);
for(let a of cc){a.iso=a.M&~a.D;a.out=all;for(let u=a.M;u;u&=u-1)a.out&=~nb[31-Math.clz32(u&-u)];a.ubs=a.s+pc(a.iso);vsize[a.s].push(a);}
for(const v of vsize)v.sort((a,b)=>b.ubs-a.ubs);
for(let a of cc){
 for(let k=0;k<=a.s;k++){if(a.ubs+2*k<=max)continue;
  for(let b of vsize[k]){if(a.ubs+b.ubs<=max)break;if(a.M&b.M)continue;++pairs;
  const sc=a.s+b.s+pc(b.iso&a.out)+pc(a.iso&b.out);
  if(sc>max){max=sc;w={a,b};}
 }}
}
return {roots,max,w,pairs,subsets:cc.length,hist:vsize.map(v=>v.length)};
})();
if(B.max!==16||B.subsets!==66426||B.hist.slice(9).some(Boolean))throw Error("D4 computation mismatch");
if(!(4*78**2>160*145&&2*79>145&&4*84**2>160*145))throw Error("mixed radius arithmetic");
console.log({syndromes:A.d10,phaseMaximum:B.max,phaseSubsets:B.subsets});
