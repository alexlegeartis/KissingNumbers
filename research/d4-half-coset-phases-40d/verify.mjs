// Run with node verify.mjs. Pinned body generators from the 39D replay.
const A=(()=>{
const G=[22107734017,40657289218,44821725188,33731903496,63733579792,40410611744,58870480960,37175705728,26757562624,23359209984,63939019776,732710912,50480025600,43911241728,66115174400,14182383616].map(BigInt);

function kernel(l){let p=31-Math.clz32(l&-l);return G.flatMap((g,i)=>i===p?[]:[g^((l>>i&1)?G[p]:0n)]);}
function bfs(l,keep=false){
const H=kernel(l),a=new Array(36).fill(0n);for(let h of H)for(let k=35;k>=0;k--)if(h>>BigInt(k)&1n){if(a[k])h^=a[k];else{a[k]=h;break;}}
const rem=a.flatMap((x,i)=>x?[]:[i]);if(rem.length!==21)throw Error("invalid quotient");
function reduce(x){for(let k=35;k>=0;k--)if(a[k]&&(x>>BigInt(k)&1n))x^=a[k];return rem.reduce((u,k,i)=>u|Number(x>>BigInt(k)&1n)<<i,0);}
const cols=Array.from({length:36},(_,i)=>reduce(1n<<BigInt(i))),S=1<<21,Q=new Uint32Array(S),D=new Int8Array(S).fill(-1);let len=1;D[0]=0;let hist=[1];
for(let f=0;f<len;f++){let x=Q[f],s=D[x]+1;for(let y of cols){let j=x^y;if(D[j]===-1){D[j]=s;Q[len++]=j;hist[s]=(hist[s]??0)+1;}}}
if(len!==S)throw Error("not filled");const p=31-Math.clz32(l&-l);const missing=reduce(G[p]),d10=[];for(let i=0;i<S;i++)if(D[i]===10)d10.push(i);
let overlap=0;for(let i=0;i<S;i++)if(D[i]>=9&&D[i^missing]>=9)overlap++;
return {l,hist,missing,d10,overlap};
}
const marks=[0,1,2,7,12,18,23,35].map(k=>G.reduce((m,g,i)=>m|Number(g>>BigInt(k)&1n)<<i,0)); marks.push(0xffff,0x8001);
let results=[...new Set(marks)].filter(x=>x&&x!==32769).map(l=>bfs(l));return {marks,results};
})();
for(const t of A.results){if(t.hist.length!==11||t.hist[10]!==1||t.d10.length!==1||t.d10[0]!==t.missing||t.overlap!==0)throw Error("quotient mismatch");}
if(A.results.length!==9)throw Error("expected nine cuts");
const B=(()=>{
const roots=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=Array(4).fill(0);v[i]=a;v[j]=b;roots.push(v);}
const n=roots.length, nb=roots.map(u=>roots.reduce((m,v,i)=>m|(v!==u&&u.reduce((s,x,k)=>s+x*v[k],0)>0?1<<i:0),0));
const one=x=>x&&!(x&(x-1)), pc=x=>{let k=0;while(x){x&=x-1;k++;}return k};
let cc=[];
function subsets(k,M,D){if(k>=n){cc.push({M,D,s:pc(M)});return;}subsets(k+1,M,D);let a=M&nb[k];if(!a||one(a)&&!(D&a))subsets(k+1,M|1<<k,a?D|a|1<<k:D);}
subsets(0,0,0);
const all=(1<<24)-1;let max=0,w=null,pairs=0; const vsize=Array.from({length:25},()=>[]);for(let e of cc)vsize[e.s].push(e);
for(let a of cc){
 let iso=a.M&~a.D,out=all;for(let u=a.M;u;u&=u-1)out&=~nb[31-Math.clz32(u&-u)];
 // outside candidates eligible for double only if they have no red positive neighbor; same for red.
 for(let k=0;k<=a.s;k++){if(a.s+2*k+pc(iso)<max)continue;
  for(let b of vsize[k]){if(a.M&b.M)continue;++pairs;let I=b.M&~b.D&out;
  let noBlue=all;for(let u=b.M;u;u&=u-1)noBlue&=~nb[31-Math.clz32(u&-u)];
  let sc=a.s+b.s+pc(I)+pc(iso&noBlue);
  if(sc>max){max=sc;w={a,b,I,J:iso&noBlue};}
 }}
}
return {roots,max,w,pairs,subsets:cc.length,hist:vsize.map(v=>v.length)};
})();
if(B.max!==16||B.subsets!==13470)throw Error("D4 computation mismatch");
console.log({quotients:A.results,phaseMaximum:B.max,phaseSubsets:B.subsets});
