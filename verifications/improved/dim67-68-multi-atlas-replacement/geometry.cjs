// Usage: node atlas-successor-geometry.cjs /path/to/KissingNumbers
const read=(path)=>require('node:fs').readFileSync(require('node:path').join(process.argv[2],path),'utf8');
const H=read("verifications/improved/dim65-68-complete-hyperplane-atlas/hyperplane_heads.txt").trim().split('\n').map(l=>l.trim().split(/\s+/).map(Number));
const tr=read("verifications/improved/dim65-68-dg-diagonal-triples/triple_assignment.txt").trim().split('\n');
const ix=tr.at(-1).trim().split(/\s+/).map(Number);
const P=read("verifications/improved/dim63-67-signed-overlap/cubic80.txt").trim().split(/\s+/).map(Number);
if(H.length!==126||ix.length!==46||P.length!==80)throw Error('stock size');
const donors=JSON.parse(read("verifications/improved/dim66-68-dg-rephased-banks/selection.json"));
const marks=read("verifications/improved/dim65-68-dg-diagonal-triples/triple_assignment.txt").trim().split('\n').slice(1,22).map(s=>s.split(' ').map(Number));
const tails=[];for(let i=0;i<4;i++)for(const a of [-2,2])tails.push(Array.from({length:4},(_,j)=>i===j?a:0));for(let i=0;i<16;i++)tails.push(Array.from({length:4},(_,j)=>2*((i>>j)&1)-1));
const panels={67:{89:[138,24633],38:[1165,4650,5343],94:[1553,6385,17193,18181]},68:{38:[5343,22981],72:[686,1226],73:[686,4782,13643]}};
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const mo=(n,fn)=>Array.from({length:n},(_,i)=>i).filter(i=>fn(pc(i)));
const basis=(m,n)=>Array.from({length:n},(_,x)=>((x&m)===m)?1<<x:0).reduce((a,b)=>a^b,0)>>>0;
const C6=mo(64,d=>d===3), C5=mo(32,d=>d>=3), C4=mo(16,d=>d>=3), B5=C5.map(m=>basis(m,32));
const pts=h=>Array.from({length:64},(_,i)=>i).filter(i=>(pc(i&H[h][0])&1)===H[h][1]);
const pick=(b,g)=>g.reduce((z,x,j)=>((b>>j&1)?(z^x):z),0)>>>0;
function anf(f,hi){for(let j=1;j<f.length;j<<=1)for(let i=0;i<f.length;i++)if(i&j)f[i]^=f[i^j];return hi.reduce((s,x,i)=>s|(f[x]<<i),0);}
const restrict=(g,I)=>anf(I.map(x=>C6.reduce((s,m,k)=>s^((((x&m)===m)?1:0)&(g>>k)),0)),C5);
const synd=Array.from({length:32},(_,i)=>C5.reduce((s,m,k)=>s|(+((m&i)===i)<<k),0)), 
d=new Uint8Array(65536).fill(255), queue=new Uint16Array(65536), union4=new Uint32Array(65536);
let cap=1;d[0]=0;for(let i=0;i<cap;i++)for(let s of synd){let v=queue[i]^s;if(d[v]===255){d[v]=d[queue[i]]+1;queue[cap++]=v;}}
if(cap!==65536)throw Error('BFS');
for(let i=0;i<32;i++)for(let j=i+1;j<32;j++)for(let k=j+1;k<32;k++)for(let l=k+1;l<32;l++)union4[synd[i]^synd[j]^synd[k]^synd[l]]|=(1<<i)|(1<<j)|(1<<k)|(1<<l);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), L256=b=>Uint8Array.from({length:256},(_,i)=>pick(i,b));
const inter=(I,J)=>{let F=I.filter(x=>J.includes(x));if(!F.length)return null;
 let O=F[0], L=[0];for(let x of F){let v=x^O;if(!L.includes(v))L.push(...L.map(y=>v^y));}
 const f=L.map(x=>x^O);
 return [I,J].map(K=>B5.map(w=>anf(f.map(x=>w>>>K.indexOf(x)&1),C4)));
};
const M=new Map(marks.map(([i,...p])=>[i,p])), out={};
for(const n of [67,68]){
 let live=new Map(), B=n===68?tails:tails.slice(0,2*(n-64));
 const ds=donors[n], heads=new Map(ix.map(i=>[i,n===68&&i===89?138:H[i][2]]));
 const gates=new Map(ix.map(i=>[i,ds.map(([g,q,...v])=>[restrict(g,pts(i)),v,9*(6400+dot(v,v))])]));
 const dsOK=(i,c,v)=>gates.get(i).every(([g,w,N])=>{let u=320-20*d[c^g]+dot(w,v);return u<=0||u*u<=N;});
 for(const [i,c] of heads)live.set(i,B.flatMap((v,k)=>dsOK(i,c,v)?[k]:[]));
 const sum=[...live.values()].reduce((s,a)=>s+a.length,0);
 let hits=[];
 for(const i of ix){
  const I=pts(i), rs=P.map(g=>restrict(g,I)), old=heads.get(i), alive=live.get(i);
  const W=Array.from({length:80},(_,k)=>(M.get(k)??[]).reduce((s,x)=>I.includes(x)?s|(1<<I.indexOf(x)):s,0));
  const JR=[];
  for(const j of ix)if(j!==i&&live.get(j).length){
   const b=inter(I,pts(j));if(b)JR.push([L256(b[0].slice(0,8)),L256(b[0].slice(8)),pick(heads.get(j),b[1])]);
  }
  for(const c of panels[n][i]??[])if(c!==old&&JR.every(([a,b,v])=>(a[c&255]^b[c>>>8])!==v) && rs.every((r,k)=>d[r^c]>=4&&d[r^c]%2===0&&!(d[r^c]===4&&(union4[r^c]&W[k])))){
   const ta=B.flatMap((v,k)=>dsOK(i,c,v)?[k]:[]);
   let add=ta.filter(j=>alive.every(k=>64-4*d[c^old]+2*dot(B[j],B[k])<=36));
   const margin=Math.max(add.length,ta.length-alive.length);
   if(margin>0)hits.push({i,c,ta,alive,add,margin,word:pick(c,B5).toString(16),sameHdist:d[c^old]});
  }
 }
 hits.sort((a,b)=>b.margin-a.margin);out[n]={sum,hits,live:Array.from(live)};
}

const bad=[];
for(const n of [67,68]){
 const A=out[n].hits;
 if(A.length!==(n===67?9:7)||out[n].sum!==(n===67?260:1034))throw Error("panel size or old accounting");
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const a=A[i],b=A[j];
  if(a.i!==b.i){const m=inter(pts(a.i),pts(b.i));if(m&&pick(a.c,m[0])===pick(b.c,m[1]))bad.push([n,a.i,a.c,b.i,b.c]);}
 }
 console.log(n,A.map(({i,c,ta,alive})=>[i,c,ta.length,alive.length]));
}
if(JSON.stringify(bad)!==JSON.stringify([[67,89,138,94,6385]]))throw Error("new-new panel");
console.log({bad});

const chosen = {67:[[38,4650,6,2]],68:[[72,686,24,12],[73,686,24,12]]};
for (const n of [67,68]) for (const [i,c,num,old] of chosen[n]) {
 const b=out[n].hits.find(x=>x.i===i&&x.c===c);
 if (!b || b.ta.length!==num || b.alive.length!==old || b.ta.some((j,k)=>j!==k)) throw Error('chosen fibre population');
}
