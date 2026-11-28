'use strict';
const A=Function("const data=null;\n\nconst Lines=[[4,5,6,8,10],[2,3,6,7,15],[1,4,9,14,15],[3,9,10,11,16],[1,6,12,13,16],[7,8,9,12,17],[4,7,11,13,18],[2,10,12,14,18],[1,3,5,17,18],[2,5,9,13,19],[6,11,14,17,19],[8,15,16,18,19],[1,2,8,11,20],[5,7,14,16,20],[10,13,15,17,20],[3,4,12,19,20],[3,8,13,14,21],[5,11,12,15,21],[2,4,16,17,21],[1,7,10,19,21],[6,9,18,20,21]].map(a=>a.reduce((r,j)=>r+(1<<(j-1)),0));\nlet span=[0];for(let a of Lines)if(!span.includes(a))span.push(...span.map(w=>w^a));\nconst val=Object.fromEntries(span.map((w,i)=>[w,i])), L=Lines.map(w=>val[w]), S=[0,...L];\nconst pc=new Uint8Array(1024);for(let i=1;i<1024;i++)pc[i]=pc[i>>1]+(i&1);\nfunction rank(a){let b=new Int16Array(10),k=0;for(let v of a){while(v){let j=31-Math.clz32(v);if(!b[j]){b[j]=v;k++;break;}v^=b[j];}}return k;}\nfunction ar(a){return rank(a.map(x=>x^a[0]));}\nconst eta=w=>[[3,4],[2,11],[2,5,6,10],[1,3,8,14]].map(c=>c.reduce((r,j)=>r^(w>>(j-1)&1),0)).reduce((r,b,i)=>r|(b<<i),0);\nconst H=span.map((w,i)=>i).filter(i=>eta(span[i])===0);const adj=Array.from({length:1024},(_,i)=>L.map(p=>p^i));\n\n\nconst M=(1<<21)-1,TT=new Set(span);\nfunction pc0(x){let c=0;while(x){x=x&(x-1);c++;}return c;}\nlet W=[0];for(let i=0;i<12;i++){let a=[0,1,5,6,7,9,11].reduce((m,j)=>m|(1<<(i+j)),1<<23);W.push(...W.map(x=>x^a));}\nconst O=W.filter(w=>!(w&~M)&&pc0(w)===8),D=W.map(w=>w&M),ind=[0,1,2,3,4,5,6,7,8,9,10,12,16,17,18],labels={}, eLine=Lines.map(w=>eta(w));\nconst tag=w=>(eta(w)<<1)|(pc0(w)&1);\nconst setByState=Array.from({length:32},()=>[]);\nfor(let w of span)setByState[tag(w)].push(w);\nif(O.length!==210||D.length!==4096||new Set(D).size!==4096||span.length!==1024||\n  setByState.some(a=>a.length!==32)||Lines.length!==21||D.filter(w=>pc0(w)===5).some(w=>!TT.has(w)))throw Error(\"bad binary stock\");\nfor(let i of ind)labels[eLine[i]]=Array.from({length:21},(_,j)=>Lines[i]>>j&1?2n:3n);\nconst pLevels=Lines.map(L=>Array.from({length:21},(_,j)=>L>>j&1?2n:3n));\nconst B=Array.from({length:32},(_,s)=>data?(data.profiles[s]?data.profiles[s].map(BigInt):null):(s>=2?labels[s>>1]:null));\nconst all=new Set(D.filter(w=>!TT.has(w))),variants=[],oofs=new Map();\nfor(let k=0;all.size;k++){\n  const w=all.values().next().value;\n  const C=span.map(r=>r^w);\n  const opt=data?.exterior?.[k]??{h:0,ell:Array.from({length:16},(_,s)=>s?ind.find(i=>eLine[i]===s):-1)};\n  if(opt.representative!=null&&opt.representative!==w)throw Error(\"wrong exterior representative\");\n  const {h,ell}=opt;\n  if(!Number.isInteger(h)||h<0||h>15||!Array.isArray(ell)||ell.length!==16||\n    ell.some((i,s)=>!Number.isInteger(i)||(s===h?i!==-1:eLine[i] !== (s^h))))throw Error(\"bad exterior labeling\");\n  for(let d of C){if(!all.delete(d))throw Error(\"bad exterior coset\");oofs.set(d,{k,ell});}\n  variants.push({representative:w,h,ell});\n}\nif(variants.length!==3||data?.exterior&&data.exterior.length!==3)throw Error(\"bad exterior component count\");\nconst selected=new Set(data?.keep??setByState.flatMap((a,s)=>B[s]?a:[]));\nif(data?.keep&&data.keep.length!==selected.size||[...selected].some(w=>!TT.has(w)||!B[tag(w)]))throw Error(\"bad retained sign word\");\nconst Wby=setByState.map(a=>a.filter(w=>selected.has(w)));\nconst norm=B.map(a=>a?a.reduce((x,r)=>x+r*r,0n):0n);\nfunction cmp(a,b,n1,n2,d){\n let z=0n;\n for(let j=0;j<21;j++)z+=(d>>j&1?-1n:1n)*a[j]*b[j];\n return z<=0n||4n*z*z<=n1*n2;\n}\n\nreturn {Lines,O,D,ind,labels:B.map(v=>v?.map(Number)??null)};")();
function pg139(A,log=console.log){
 const t=[0,0,0,0,0,1,2,3,0,2,3,1,0,3,1,2], mul=(a,b)=>t[4*a+b];
 const sc=(a,s)=>a.map(v=>mul(v,s)), ad=(a,b)=>a.map((v,i)=>v^b[i]);
 const inv=[0,1,3,2], norm=a=>sc(a,inv[a.find(Boolean)??0]);
 const vd=(a,b)=>mul(a[0],b[0])^mul(a[1],b[1])^mul(a[2],b[2]);
 const P=[];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++){const v=[i,j,k];if(v.find(Boolean)===1)P.push(v);}
 const pos=new Map(P.map((a,i)=>[a.join(','),i])),mask=(i)=>1<<i;
 const L=P.map(v=>P.reduce((s,w,i)=>s|(vd(v,w)?0:mask(i)),0));
 function join(U,i,j){return U.find(m=>(m&(mask(i)|mask(j)))===(mask(i)|mask(j)));}
 const ind=m=>31-Math.clz32(m), pv=v=>pos.get(v.join(','));
 let a=0,b=1,c=2;while(join(A.Lines,a,b)&mask(c))c++;
 const x=join(A.Lines,a,b),y=join(A.Lines,a,c),z=join(A.Lines,b,c);
 const d=Array.from({length:21},(_,i)=>i).find(i=>!((x|y|z)&mask(i)));
 const e=ind(x&join(A.Lines,c,d));
 const f=Array.from({length:21},(_,i)=>i).find(i=>(x&mask(i))&&i!==a&&i!==b&&i!==e);
 const Q=Array(21).fill(-1);
 for(const [u,v] of [[[1,0,0],a],[[0,1,0],b],[[0,0,1],c],[[1,1,1],d],[[1,2,0],f]])Q[pv(u)]=v;
 while(Q.includes(-1)){
  const G=new Map;let n=0;
  for(let i=0;i<21;i++)for(let j=0;j<i;j++)if(Q[i]>=0&&Q[j]>=0)G.set(join(L,i,j),join(A.Lines,Q[i],Q[j]));
  for(const [x,a] of G)for(const [y,b] of G)if(x!==y&&Q[ind(x&y)]===-1){Q[ind(x&y)]=ind(a&b);n++;}
  if(!n)throw Error("failed PG closure");
 }
 const mp=(m,f)=>{let x=0;for(let i=0;i<21;i++)if(m>>i&1)x|=1<<f[i];return x;};
 if(new Set(Q).size!==21||L.some(l=>!A.Lines.includes(mp(l,Q))))throw Error("incidence");
 const O=new Set(A.O);
 function* autos(field=false){
  const dP=field?P.map(v=>v.map(x=>mul(x,x))):P;
  for(let i=0;i<21;i++)for(let j=0;j<21;j++)if(i!==j)for(let k=0;k<21;k++)if(i!==k&&j!==k&&!(join(L,i,j)&mask(k))){
   const a=P[i];
   for(let b0=1;b0<4;b0++)for(let c0=1;c0<4;c0++){
    const b=sc(P[j],b0),c=sc(P[k],c0),T=Array(21),V=Array(21);
    for(let r=0;r<21;r++){const u=dP[r],s=pv(norm(ad(ad(sc(a,u[0]),sc(b,u[1])),sc(c,u[2]))));
      T[Q[r]]=Q[s];V[Q[s]]=Q[r];}
    if(!A.O.every(o=>O.has(mp(o,T))))throw Error("not Golay auto");
    yield {T,V};
  }}
 }
 return {P,L,Q,autos,mp};
}
function split139(A,pg,log=console.log){
 const pc=new Uint8Array(1<<21);for(let i=1;i<pc.length;i++)pc[i]=1+pc[i&(i-1)];
 const eta=w=>[[3,4],[2,11],[2,5,6,10],[1,3,8,14]].map(c=>c.reduce((r,j)=>r^(w>>(j-1)&1),0)).reduce((r,b,i)=>r|(b<<i),0);
 const G=A.Lines, L=Array(16).fill(-1), S=new Map(G.map((w,i)=>[w,i]));
 for(const i of A.ind)L[eta(G[i])]=i;
 const C=Array.from({length:21},(_,i)=>Array.from({length:21},(_,j)=>G.map(d=>{const P=G[i],Q=G[j];
   return Number(9*(21-2*pc[d])-3*(5-2*pc[P&d])-3*(5-2*pc[Q&d])+pc[P&Q]-2*pc[d&P&Q]>82); })));
 for(const d of A.D)if(pc[d]>=6)for(const P of G)for(const Q of G){
   if(9*(21-2*pc[d])-3*(5-2*pc[P&d])-3*(5-2*pc[Q&d])+pc[P&Q]-2*pc[d&P&Q]>82)throw Error('other distance');
 }
 const labK=[0];for(const p of G)if(!labK.includes(p))labK.push(...labK.map(w=>w^p));
 if(labK.length!==1024)throw Error('K');
 const solve=(T,V,h,L2=L,L3=L)=>{
const L=L2;
  const sid=G.map(w=>S.get(pg.mp(w,T)));
  const d=G.map(w=>eta(w)|(eta(pg.mp(w,V))<<4)),U=[0], M=Array(256).fill(0);M[0]=1;
  for(const v of d)if(!M[v])for(const u of U.slice()){U.push(u^v);M[u^v]=1;}
  const dl=L3.map(i=>i<0?-1:sid[i]), X=U.filter(q=>(q&15)&&L[q&15]!==dl[(q>>4)^h]), Y=U.filter(q=>(q>>4)!==h&&L[q&15]!==dl[(q>>4)^h]);
  if(X.length!==Y.length)throw Error('orbit asym');
  let mr=Array(256).fill(-1),ml=Array(256).fill(-1),vis=Array(256).fill(-1),hY=new Uint8Array(256);
  for(const r of Y)hY[r]=1;
  const E=Array(256);
  for(const q of X){
   const u=L[q&15],v=[];
   if(hY[q])v.push(q);
   for(let k=0;k<21;k++){
     const r=q^d[k];if(hY[r]&&C[u][dl[(r>>4)^h]][k]&&!v.includes(r))v.push(r);
   }
   E[q]=v;
  }
  let n=0;
  function dfs(q,k){if(vis[q]===k)return false;vis[q]=k;for(const r of E[q])if(mr[r]===-1||dfs(mr[r],k)){mr[r]=q;ml[q]=r;return true;}return false;}
  for(const q of X)n+=Number(dfs(q,q));
  if(n!==X.length){
   const l=new Uint8Array(256),r=new Uint8Array(256),Q=X.filter(q=>ml[q]===-1);
   for(const q of Q)l[q]=1;
   for(const q of Q)for(const p of E[q])if(p!==ml[q]&&!r[p]){
     r[p]=1;const j=mr[p];if(j<0)throw Error('bad max');
     if(!l[j]){l[j]=1;Q.push(j);}
   }
   const keep=[];
   for(const w of labK){
    const a=eta(w),b=eta(pg.mp(w,V)),q=a|(b<<4),t=dl[b^h];
    if(L[a]>=0&&L[a]===t||l[q])keep.push([w,L[a]]);
    else if(t>=0&&hY[q]&&!r[q])keep.push([w,t]);
   }
   if(keep.length!==960+(X.length-n)*1024/U.length)throw Error('independence count');
   for(let i=0;i<keep.length;i++)for(let j=0;j<i;j++){
    const d=keep[i][0]^keep[j][0],P=G[keep[i][1]],Q=G[keep[j][1]];
    if(9*(21-2*pc[d])-3*(5-2*pc[P&d])-3*(5-2*pc[Q&d])+pc[P&Q]-2*pc[d&P&Q]>82)throw Error('bad witness');
   }
   return {T,V,h,delta:X.length-n,keep,orbits:U.length,match:n};
  }
  return {orbits:U.length,n,common:U.length/16*15-X.length,phaseEquiv:U.filter(q=>!(q&15)).map(q=>q>>4)};
 };
 return solve;
}

const pg=pg139(A), solve=split139(A,pg);
const M=[];for(const i4 of [12,14,20])for(const i8 of [5,11,15])for(const i12 of [4,13,19])M.push([-1,2,9,6,i4,8,17,18,i8,16,7,1,i12,0,10,3]);
let i=0,hist={},pairs=0,test=0,cTest=0,chist={},result;
OUT:for(const {T,V} of pg.autos()){
  i++;if(i>8600)break;
  const z=solve(T,V,0);if(z.delta){result={i,...z};break;}
  if(i<=5201&&(i<=81||i%7===0))for(let h=0;h<16;h++){
    const f=solve(T,V,h);cTest++;chist[f.orbits]=(chist[f.orbits]??0)+1;
    if(f.delta){result={i,...f};break OUT;}
  }
  const t=z.orbits;if((hist[t]??0)>=10||t===16||t===32||i%33!==0)continue;
  hist[t]=(hist[t]??0)+1;pairs++;
  const choices=[];for(let h=0;h<16;h++)if(!choices.some(k=>z.phaseEquiv.includes(k^h)))choices.push(h);
  for(const h of choices)for(const a of M)for(const b of M){
    test++;const f=solve(T,V,h,a,b);if(f.delta){result={i,a,b,...f};break OUT;}
  }
}
console.log(JSON.stringify({i,chist,cTest,hist,pairs,test,result}));

const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const xorSpan=G=>{const S=new Set([0]);for(const g of G)if(!S.has(g))for(const v of [...S])S.add(v^g);return S;};
const pencil=Array.from({length:21},(_,i)=>A.Lines.reduce((r,p,j)=>r|((p>>i&1)<<j),0));
const dual=xorSpan(pencil), counts=Array(22).fill(0), triangle=new Set();
for(const q of dual)counts[pop(q)]++;
let independent=0;
for(const q of dual)if(pop(q)===9){
 const zero=A.Lines.filter((_,j)=>q>>j&1);
 if(zero.length!==9||xorSpan(zero).size!==512)throw Error('nine-vector basis');
 independent++;
}
for(let a=0;a<21;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++){
 const q=pencil[a]^pencil[b]^pencil[c];
 if(!A.Lines.some(p=>(p & ((1<<a)|(1<<b)|(1<<c)))===((1<<a)|(1<<b)|(1<<c))))triangle.add(q);
}
if(independent!==280||triangle.size!==280||[...triangle].some(t=>!dual.has(t)||pop(t)!==9))throw Error('character spectrum geometry');
if(JSON.stringify(counts)!==JSON.stringify([1,0,0,0,0,21,0,0,210,280,0,0,280,210,0,0,21,0,0,0,0,1]))throw Error('unexpected char spectrum');
console.log(JSON.stringify({dual:dual.size,counts,independent,triangle:triangle.size}));
