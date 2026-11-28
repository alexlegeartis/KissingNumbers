// Node.js, no inputs. Dense part independent of pruning order.
// Pair stage may take seconds; four amplitude schemes are exactly verified below.
const assert=require('node:assert/strict');
function make(){const G=[...Array(12).keys()].map(j=>((1+2+32+64+128+512+2048)<<j)|(1<<23)), W=[0];
for(let x of G){let n=W.length;for(let i=0;i<n;i++)W.push(W[i]^x);}
function B(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const T=W.filter(w=>(w&15)===15&&B(w)===8).map(w=>w>>>4).sort((a,b)=>a-b);
const C0=W.filter(w=>!(w&1)).map(w=>w>>>4),C1=W.filter(w=>w&1).map(w=>w>>>4).sort((a,b)=>a-b),
cube=Array.from({length:32},(_,i)=>T.reduce((a,t,j)=>i>>j&1?a^t:a,0));
const cells=new Set, centres=[], changed=new Map;
for(let c of C1)if(!cells.has(c)){
 for(let z of cube)cells.add(c^z);
 for(let d of [c,c^cube[15]]){
 centres.push(d);
 for(let j=0;j<5;j++){const v=d^T[j];if(changed.has(v))throw Error('collision leaf');changed.set(v,j);}
 }}
const norms=i=>i===-1?20:208, S=C0.map(c=>[c,changed.get(c)??-1]).concat(centres.map(c=>[c,-1])),cnt0={};
function dot(c,f,d,g){
 const m=c^d,t=B(m);if(f===-1&&g===-1)return 20-2*t;
 if(f===-1||g===-1){const j=Math.max(f,g);return 64-2*(3*t+B(m&T[j]));}
 if(f===g)return 208-2*(9*t+7*B(m&T[f]));
 return 204-2*(9*t+3*B(m&(T[f]|T[g])));
}
let ties=0;
for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){const [c,f]=S[i],[d,g]=S[j],dot0=dot(c,f,d,g);if(dot0>0&&4*dot0*dot0>norms(f)*norms(g))throw Error('pair '+[i,j,c,d,f,g,dot0]);if(dot0>0&&4*dot0*dot0===norms(f)*norms(g))ties++;}
const losses=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 const e=T[i]|T[j], L=new Set;for(let c of centres)for(const [k,l] of [[i,j],[j,i]]){
  const t=(c&e)^T[k];for(let a=0;a<20;a++)if(T[l]>>a&1)L.add(t^(1<<a));
 }losses.push([i,j,L.size]);
}
let total=losses.reduce((a,x)=>a+x[2],0);
return {W,S,centres:centres.length,changed:changed.size,dense:S.length,ties,losses,total,partial:17400+S.length-total,T};
}
function build(D){
function B(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const W=D.W,T=D.T;
const c0=new Set(W.filter(w=>!(w&1)).map(w=>w>>>4)),c1=W.filter(w=>w&1).map(w=>w>>>4).sort((a,b)=>a-b);
const C=Array.from({length:32},(_,i)=>T.reduce((a,b,k)=>((i>>k&1)?a^b:a),0));
const covered=new Set, units=[];
for(let s of c1)if(!covered.has(s)){units.push(s);for(let u of C)covered.add(s^u);}
const F=0, M=k=>1+k, S=k=>6+k, P=11;
function pack(c,large){
 const A=new Map;
 for(let i=0;i<32;i++)if(B(i)%2)A.set(i,F);
 for(let i=0;i<5;i++)A.set(1<<i,M(i));
 A.set(0,F);A.set(15,large?P:F);
 for(let i=0;i<5;i++)A.set(15^(1<<i),large?(i<3?S(i):P):M(i));
 if(large){
  A.set(23,P);for(let i=0;i<5;i++)A.set(23^(1<<i),i<3?S(i):P);
 }
 return Array.from(A,([m,v])=>[c^C[m],v]);
}
const U=units.map(x=>pack(x,true).filter(u=>u[1]>=6&&u[1]<11)), E=units.map(()=>[]);
for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)if(U[i].some(([c,f])=>U[j].some(([d,g])=>f===g&&B(c^d)===6&&!((c^d)&T[f-6])))){E[i].push(j);E[j].push(i);}
let top=[];
let z=0xc31fa11;function rng(){z^=z<<13;z^=z>>>17;z^=z<<5;return(z>>>0)/4294967296;}
for(let i=0;i<3000;i++){
 const L=Array.from({length:units.length},(_,k)=>k), q=[];
 const score=L.map(j=>E[j].length+15*rng());
 L.sort((a,b)=>score[a]-score[b]);const gone=new Uint8Array(units.length);
 for(let j of L)if(!gone[j]){q.push(j);for(let k of E[j])gone[k]=1;}
 if(q.length>top.length)top=q;
}
const K=new Set(top), dense=units.flatMap((c,i)=>pack(c,K.has(i)));
return {units,top,dense,n:units.length,edges:E.reduce((s,a)=>s+a.length,0)/2};
}
const D=make(),P=build(D);
assert.equal(P.n,128);assert.equal(P.edges,1344);assert.equal(P.top.length,32);
assert.equal(P.dense.length,2336);
assert.equal(new Set(P.dense.map(x=>x[0])).size,2336);
function pc(x){return x.toString(2).replace(/0/g,'').length;}
for(let i=0;i<P.dense.length;i++)for(let j=0;j<i;j++){
 const [a,x]=P.dense[i],[b,y]=P.dense[j],z=a^b,w=pc(z),m=D.T.map(t=>pc(t&z));
 assert(w>=4);
 if(w===4){
  const q=m.indexOf(4);assert(q>=0);
  const M=(f)=>f>=1&&f<6&&f-1===q;
  const S=(f)=>f>=6&&f<11&&f-6===q;
  const A=((x===0&&M(y))||(y===0&&M(x))||(x===11&&y===11&&q>=3)||(x===11&&S(y)&&q<3)||(y===11&&S(x)&&q<3));
  assert(A);
 }else if(w===5||w===7)assert(m.every(f=>f>=1));
 else if(w===6){assert.equal(m.filter(x=>x===2).length,3);
   if(x===y&&x>=6&&x<11)assert(m[x-6]>0);}
}
function guard(P,D){
const Q=[], T=D.T.map(w=>Array.from({length:20},(_,i)=>i).filter(i=>w>>i&1));
for(let i=0;i<4;i++)for(let b of [-2,2])Q.push([0,Array.from({length:4},(_,k)=>i===k?b:0)]);
for(let w=0;w<16;w++)Q.push([1+(w.toString(2).replace(/0/g,'').length&1),Array.from({length:4},(_,i)=>(w>>i&1)?-1:1)]);
const sig=(t,k)=>t===0?[1,0,5]:t<6?[(k===t-1?4:3),0,52]:t<11?[(k===t-6?3:2),0,25]:k>=3?[0,1,24]:[2,0,24];
function cv(a,b,u,v,p){
 const d=p[2];return [p[0]*a,p[1]*a,u[0]*b,u[1]*b,d,(p[0]+p[1]*Math.sqrt(6))*a/Math.sqrt(d),(u[0]+u[1]*Math.sqrt(6))*b/Math.sqrt(d)];
}
function sign(a,b){if(!a)return Math.sign(b);if(!b)return Math.sign(a);if(Math.sign(a)===Math.sign(b))return Math.sign(a);const A=BigInt(a),B=BigInt(b),u=A*A-6n*B*B;return a>0?(u>0n?1:u<0n?-1:0):(u>0n?-1:u<0n?1:0);}
const n=128,lo=-54,hi=54, pts=[];
for(let v=lo;v<=hi;v++)pts.push([n*n+2*n*v-v*v,n*n-2*n*v-v*v,n*n+v*v]);
const out=[], detailed=[];
function bad(c,p){
 let [x,y,d]=p;
 if(!c[4])return c[0]*x+c[2]*y>4*d;
 const A=c[0]*x+c[2]*y,B=c[1]*x+c[3]*y;
 if(!B)return A>0&&A*A>8*c[4]*d*d;
 return sign(A,B)>0&&sign(A*A+6*B*B-8*c[4]*d*d,2*A*B)>0;
}
const L=Array.from({length:5},(_,i)=>Q.map(([g,u])=>P.dense.map(([w,f])=>u.reduce((a,x,j)=>a+(w>>T[i][j]&1?-x:x),0))));
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 let h=[0,0,0],candidates=[];
 for(let a=0;a<24;a++)for(let b=0;b<24;b++){
  const f=Q[a][0]===0?4:2,g=Q[b][0]===0?4:2;
  let C=[[f,0,g,0,0,f/Math.SQRT2,g/Math.SQRT2]];
  for(let y=0;y<P.dense.length;y++){
   const v=P.dense[y][1],u=sig(v,i),z=sig(v,j);
   C.push(cv(L[i][a][y],L[j][b][y],z,v,u));
  }
  C.sort((x,y)=>y[5]-x[5]||y[6]-x[6]);let mn=-Infinity;
  C=C.filter(x=>{if(x[6]<=mn+1e-12)return false;mn=x[6];return true;});
  let A=-1,Z=-1;
  for(let k=0;k+1<pts.length;k++){
    const R=pts[k],S=pts[k+1];
    const tried=C.some(c=>{
      const cutoffA=2*Math.SQRT2*R[2],cutoffB=2*Math.SQRT2*S[2];
      if(c[5]*R[0]+c[6]*R[1]<cutoffA-1e-6||c[5]*S[0]+c[6]*S[1]<cutoffB-1e-6)return false;
      return bad(c,R)&&bad(c,S);
    });
    if(!tried){if(A<0)A=k;Z=k+1;}
  }
  if(A<0){h[0]++;continue;}
  const R=pts[A],S=pts[Z],k=R[0]*S[0]+R[1]*S[1]>R[2]*S[2]?1:2;
  h[k]++;candidates.push([a,b,A+lo,Z+lo,k]);
 }
 out.push([i,j,h,h[1]+2*h[2]]);detailed.push(candidates);
}
return {out,detailed};
}
const c=guard(P,D);
assert.deepEqual(c.out,[[0,1,[576,0,0],0],[0,2,[576,0,0],0],[0,3,[576,0,0],0],[0,4,[384,192,0],192],[1,2,[560,16,0],16],[1,3,[560,16,0],16],[1,4,[376,200,0],200],[2,3,[560,16,0],16],[2,4,[376,200,0],200],[3,4,[384,192,0],192]]);
assert.equal(c.out.reduce((s,a)=>s+a[3],0),832);
console.log(JSON.stringify({upgrades:P.top,dense:P.dense.length,edgeUpper:c.out,sum:c.out.reduce((s,a)=>s+a[3],0)}));

function balanced(P,D){
const Q=[], T=D.T.map(w=>Array.from({length:20},(_,i)=>i).filter(i=>w>>i&1));
for(let i=0;i<4;i++)for(let b of [-2,2])Q.push([0,Array.from({length:4},(_,k)=>i===k?b:0)]);
for(let w=0;w<16;w++)Q.push([1+(w.toString(2).replace(/0/g,'').length&1),Array.from({length:4},(_,i)=>(w>>i&1)?-1:1)]);
const sig=(t,k)=>t===0?[1,0,5]:t<6?[(k===t-1?4:3),0,52]:t<11?[(k===t-6?3:2),0,25]:k>=3?[0,1,24]:[2,0,24];
function cv(a,b,u,v,p){
 const d=p[2];return [p[0]*a,p[1]*a,u[0]*b,u[1]*b,d,(p[0]+p[1]*Math.sqrt(6))*a/Math.sqrt(d),(u[0]+u[1]*Math.sqrt(6))*b/Math.sqrt(d)];
}
function sign(a,b){if(!a)return Math.sign(b);if(!b)return Math.sign(a);if(Math.sign(a)===Math.sign(b))return Math.sign(a);const A=BigInt(a),B=BigInt(b),u=A*A-6n*B*B;return a>0?(u>0n?1:u<0n?-1:0):(u>0n?-1:u<0n?1:0);}
const n=128,lo=-54,hi=54, pts=[];
for(let v=lo;v<=hi;v++)pts.push([n*n+2*n*v-v*v,n*n-2*n*v-v*v,n*n+v*v]);
const out=[], detailed=[];
function bad(c,p){
 let [x,y,d]=p;
 if(!c[4])return c[0]*x+c[2]*y>4*d;
 const A=c[0]*x+c[2]*y,B=c[1]*x+c[3]*y;
 if(!B)return A>0&&A*A>8*c[4]*d*d;
 return sign(A,B)>0&&sign(A*A+6*B*B-8*c[4]*d*d,2*A*B)>0;
}
const L=Array.from({length:5},(_,i)=>Q.map(([g,u])=>P.dense.map(([w,f])=>u.reduce((a,x,j)=>a+(w>>T[i][j]&1?-x:x),0))));
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 let h=[0,0,0],candidates=[];
 for(let a=0;a<24;a++)for(let b=0;b<24;b++){
  const f=0,g=0;
  let C=[[f,0,g,0,0,f/Math.SQRT2,g/Math.SQRT2]];
  for(let y=0;y<P.dense.length;y++){
   const v=P.dense[y][1],u=sig(v,i),z=sig(v,j);
   C.push(cv(L[i][a][y],L[j][b][y],z,v,u));
  }
 if(!C.some(p=>bad(p,[1,1,1])))h[1]++;else h[0]++;
 }
 out.push([i,j,h,h[1]+2*h[2]]);detailed.push(candidates);
}
return {out,detailed};
}
const bal=balanced(P,D);
assert.deepEqual(bal.out,[[0,1,[512,64,0],64],[0,2,[512,64,0],64],[0,3,[512,64,0],64],[0,4,[448,128,0],128],[1,2,[480,96,0],96],[1,3,[488,88,0],88],[1,4,[440,136,0],136],[2,3,[488,88,0],88],[2,4,[440,136,0],136],[3,4,[512,64,0],64]]);
assert.equal(bal.out.reduce((s,a)=>s+a[3],0),928);
console.log(JSON.stringify({balanced:928,globalUnbalancedCap:360,fullScopeCap:19104}));
