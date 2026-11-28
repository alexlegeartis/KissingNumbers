// node replay.cjs, exact integer comparisons only.
const assert=require('node:assert/strict');
function run(){
const G=[...Array(12).keys()].map(j=>((1+2+32+64+128+512+2048)<<j)|(1<<23)), W=[0];
for(let x of G){let n=W.length;for(let i=0;i<n;i++)W.push(W[i]^x);}
function B(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const T=W.filter(w=>(w&15)===15&&B(w)===8).map(w=>w>>>4).sort((a,b)=>a-b);
const pairs=new Set;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.add(T[i]|T[j]);
const octads=W.filter(w=>(w&15)===0&&B(w)===8).map(w=>w>>>4);
const trans=octads.filter(w=>!pairs.has(w));
assert.equal(octads.length,130);assert.equal(trans.length,120);
for (const x of trans){for(const t of T)assert(B(x&t)<=2);
  for(const w of W)assert.equal(B((w>>>4)&x)%2,0);}
assert(4*20*20<=208*8 && 4*16*16<=208*8);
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
return {centres:centres.length,changed:changed.size,dense:S.length,ties,losses,total,partial:17400+S.length-total,T};
}
const r=run();
assert.equal(r.centres,256);assert.equal(r.changed,1280);assert.equal(r.dense,2304);
assert.equal(r.ties,9984);assert.equal(r.total,1280);assert.equal(r.partial,18424); 
console.log(JSON.stringify(r));
