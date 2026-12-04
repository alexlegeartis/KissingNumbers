#!/usr/bin/env node
// Replay with the publicly attributed Carder constant-weight support file.
"use strict";
const fs=require("node:fs"), assert=require("node:assert/strict");
const original=fs.readFileSync(process.argv[2],"utf8").trim().split(/\r?\n/).map((line,i)=>{const a=line.trim().split(/\s+/).map(Number);assert(a.length===8 && new Set(a).size===8 && a.every(x=>Number.isSafeInteger(x)&&x>=0&&x<38),"bad octad "+(i+1));return a;});
const mask=a=>a.reduce((s,j)=>s|1n<<BigInt(j),0n);
const codeWords=original.map(a=>mask(a).toString(16).toUpperCase().padStart(10,"0"));
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let h=14695981039346656037n;
for(const ch of codeWords.join("\n")+"\n") h=BigInt.asUintN(64,(h^BigInt(ch.charCodeAt(0)))*1099511628211n);
assert.equal(h.toString(16),"18d60f5cc50ccb98");
assert.equal(codeWords.length,3106);
assert.equal(new Set(codeWords).size,3106);
const octs=codeWords.map(w=>BigInt("0x"+w));
const swaps=[[[1,11,12,19,24,25,33,34],[1,12,19,24,25,33,34,37]],[[0,4,15,29,30,33,34,36],[0,10,15,18,29,30,33,34]],[[9,11,12,14,18,21,24,34],[9,11,12,14,18,24,34,37]]];
for(const [before,after] of swaps){const j=octs.indexOf(mask(before));assert(j>=0);assert(!octs.includes(mask(after)));octs[j]=mask(after);}
assert.equal(new Set(octs).size,3106);
assert(octs.every(w=>w>>38n===0n&&pop(w)===8));
const bit=Array.from({length:38},(_,k)=>1n<<BigInt(k));
let octOverlap=0;
for(let i=0;i<octs.length;i++)for(let j=0;j<i;j++){
 const z=pop(octs[i]&octs[j]); assert(z<=4); octOverlap=Math.max(octOverlap,z);
}
const gen=[22107734017,40657289218,44821725188,33731903496,63733579792,40410611744,58870480960,37175705728,26757562624,23359209984,63939019776,732710912,50480025600,43911241728,66115174400,14182383616].map(BigInt);
let K=[0n]; for(const g of gen)K=K.concat(K.map(w=>w^g));
assert.equal(new Set(K).size,65536); assert(K.every(w=>w>>36n===0n));
const a=144977367n,b=2282006927n, reps=[0n,a,b,a^b];
const d=reps.map((u,j)=>K.reduce((m,w,i)=>i||j?Math.min(m,pop(w^u)):m,37));
assert.deepEqual(d,[10,8,8,6]);
for(let i=0;i<4;i++)for(let j=i;j<4;j++){ const t=i^j;assert(144-8*d[t]+(t===0?16:t===3?-16:0)<=80);}
const choices=[[2,[17,23,24,37]],[37,[2,9,20,25]],[4,[3,27,28,36]],[36,[4,8,33,34]],[10,[17,20,31,36]],[36,[9,10,14,24]],[26,[2,7,31,37]],[37,[3,12,26,33]],[33,[0,9,24,36]],[36,[11,13,16,17]],[11,[12,21,34,36]],[37,[7,11,15,34]],[11,[1,19,33,37]]];
const stars=[];
for(const [i,L] of choices)for(const s of [-1,1])for(let q=0;q<16;q++)if(pop(BigInt(q))%2===0){
 const x=new Int8Array(38);x[i]=2*s;L.forEach((j,k)=>x[j]=(q>>k)&1?-1:1);stars.push(x);
}
assert.equal(stars.length,208);assert.equal(new Set(stars.map(x=>x.join())).size,208);
const dot=(a,b)=>a.reduce((z,x,k)=>z+x*b[k],0);
let starDot=0, octadStar=0, rootStar=0;
for(let i=0;i<stars.length;i++){
 const x=stars[i];assert.equal(dot(x,x),8);
 for(let j=0;j<i;j++){const v=dot(x,stars[j]); assert(v<=4);starDot=Math.max(starDot,v);}
 for(const w of octs){
  let load=0;for(let k=0;k<38;k++)if((w&bit[k])!==0n)load+=Math.abs(x[k]);
  assert(load<=4);octadStar=Math.max(octadStar,load);
 }
}
let removed=0,retained=0;
for(let i=0;i<38;i++)for(let j=i+1;j<38;j++)for(const p of [-2,2])for(const q of [-2,2]){
 const m=stars.reduce((z,x)=>Math.max(z,p*x[i]+q*x[j]),-8);
 if(m>4)removed++;else{retained++;rootStar=Math.max(rootStar,m);}
}
// Dense-to-sparse: squared bounds using sqrt(2)<3/2 (strict for octads).
assert.equal(704+384*(3/2),32*160/4);
assert(108+72*(3/2)<8*160/4);assert(128<8*160/4);
assert.equal(removed,180);assert.equal(retained,2632);
const lower=128*octs.length+4*K.length+retained+stars.length;
assert.equal(lower,662552);
console.log(JSON.stringify({lower,octOverlap,d,starDot,octadStar,rootStar,stars:stars.length,removed,retained},null,2));
