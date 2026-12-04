"use strict";
const fs=require("node:fs"),assert=require("node:assert/strict"),crypto=require("node:crypto");
const data=fs.readFileSync(process.argv[2]);
assert.equal(crypto.createHash("sha256").update(data).digest("hex"),"6112fac7b6032e7a97b79e4e0aaebfe0b7871210bc02db628a72a867ad8d18f4");
const L=data.toString("utf8").trimEnd().split(/\r?\n/);
assert.equal(L[L.indexOf("dense_positions")+1],Array.from({length:32},(_,i)=>i).join(" "));
assert.equal(L[L.indexOf("dense_shift")+1],"0");
const matrix=text=>{const b=new Array(32).fill(0);let r=0;
 for(let x of text){for(let j=31;j>=0;j--)if(x>>>j&1){if(b[j])x=(x^b[j])>>>0;else{b[j]=x>>>0;r++;break;}}}
 return [b,r];};
const gen=L[L.indexOf("dense_generator")+1].split(" ").map(Number);
const [B,k]=matrix(gen);assert.equal(k,17);
const wt=w=>{let n=0;while(w){w=(w&(w-1))>>>0;n++;}return n;};
let W=[0];for(const z of gen)W=W.concat(W.map(w=>(w^z)>>>0));
assert.equal(new Set(W).size,1<<17);
let cover=0;
for(const w of W)if(w&&wt(w)===8)cover=(cover|w)>>>0;
assert.equal(cover,0xffffffff);
assert(568<2*289 && 681<2*361);

const F=Array.from({length:32},(_,i)=>i).filter(i=>!B[i]);
const red=x=>{for(let j=31;j>=0;j--)if(B[j]&&(x>>>j&1))x=(x^B[j])>>>0;return F.reduce((s,j,k)=>s+((x>>>j&1)<<k),0);};
const cols=Array.from({length:32},(_,i)=>red(2**i));
const ds=new Int8Array(1<<15).fill(-1),Q=[0];ds[0]=0;
for(let i=0;i<Q.length;i++)for(const c of cols){const y=Q[i]^c;if(ds[y]>=0)continue;ds[y]=ds[Q[i]]+1;Q.push(y);}
assert.equal(Q.length,1<<15);
const hist=[];for(const z of ds)hist[z]=(hist[z]||0)+1;
assert.deepEqual(hist,[1,32,496,4960,15109,11392,778]);
const f=L.findIndex(x=>x.startsWith("supports ")),g=L.indexOf("sparse");
const O=L.slice(f+1,g).filter(x=>/^\d+ [01]$/.test(x)).map(x=>BigInt(x.split(" ")[0]));
assert.equal(O.length,1837);assert.equal(new Set(O).size,1837);
const H=O.filter(x=>x>>32n&1n).map(x=>Number(x&0xffffffffn));assert.equal(H.length,420);
const [_,rank]=matrix(H);assert.equal(rank,32);
const sparse=new Set(L.slice(g+1).filter(Boolean));
assert.equal(sparse.size,4380);
for(let j=0;j<32;j++)for(const x of [4,-4])for(const y of [4,-4])assert(sparse.has(j+"="+x+" 32="+y));
assert(400>8*32 && 400===8*(32+18));
assert(16*18>12*12); // 4 sqrt(18) > 12, for root loss at the minimum h
assert(14*14*34>13*13); // high head bound follows directly from (7+sqrt(34))^2>96
console.log(JSON.stringify({pass:true,coveringRadius:hist.length-1,syndromeCounts:hist,headOctads:H.length,headParityRank:rank,signedHeadRoots:128,maximumNewUniformRays:4,minimumRootPriceForAny:32},null,2));
