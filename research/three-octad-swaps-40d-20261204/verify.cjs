#!/usr/bin/env node
"use strict";
const fs=require("node:fs"), zlib=require("node:zlib"), crypto=require("node:crypto"), assert=require("node:assert/strict");
const zip=fs.readFileSync(process.argv[2]);
assert.equal(crypto.createHash("sha256").update(zip).digest("hex"),"59b26be79dddd9bee52d1d42129676fcc28d090aec587d18cc4711caba003fd5");
function member(name){
 let e=zip.length-22;while(e>=0&&zip.readUInt32LE(e)!==0x06054b50)e--;assert(e>=0);
 let p=zip.readUInt32LE(e+16);
 for(let i=0;i<zip.readUInt16LE(e+10);i++){
  assert.equal(zip.readUInt32LE(p),0x02014b50);
  const a=zip.readUInt16LE(p+28),b=zip.readUInt16LE(p+30),c=zip.readUInt16LE(p+32);
  if(zip.subarray(p+46,p+46+a).toString()===name){
   const f=zip.readUInt32LE(p+42);assert.equal(zip.readUInt32LE(f),0x04034b50);
   const s=f+30+zip.readUInt16LE(f+26)+zip.readUInt16LE(f+28), bytes=zip.subarray(s,s+zip.readUInt32LE(p+20));
   assert.equal(zip.readUInt16LE(p+10),8);const out=zlib.inflateRawSync(bytes);assert.equal(out.length,zip.readUInt32LE(p+24));return out.toString();
  }p+=46+a+b+c;
 }throw Error(name);
}
const L=member("kissing-40-1139175-certificate.txt").split(/\r?\n/);
const C=40, O=L.slice(L.findIndex(s=>s.startsWith("supports "))+1,L.indexOf("stars")).filter(Boolean).map(BigInt).map(x=>Array.from({length:C},(_,j)=>j).filter(j=>x>>BigInt(j)&1n));
const N=O.length;assert.equal(N,4267);assert(O.every(a=>a.length===8));
const c=Array.from({length:41},()=>new Uint32Array(9));for(let i=0;i<=40;i++){c[i][0]=1;for(let j=1;j<=8&&j<=i;j++)c[i][j]=(i?c[i-1][j]+c[i-1][j-1]:0);}
const P=new Uint16Array(c[40][5]);
const F=new Int16Array(C**4),S=new Int16Array(C**4),Z=new Int16Array(C**4),H=new Int16Array(C**4);
const key=(c,x,y,z)=>((c*C+x)*C+y)*C+z;
for(let id=0;id<N;id++){
 const a=O[id];
 for(let i=0;i<4;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<6;k++)for(let l=k+1;l<7;l++)for(let m=l+1;m<8;m++){
  const t=c[a[i]][1]+c[a[j]][2]+c[a[k]][3]+c[a[l]][4]+c[a[m]][5];assert(!P[t]);P[t]=id+1;
 }
 for(const h of a){const l=a.filter(x=>x!==h);for(let i=0;i<5;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<7;k++){
  const t=key(h,l[i],l[j],l[k]),p=id+1;if(!F[t])F[t]=p;else if(!S[t])S[t]=p;else if(!Z[t])Z[t]=p;else H[t]=p;
 }}
}
const star={},freq=[0,0,0,0];
for(let c=0;c<C;c++)for(let i=0;i<37;i++)if(i!==c)for(let j=i+1;j<38;j++)if(j!==c)for(let k=j+1;k<39;k++)if(k!==c&&!H[key(c,i,j,k)])loop:for(let h=k+1;h<40;h++)if(h!==c){
 let u=0,v=0,w=0;for(const z of [key(c,i,j,k),key(c,i,j,h),key(c,i,k,h),key(c,j,k,h)]){if(H[z])continue loop;for(const x of [F[z],S[z],Z[z]]){if(!x||x===u||x===v||x===w)continue;if(!u)u=x;else if(!v)v=x;else if(!w)w=x;else continue loop;}}
 const d=[u,v,w].filter(Boolean).map(x=>x-1).sort((a,b)=>a-b);
 (star[d.join(",")]??=[]).push([c,[i,j,k,h]]);freq[d.length]++;
}
assert.deepEqual(freq,[8,28,56,268]);
const by={},actual=O.map(a=>a.join());const stack=[];let nodes=0;
function walk(x,f,g,h){
 const n=stack.length;if(n===8){assert(f);if(!g&&actual[f-1]===stack.join())return;const q=[f,g,h].filter(Boolean).map(x=>x-1).sort((a,b)=>a-b).join(",");(by[q]??=[]).push(stack.slice());return;}
 const d=[];for(let i=0;i<n-3;i++)for(let j=i+1;j<n-2;j++)for(let h=j+1;h<n-1;h++)for(let k=h+1;k<n;k++)d.push(c[stack[i]][1]+c[stack[j]][2]+c[stack[h]][3]+c[stack[k]][4]);
 loop:for(let a=x;a<=40-(8-n);a++){nodes++;let u=f,v=g,w=h;for(const z of d){const x=P[z+c[a][5]];if(!x||x===u||x===v||x===w)continue;if(!u)u=x;else if(!v)v=x;else if(!w)w=x;else continue loop;}stack.push(a);walk(a+1,u,v,w);stack.pop();}
}
walk(0,0,0,0);assert.equal(nodes,21074457);
const groups=Array.from({length:4},()=>[]);
for(const [k,l] of Object.entries(by)){const d=k.split(",").map(Number);groups[d.length].push(d);}
const count=groups.map(G=>G.reduce((s,d)=>s+by[d.join(",")].length,0));
assert.deepEqual(count,[0,16,676,2450]);
assert(groups[1].every(d=>by[d[0]].length===1));
const inter=(a,b)=>a.filter(x=>b.includes(x)).length;
const compat=([x,A],[y,B])=>x===y?inter(A,B)===0:2*(Number(A.includes(y))+Number(B.includes(x)))+inter(A,B)<=4;
function maxRecip(F){
 const P=[];for(let i=0;i<F.length;i++)for(let j=0;j<i;j++){const [x,A]=F[i],[y,B]=F[j];if(A.includes(y)&&B.includes(x)&&compat(F[i],F[j]))P.push([i,j]);}
 let best=0;
 const adj=P.map(a=>P.map(b=>a.every(x=>b.every(y=>x===y||compat(F[x],F[y])))));
 function go(n,V){best=Math.max(best,n);while(V.length+n>best){const x=V.shift();go(n+1,V.filter(v=>adj[x][v]));}}
 go(0,P.map((_,j)=>j));return best;
}
assert.equal(maxRecip(star[""]),4);
const outcomes=[{}, {},{},{}];
for(let k=1;k<=3;k++){
 const del=new Set(groups[k].map(a=>a.join(","))),st=(...sets)=>{const a=[...new Set(sets.flat())].sort((a,b)=>a-b);if(a.length===k)del.add(a.join(","));};
 if(k===2)groups[1].forEach((a,i)=>groups[1].slice(0,i).forEach(b=>st(a,b)));
 if(k===3){groups[1].forEach((a,i)=>groups[1].slice(0,i).forEach((b,j)=>groups[1].slice(0,j).forEach(c=>st(a,b,c))));groups[2].forEach((a,i)=>{groups[1].forEach(b=>st(a,b));groups[2].slice(0,i).forEach(b=>st(a,b));});}
 for(const s of del){const D=s.split(",").map(Number),A=[],F=[];
  for(let m=0;m<1<<D.length;m++){const d=D.filter((_,k)=>m>>k&1).join(",");F.push(...star[d]??[]);if(m)for(const a of by[d]??[])A.push({a,n:d.split(",").length});}
  const book=(x)=>{if(x.length===k){
   if(k>=2)assert(x.every(v=>v.n===1));
   const a=x.map(v=>v.a), R=F.filter(([c,L])=>a.every(o=>2*Number(o.includes(c))+inter(o,L)<=4));
   const initial=new Set(star[""].map(v=>JSON.stringify(v)));
   assert(R.every(v=>initial.has(JSON.stringify(v))));
   const p=maxRecip(R);
   assert(p<=4);outcomes[k][p]=(outcomes[k][p]??0)+1;return;}
   const candidates=x.length?A.slice(A.indexOf(x.at(-1))+1):A;
   for(const o of candidates)if(x.every(v=>inter(v.a,o.a)<=4))book(x.concat(o));
  };book([]);
 }
}
assert.deepEqual(outcomes[2],{2:24,3:68,4:28});assert.deepEqual(outcomes[3],{1:32,2:216,3:256,4:56});
console.log(JSON.stringify({retainedOctads:N,oldTemplates:freq[0],bornTemplateCounts:freq,alternativeSupportCounts:count,outcomes,pass:true},null,2));
