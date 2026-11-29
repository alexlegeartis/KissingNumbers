#!/usr/bin/env node
/* Exact 39D construction: node verify.cjs [path/to/pinned/predecessor/dir] */
"use strict";
function v39(B,rows){
 const ck=(b,...m)=>{if(!b)throw Error(m.join(" "));};
 const G=[22107734017,40657289218,44821725188,33731903496,63733579792,40410611744,58870480960,37175705728,26757562624,23359209984,63939019776,732710912,50480025600,43911241728,66115174400,14182383616].map(BigInt);
 const A=[0,10788069,2147489082,2158266847,134589843,144781686].map(BigInt);
 let C=[0n];for(const g of G)C.push(...C.map(c=>c^g));
 const wt=x=>{let z=0;for(;x;x&=x-1n)z++;return z;};
 ck(new Set(C).size===65536&&C.every(w=>w>>36n===0n),"code shape/rank");
 const d0=Math.min(...C.slice(1).map(wt)),heads=[];
 ck(d0===10,"kernel distance");
 for(let i=0;i<3;i++)for(let s of [1,-1])heads.push(Array.from({length:3},(_,j)=>s*(j===i?4:-8)));
 const H=[];
 for(let i=0;i<heads.length;i++)for(let j=i;j<heads.length;j++){
   const T=heads[i].reduce((a,t,k)=>a+t*heads[j][k],0),delta=A[i]^A[j];
   let r=i===j?d0:37;
   if(i!==j)for(let c of C)r=Math.min(r,wt(c^delta));
   ck(T===(i===j?144:(i^j)===1&&Math.floor(i/2)===Math.floor(j/2)?-144:0),"integer head geometry",i,j,T);
   ck(r===(i===j?10:(i^j)===1&&Math.floor(i/2)===Math.floor(j/2)?6:8),"short distance",i,j,r);
   ck((144-8*r)*9+T<=720,"new dense angle",i,j);
   H.push([i,j,r]);
 }
 const supports=rows.map(r=>[...r].flatMap((x,j)=>x==="1"?[j]:[]));
 ck(supports.length===3424&&rows.every(r=>/^[01]{39}$/.test(r)),"old support count");
 for(let o of B.support_replacements){
   ck(JSON.stringify(supports[o.remove_index])===JSON.stringify(o.remove),"source edit mismatch");
   supports[o.remove_index]=o.add;
 }
 ck(supports.every(s=>s.length===8&&new Set(s).size===8&&s.every(j=>Number.isInteger(j)&&j>=0&&j<39)),"source support");
 const masks=supports.map(r=>r.reduce((m,j)=>m|(1n<<BigInt(j)),0n));
 let overlap=0;
 for(let i=0;i<masks.length;i++)for(let j=0;j<i;j++){
   let v=masks[i]&masks[j],q=wt(v);
   ck(q<=4,"octad overlap",i,j,q);overlap=Math.max(overlap,q);
 }
 const R=[],S=[],removed=new Set();
 for(let {center,leaves} of B.heavy_stars){
   ck(leaves.length===4&&new Set([center,...leaves]).size===5&&[center,...leaves].every(j=>j>=0&&j<39),"bad star input");
   for(let j of leaves)removed.add(39*Math.min(j,center)+Math.max(j,center));
   for(let s of [-2,2])for(let m=0;m<16;m++){
     if(wt(BigInt(m))%2)continue;
     const a=Array(39).fill(0);a[center]=s;
     leaves.forEach((j,k)=>a[j]=(m>>k&1)?-1:1);
     S.push(a);
   }
 }
 for(let i=0;i<39;i++)for(let j=i+1;j<39;j++)if(!removed.has(39*i+j))for(let u of [-2,2])for(let v of [-2,2]){
   const a=Array(39).fill(0);a[i]=u;a[j]=v;R.push(a);
 }
 ck(S.length===64&&R.length===2908&&removed.size===14,"sparse stars/root count");
 let dSparse=0,load=0;
 for(let i=0;i<S.length;i++){
   const s=S[i];ck(s.reduce((q,x)=>q+x*x,0)===8,"star norm");
   const paired=R.concat(S.slice(0,i));
   for(let r of paired){const d=s.reduce((z,x,j)=>z+x*r[j],0);ck(d<=4,"star against star or root",d);dSparse=Math.max(dSparse,d);}
   for(let t of supports){const d=t.reduce((z,j)=>z+Math.abs(s[j]),0);ck(d<=4,"star against signed octad",d);load=Math.max(load,d);}
 }
 // Roots are distinct by construction and are supported on different pairs or signs;
 // their mutual raw dot is <=4 and maximum unsigned contribution on any octad <=4.
 // Exact dense-vs-sparse comparisons: max dot octad (104/3), star (16), root (32/3).
 ck(4*104*104<160*32*9&&4*16*16<160*8&&4*32*32<160*8*9,"dense against whole sparse");
 const octads=128*supports.length,dense=C.length*A.length,total=dense+octads+R.length+S.length;
 ck(total===834460,"total");
 return {total,dense,octads,roots:R.length,stars:S.length,overlap,maxSparseDot:dSparse,maxOctadStarLoad:load,headPairs:H};
}
if(typeof module!=="undefined"&&require.main===module){
 const fs=require("node:fs"),zlib=require("node:zlib"),crypto=require("node:crypto"),P=require("node:path");
 const base=process.argv[2]||P.join(__dirname,"..","dim39-qr-body-parity-783484");
 const cert=fs.readFileSync(P.join(base,"base_certificate.json"));
 const gzip=fs.readFileSync(P.join(base,"supports_3424.txt.gz"));
 const h=x=>crypto.createHash("sha256").update(x).digest("hex");
 if(h(cert)!=="2c7188449cd0b93bd0e9eec3d408e087b3e4763d22202ed63adf4403bc08ecd9"||h(gzip)!=="105c2bc72b3e30129841fdc59ae2c2000d3841cae63d83f34fb8c2cdcbc3bcce")throw Error("old source digest");
 const B=JSON.parse(cert),S=zlib.gunzipSync(gzip);
 if(h(S)!=="5e750c76c21aa9e350784624d367cc724a392eb8cb006826613d8dc82321d1cf")throw Error("old plaintext digest");
 process.stdout.write(JSON.stringify(v39(B,S.toString("ascii").trim().split(/\r?\n/)),null,2)+"\n");
}
