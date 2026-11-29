#!/usr/bin/env node
/* Verify the radial square lift in 38D. Usage: node verify.cjs dim38_witness.npz
 * Carder v2's original immutable NPZ is required; it is not redistributed here.
 * Dense generator: Grassl, https://www.codetables.de/BKLC/BKLC.php?q=2&n=36&k=16.
 */
"use strict";
function b64(str){const t="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",out=[];str=str.replace(/\s/g,"");for(let i=0;i<str.length;i+=4){const w=(t.indexOf(str[i])<<18)|(t.indexOf(str[i+1])<<12)|(Math.max(t.indexOf(str[i+2]),0)<<6)|Math.max(t.indexOf(str[i+3]),0);out.push(w>>>16);if(str[i+2]!=="=")out.push((w>>>8)&255);if(str[i+3]!=="=")out.push(w&255);}return new Uint8Array(out);}
function inf(b) {
 let i=0,out=[];const read=n=>{let x=0;for(let k=0;k<n;k++,i++)x|=(b[i>>3]>>(i&7)&1)<<k;return x;};
 function huff(a){const z=Array(16).fill(0),x=Array(16).fill(0),j=Array.from({length:16},()=>[]);for(let m of a)if(m)z[m]++;
  for(let k=1;k<16;k++)x[k]=(x[k-1]+z[k-1])*2;
  for(let t=0;t<a.length;t++){let k=a[t];if(k)j[k][x[k]++]=t;}
  return ()=>{let c=0;for(let k=1;k<16;k++){c=c*2+read(1);const y=j[k][c];if(y!==undefined)return y;}throw Error("Huffman");};
 }
 do{var end=read(1);let m=read(2),a,b;
 if(!m){i=(i+7)&~7;let u=read(16),v=read(16);if(u+v!==65535)throw Error("stored");for(let k=0;k<u;k++)out.push(read(8));continue;}
 if(m===1){a=huff(Array.from({length:288},(_,k)=>k<144?8:k<256?9:k<280?7:8));b=huff(Array(32).fill(5));}
 else if(m===2){let l=read(5)+257,h=read(5)+1,r=read(4)+4;
  let sl=Array(19).fill(0);[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15].slice(0,r).forEach(j=>sl[j]=read(3));
  let d=huff(sl),T=[];while(T.length<l+h){let s=d();if(s<16)T.push(s);else{let n=[3,3,11][s-16]+read([2,3,7][s-16]);while(n--)T.push(s===16?T.at(-1):0);}}
  a=huff(T.slice(0,l));b=huff(T.slice(l));
 }else throw Error("bad block");
 for(;;){let y=a();if(y===256)break;if(y<256){out.push(y);continue;}
  let k=y-257,e=(k>=8&&k<28?(k-4)>>2:0),l0=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258][k]+read(e);
  let z=b(),f=z>3?(z>>1)-1:0, dist=(z<4?z+1:1+((2+(z&1))<<f))+read(f);
  while(l0--)out.push(out[out.length-dist]);
 }
 }while(!end);
 return new Uint8Array(out);
}
function unzip(z){const D=new DataView(z.buffer,z.byteOffset,z.byteLength),u16=k=>D.getUint16(k,true),u32=k=>D.getUint32(k,true),files={};let e=z.length-22;while(u32(e)!==0x06054b50)e--;let p=u32(e+16);
 for(let i=0;i<u16(e+10);i++){if(u32(p)!==0x02014b50)throw Error("directory");const m=u16(p+10),cl=u32(p+20),un=u32(p+24),fn=u16(p+28),fx=u16(p+30),fc=u16(p+32),o=u32(p+42);const name=String.fromCharCode(...z.slice(p+46,p+46+fn)),k=o+30+u16(o+26)+u16(o+28);const raw=z.slice(k,k+cl),w=m===0?raw:m===8?inf(raw):null;if(w?.length!==un)throw Error("ZIP file");files[name]=w;p+=46+fn+fx+fc;}
 return files;}
function np(r){
 const D=new DataView(r.buffer,r.byteOffset,r.byteLength),n=r[6]===1?D.getUint16(8,true):D.getUint32(8,true),start=r[6]===1?10:12;
 const h=String.fromCharCode(...r.slice(start,start+n)),type=h.match(/'descr': '([^']+)'/)[1],shape=h.match(/'shape': \(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number);
 const s=+type.slice(2);const f=(s===8?"getBig":"get")+(type[1]==="i"?"Int":"Uint")+(s*8);
 return {shape,a:Array.from({length:(r.length-n-start)/s},(_,i)=>Number(D[f](start+n+i*s,true)))};
}



function verify(D){
 const ck=(cond,...msg)=>{if(!cond)throw Error(msg.join(" "));};
 const generators=[22107734017,40657289218,44821725188,33731903496,63733579792,40410611744,58870480960,37175705728,26757562624,23359209984,63939019776,732710912,50480025600,43911241728,66115174400,14182383616].map(BigInt);
 const u=144977367n,v=2282006927n,reps=[0n,u,v,u^v];
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 let code=[0n];for(let g of generators)code.push(...code.map(x=>x^g));
 ck(code.length===65536&&new Set(code).size===65536&&code.every(x=>x>>36n===0n),"rank or support");
 const d=Array.from({length:4},()=>37),hist=Array.from({length:4},()=>Array(37).fill(0));
 for(let i=0;i<code.length;i++)for(let c=0;c<4;c++){
   let w=pop(code[i]^reps[c]);hist[c][w]++;
   if(i||c)d[c]=Math.min(d[c],w);
 }
 ck(d.join()==="10,8,8,6","distance",d);
 const S=D["supports.npy"],T=D["stars.npy"],R=D["roots.npy"];
 ck(S.shape.join()==="3088"&&T.shape.join()==="424,38"&&R.shape.join()==="2448,38","sparse shapes");
 const supports=S.a.map(BigInt);
 ck(new Set(supports).size===3088&&supports.every(x=>x>>38n===0n&&pop(x)===8),"sparse supports");
 let overlap=0,load=0,maxSparse=0;
 for(let i=0;i<supports.length;i++)for(let j=0;j<i;j++){
   let z=supports[i]&supports[j],w=0;for(;z;z&=z-1n){w++;if(w===5)break;}
   ck(w<=4,"incompatible octad supports",i,j);overlap=Math.max(overlap,w);
 }
 const bits=Array.from({length:38},(_,i)=>1n<<BigInt(i));
 const rows=[];
 for(let k=0;k<2;k++){
  const A=k?R:T;
  for(let i=0;i<A.shape[0];i++){
    const row=A.a.slice(38*i,38*(i+1)),z=row.flatMap((a,j)=>a?[[j,a]]:[]);
    ck(z.reduce((a,[,q])=>a+q*q,0)===8&&z.length===(k?2:5)&&z.filter(([,q])=>Math.abs(q)===2).length===(k?2:1)&&z.every(([,q])=>Math.abs(q)<=2),"root or star shape",k,i);
    const w=z.map(([j,a])=>[bits[j],Math.abs(a)]);
    for(let m=0;m<supports.length;m++){
       let p=0,s=supports[m];for(const [b,a] of w)if(s&b)p+=a;
       ck(p<=4,"octad against sparse",k,i,m,p);load=Math.max(load,p);
    }
    for(let m=0;m<rows.length;m++){
      let p=0;for(const [j,a] of z)p+=a*rows[m][j];
      ck(p<=4,"sparse pair",k,i,m,p);maxSparse=Math.max(maxSparse,p);
    }
    rows.push(row);
   }
 }
 // The maximum dot for any octad is attained by putting both head entries in its support.
 // dot <= 24 + 8 sqrt(2); for a star dot <= 6 + 6 sqrt(2);
 // for a root dot <= 8 sqrt(2).  The squared tests use sqrt(2)<3/2.
 ck(704+384*(3/2)===32*160/4,"universal octad half-angle"); // strict since sqrt(2)<3/2
 ck(108+72*(3/2)<8*160/4,"universal star half-angle");
 ck(128<8*160/4,"universal root half-angle");
 for(let i=0;i<4;i++)for(let j=i;j<4;j++){
   const k=i^j, headDot=k===0?16:k===3?-16:0;
   ck(144-8*d[k]+headDot<=80,"new dense angle",i,j);
 }
 const sparse=3088*128+424+2448,dense=4*65536;
 ck(sparse===398136&&sparse+dense===660280,"count");
 return {generators:generators.map(String),representatives:reps.map(String),distances:d,minMultiplicity:d.map((x,c)=>hist[c][x]),overlap,maxOctadSparseUnsigned:load,maxSparseDot:maxSparse,sparse,dense,total:sparse+dense};
}
if(typeof module!=="undefined"&&require.main===module){
 const fs=require("node:fs"), crypto=require("node:crypto");
 if(process.argv.length!==3)throw Error("usage: node verify.cjs path/to/dim38_witness.npz");
 const data=fs.readFileSync(process.argv[2]);
 if(crypto.createHash("sha256").update(data).digest("hex")!=="eeed0d56ec318e178957881937ec1530bd4795d99b7b592474a8c95e312aeaed")throw Error("unexpected Carder v2 NPZ SHA-256");
 const D=Object.fromEntries(Object.entries(unzip(data)).map(([k,v])=>[k,np(v)]));
 process.stdout.write(JSON.stringify(verify(D),null,2)+"\n");
}
