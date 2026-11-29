// Usage: node verify.cjs /path/to/Takhanov/version2/certificates/data [mask 0..1023]
// Default reports the exact classes; a mask also emits its 104 replacement rows.
const fs=require("node:fs"), assert=require("node:assert/strict"), crypto=require("node:crypto");
const dir=process.argv[2]; if(!dir)throw Error("supply Takhanov certificates/data directory");
const read=(name,sha)=>{const b=fs.readFileSync(dir+"/"+name);
 if(crypto.createHash("sha256").update(b).digest("hex")!==sha)throw Error("wrong input "+name);
 return b;};
const b=JSON.parse(read("d26_blocks.json","5018425664146ee2ace418021537b8b13863fc57c7dc64376ab6f9e811aa5162").toString());
const bytes=read("d26_certificate.npz","35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec");
const raw=Object.fromEntries(Object.entries(readNpz(new Uint8Array(bytes))).map(([n,v])=>[n,parseNpy(v)]));
function readNpz(B){
 const dv=new DataView(B.buffer);const U=(i,k=4)=>k===4?dv.getUint32(i,true):dv.getUint16(i,true),asc=(u)=>String.fromCharCode(...u);
 let e=B.length-22;while(e>=0&&U(e)!==0x06054b50)e--;const n=U(e+10,2),out={};let i=U(e+16);
 for(let j=0;j<n;j++){
  if(U(i)!==0x02014b50)throw Error("central");
  const method=U(i+10,2),cl=U(i+20),ul=U(i+24),nl=U(i+28,2),ex=U(i+30,2),com=U(i+32,2),off=U(i+42);
  const name=asc(B.slice(i+46,i+46+nl));if(U(off)!==0x04034b50)throw Error("local");
  const start=off+30+U(off+26,2)+U(off+28,2);
  out[name]=method===0?B.slice(start,start+cl):new Uint8Array(require('node:zlib').inflateRawSync(B.subarray(start,start+cl)));
  i+=46+nl+ex+com;
 }
 return out;
}
function parseNpy(B){
 const dv=new DataView(B.buffer);if(B[0]!==147)throw Error("magic");const n=B[6]===1?dv.getUint16(8,true):dv.getUint32(8,true),q=B[6]===1?10:12;
 const hdr=String.fromCharCode(...B.subarray(q,q+n));const dt=hdr.match(/'descr': '([^']+)'/)[1],shape=hdr.match(/'shape': \(([^)]*)\)/)[1].split(",").map(w=>w.trim()).filter(Boolean).map(Number);
 let start=q+n,k=Number(dt.slice(2)),sz=shape.reduce((a,b)=>a*b,1),data=[];
 for(let j=0;j<sz;j++){const i=start+j*k;data.push(dt.endsWith("i1")?dv.getInt8(i):dt.endsWith("i2")?dv.getInt16(i,true):dt.endsWith("i4")?dv.getInt32(i,true):dt.endsWith("i8")?Number(dv.getBigInt64(i,true)):dt.endsWith("f8")?dv.getFloat64(i,true):dt.endsWith("u1")?dv.getUint8(i):0);}
 return {dt,shape,data};
}
const K=b.kernel_coordinate_indices,J=Array.from({length:24},(_,i)=>i).filter(i=>!K.includes(i));
const F=b.frame_rows, T=b.template_numerators_and_denominators, B=b.five_coordinate_supports;
const dot=(x,y)=>x.reduce((a,v,i)=>a+v*y[i],0);
const pop=(x)=>{let n=0;while(x){x&=x-1;n++;}return n;};
const ax=Array.from({length:24},(_,i)=>i),C=[0];
for(let i=0;i<12;i++){const q=[0,2,4,5,6,10,11].reduce((s,j)=>s|(1<<((i+j)%23)),1<<23);C.push(...C.map(x=>x^q));}
const Y=[];
for(let i=0;i<24;i++)for(let j=i+1;j<24;j++)for(const s of [-8,8])for(const t of [-8,8]){
 const x=new Int8Array(24);x[i]=s;x[j]=t;Y.push(x);}
for(const q of C)if(pop(q)===8){const S=ax.filter(i=>q>>i&1);
 for(let k=0;k<256;k++)if(pop(k)%2===0){const x=new Int8Array(24);S.forEach((j,i)=>x[j]=k>>i&1?-4:4);Y.push(x);}}
for(const q of C){const p=Int8Array.from(ax.map(j=>q>>j&1?2:-2));for(let j=0;j<24;j++){const x=p.slice();x[j]*=-3;Y.push(x);}}
Y.sort((v,w)=>{for(let j=0;j<24;j++)if(v[j]!==w[j])return v[j]-w[j];return 0;});
assert.equal(Y.length,196560);
const excluded=new Set(raw["deleted_leech_indices.npy"].data);
assert.equal(excluded.size,4480);
const V=Array(26).fill(0),N=new Map(),stockInt=new Set(); let cnt=0;
function inspect(x){
 if(!J.some(j=>x[j])){stockInt.add(K.map(k=>x[k]??0).join(","));return;}
 cnt++;for(let j=0;j<26;j++)V[j]+=x[j]??0;
 const y=F.map(f=>dot(f,K.map(j=>x[j]??0))/32);
 assert(y.every(Number.isInteger));N.set(y.join(","),y);
}
Y.forEach((x,i)=>{if(!excluded.has(i))inspect(x)});
const integ=raw["added_integer.npy"].data;
for(let i=0;i<integ.length;i+=26)inspect(integ.slice(i,i+26));
assert.equal(cnt,200864);assert.equal(N.size,2601);assert(V.every(x=>x===0));
for(let j=0;j<10;j++)for(let i=0;i<10;i++)assert.equal(dot(F[i],F[j]),i===j?128:0);
for(const S of B)for(const p of N.values())assert(S.reduce((a,j)=>a+Math.abs(p[j]),0)<=4);
for(let i=0;i<4;i++)for(let j=0;j<i;j++)assert(B[i].filter(k=>B[j].includes(k)).length<=2);
for(const S of B)for(const H of b.four_coordinate_supports)assert(S.filter(k=>H.includes(k)).length<=2);
const expectedInt=new Set();
for(const f of F)for(const s of [-1,1])expectedInt.add(f.map(x=>s*x).join(","));
for(const H of b.four_coordinate_supports)for(let mask=0;mask<16;mask++){
 const x=F[0].map((_,j)=>H.reduce((v,i,k)=>v+F[i][j]*(mask>>k&1?-1:1),0)/2);
 assert(x.every(Number.isInteger));expectedInt.add(x.join(","));}
assert.equal(expectedInt.size,244);assert.equal(stockInt.size,244);
assert([...expectedInt].every(x=>stockInt.has(x)));
for(let j=0;j<T.length;j++){
 const a=T[j].slice(0,5),d=T[j][5];assert(d>0&&dot(a,a)===d*d&&a.every(x=>2*Math.abs(x)<=d));
 for(let i=0;i<j;i++){const n=dot(a,T[i].slice(0,5));assert(2*n<=d*T[i][5]);}}
assert.equal(T.length,26);

const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const Q=T.reduce((a,r)=>a*BigInt(r[5])/gcd(a,BigInt(r[5])),1n);
const C5=Array.from({length:5},(_,i)=>T.reduce((a,r)=>a+BigInt(r[i])*(Q/BigInt(r[5])),0n));
assert.equal(Q,21138840473115865500n);
const fmt=(x,d)=>{const g=x.reduce((a,t)=>gcd(a,BigInt(t)),BigInt(d));
 return x.map(v=>String(BigInt(v)/g)).concat(String(BigInt(d)/g)).join(",");};
function embed(c,r,order,mask){
 const z=Array(26).fill(0);for(let i=0;i<5;i++){
  const coordinate=B[c][i], sign=mask>>coordinate&1 && c===owners[coordinate][0][0]?-1:1;
  for(let j=0;j<10;j++)z[K[j]]+=sign*r[order[c][i]]*F[coordinate][j];
 }return z;}
const owners=Array.from({length:10},(_,i)=>B.flatMap((p,c)=>p.includes(i)?[[c,p.indexOf(i)]]:[]));
assert(owners.every(v=>v.length===2));
const id=B.map(_=>[0,1,2,3,4]), perms=[[4,3,0,2,1],[2,0,1,3,4],[2,0,1,3,4],[4,2,3,1,0]];
const origD=raw["fraction_denominators.npy"].data,origX=raw["fraction_numerators.npy"].data;
const NR=new Set(origD.map((d,i)=>fmt(origX.slice(26*i,26*i+26),d)));
assert.equal(NR.size,104);
for(let i=0;i<4;i++)for(const t of T)assert(NR.has(fmt(embed(i,t,id,0),t[5])));
function centroidNum(order,mask){
 return owners.reduce((s,p,i)=>{
   let x=0n;
   for(let k=0;k<2;k++){const [c,j]=p[k];x+=C5[order[c][j]]*(k===0&&(mask>>i&1)?-1n:1n);}
   return s+x*x;
 },0n);
}
const orig=centroidNum(id,0);
const codes=new Set(Array.from({length:1024},(_,m)=>centroidNum(perms,m).toString()));
assert.equal(codes.size,1024);assert(!codes.has(orig.toString()));
assert.equal(orig,124092682375128836440650631064448189000n);
const out={count:cnt+244+4*T.length,classesAtLeast:codes.size+1,originalNumerator:String(orig),denominator:String(Q*Q),
 sample:[0,1].map(m=>[m,String(centroidNum(perms,m))])};
if(process.argv[3]!==undefined){
 const m=Number(process.argv[3]);assert(Number.isInteger(m)&&m>=0&&m<1024);
 out.mask=m;out.replacementNumeratorsThenDenominator=B.flatMap((_,i)=>T.map(r=>[...embed(i,r,perms,m),r[5]]));
}
console.log(JSON.stringify(out,null,2));
