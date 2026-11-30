// Run with node and the pinned configuration_43.npz file as the only argument.
const fs=require("node:fs");
const {createHash}=require("node:crypto");
const {inflateRawSync}=require("node:zlib");
const assert=require("node:assert/strict");
function inflate(bytes,size){const out=inflateRawSync(bytes);assert.equal(out.length,size);return out;}
function unzipNPZ(base64, wanted) {
  const zip=new Uint8Array(Buffer.from(base64,"base64"));
  const v=new DataView(zip.buffer),ascii=b=>String.fromCharCode(...b);
  let e=zip.length-22;
  while(v.getUint32(e,true)!==0x06054b50)e--;
  const files={};let at=v.getUint32(e+16,true), count=v.getUint16(e+10,true);
  for(let i=0;i<count;i++){
    if(v.getUint32(at,true)!==0x02014b50)throw Error("bad zip central dir");
    const len=v.getUint16(at+28,true),ex=v.getUint16(at+30,true),comment=v.getUint16(at+32,true);
    const name=ascii(zip.slice(at+46,at+46+len)).replace(/\.npy$/,"");
    if(wanted.includes(name)){
      const p=v.getUint32(at+42,true),start=p+30+v.getUint16(p+26,true)+v.getUint16(p+28,true);
      const data=inflate(zip.slice(start,start+v.getUint32(at+20,true)),v.getUint32(at+24,true));
      const d=new DataView(data.buffer),end=10+d.getUint16(8,true),hdr=ascii(data.slice(10,end));
      const dtype=hdr.match(/'descr': '([^']+)'/)[1],shape=hdr.match(/'shape': \(([^)]*)\)/)[1].split(",").map(s=>s.trim()).filter(Boolean).map(Number);
      if(data[6]!==1||!["<i8","<i4"].includes(dtype))throw Error(hdr);
      const stride=Number(dtype.at(-1));
      const flat=Array.from({length:(data.length-end)/stride},(_,j)=>stride===8?Number(d.getBigInt64(end+j*8,true)):d.getInt32(end+j*4,true));
      files[name]=shape.length===2?Array.from({length:shape[0]},(_,j)=>flat.slice(j*shape[1],(j+1)*shape[1])):shape.length===1?flat:flat[0];
    }
    at+=46+len+ex+comment;
  }
  return files;
}


function frozenBodyCover(data,depthMin=7) {
 const norm2=z=>z.reduce((s,x)=>s+x*x,0n);
 const rows=[];
 const insert=(raw,r,d,num,den)=>{
  const z=raw.map(BigInt), n=BigInt(num), b=BigInt(den), k=BigInt(d);
  const projectedNorm=norm2(z),cut=n*n*(projectedNorm+BigInt(r)*k*k);
  if(b*b*projectedNorm>cut)rows.push({z,cut,den2:b*b});
 };
 data.heads.forEach((z,i)=>insert(z,data.radii[i],data.denominator,1,2));
 data.tiny_heads.forEach(z=>insert(z,10,data.tiny_denominator,1,2));
 const A=[...new Map(rows.map(r=>[[...r.z,r.cut,r.den2].join(","),r])).values()];
 rows.length=0;
 const centers=[[-661828,374997,649124],[441731,-897146,-1820],[-166127,-877238,-450395],[527480,-622956,-577660],[-602916,361944,-710977]];
 centers.forEach(z=>insert(z,0,1,47,50));
 const caps=rows.slice();
 const boxes=centers.map(()=>[]);
 const max=(a,b)=>a>b?a:b, min=(a,b)=>a<b?a:b;
 const squareMax=(a,b)=>max(a*a,b*b);
 const valid=(lo,hi,ceiling,{z,den2,cut})=>{
  let d=0n;
  for(let k=0;k<3;k++)d+=z[k]*(z[k]>=0n?lo[k]:hi[k]);
  return d>0n&&den2*d*d>cut*ceiling;
 };
 let splits=0,excluded=0,maxDepth=0;
 for(let face=0;face<6;face++){
  const axis=Math.floor(face/2), sign=face%2?-1n:1n, [a,b]=[0,1,2].filter(i=>i!==axis);
  const queue=[[-1n,1n,-1n,1n,1n,0]];
  while(queue.length){
   const [x0,x1,y0,y1,d,depth]=queue.pop(),lo=[],hi=[];
   if(depth>20)throw Error("uncovered");
   maxDepth=Math.max(maxDepth,depth);
   lo[axis]=hi[axis]=sign*d;lo[a]=x0;hi[a]=x1;lo[b]=y0;hi[b]=y1;
   const ceiling=d*d+squareMax(x0,x1)+squareMax(y0,y1);
   if(A.some(r=>valid(lo,hi,ceiling,r))){excluded++;continue;}
   const slot=caps.findIndex(r=>valid(lo,hi,ceiling,r));
   if(slot>=0&&(slot!==1&&slot!==3||depth>=depthMin)){boxes[slot].push({lo,hi,ceiling,axis,d,depth});continue;}
   splits++;
   const xs=[2n*x0,x0+x1,2n*x1],ys=[2n*y0,y0+y1,2n*y1];
   for(let i=0;i<2;i++)for(let j=0;j<2;j++)queue.push([xs[i],xs[i+1],ys[j],ys[j+1],2n*d,depth+1]);
  }
 }
 let fail=0, pairSplits=0, pairDepth=0;
 function conflict(l,r){
  pairDepth=Math.max(pairDepth,l.depth,r.depth);
  if(l.depth>15 || r.depth>15)return false;
  let lower=0n;
  for(let k=0;k<3;k++){
   const a=l.lo[k],b=l.hi[k],c=r.lo[k],d=r.hi[k];
   lower+=min(min(a*c,b*d),min(a*d,b*c));
  }
  if(lower>0n&&4n*lower*lower>l.ceiling*r.ceiling)return true;
  if(l.depth>r.depth)return conflict(r,l);
  pairSplits++;
  const [u,v]=[0,1,2].filter(i=>i!==l.axis);
  const cuts=k=>[2n*l.lo[k],l.lo[k]+l.hi[k],2n*l.hi[k]];
  const a=cuts(u),b=cuts(v);
  for(let i=0;i<2;i++)for(let j=0;j<2;j++){
   const lo=l.lo.map(x=>2n*x),hi=l.hi.map(x=>2n*x),d=2n*l.d;
   lo[u]=a[i];hi[u]=a[i+1];lo[v]=b[j];hi[v]=b[j+1];
   const ceiling=d*d+squareMax(lo[u],hi[u])+squareMax(lo[v],hi[v]);
   if(A.some(w=>valid(lo,hi,ceiling,w)))continue;
   if(!conflict({lo,hi,ceiling,axis:l.axis,d,depth:l.depth+1},r))return false;
  }
  return true;
 }
 for(const l of boxes[1])for(const r of boxes[3])if(!conflict(l,r))fail++;
 return {sourceRows:A.length,splits,excluded,maxDepth,counts:boxes.map(a=>a.length),fail,pairSplits,pairDepth};
}


function certifyFour(data){
  const directions=[...data.pure,[-262749912,-915211823,-305532000]];
  const points=data.heads.map((z,i)=>[z,data.radii[i],data.denominator])
    .concat(data.tiny_heads.map(z=>[z,10,data.tiny_denominator]));
  function legal(v,z,r,d){
    const a=v.map(BigInt),b=z.map(BigInt),R=BigInt(r),D=BigInt(d);
    const dot=a.reduce((s,x,i)=>s+x*b[i],0n), square=u=>u.reduce((s,x)=>s+x*x,0n);
    return dot<=0n||4n*dot*dot<=square(a)*(square(b)+R*D*D);
  }
  for(let i=0;i<directions.length;i++){
    for(const [z,r,d] of points)if(!legal(directions[i],z,r,d))throw Error("body obstruction");
    for(const z of directions.slice(0,i))if(!legal(directions[i],z,0,1))throw Error("pure pair obstruction");
  }
  return directions.length;
}

const raw=fs.readFileSync(process.argv[2]);
const blob=createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
assert.equal(blob,"2f87927b7003c03b53a377f258072dc762f17fa4");
const data=unzipNPZ(raw.toString("base64"),["heads","radii","denominator","tiny_heads","tiny_denominator","pure","populations"]);
assert.equal(data.heads.length,119);
assert.equal(data.tiny_heads.length,3165);
assert.equal(data.pure.length,3);
assert.equal(data.populations.reduce((a,b)=>a+b,0)+data.tiny_heads.length,2921070);
assert.equal(certifyFour(data),4);
const certificate=frozenBodyCover(data,7);
assert.deepEqual(certificate,{sourceRows:95,splits:1917,excluded:4017,maxDepth:11,counts:[92,431,201,872,144],fail:0,pairSplits:1147,pairDepth:9});
console.log("Four pure heads attain the exact maximum.",certificate);
