import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
function rawDeflate(bytes,N) {
 let bit=0,out=new Uint8Array(N),k=0;
 function get(n){let x=0;for(let i=0;i<n;i++,bit++)x|=((bytes[bit>>3]>>(bit&7))&1)<<i;return x;}
 function tree(lens){const cnt=Array(16).fill(0),next=Array(16).fill(0),arr=Array.from({length:16},()=>[]);
  lens.forEach(l=>{if(l)cnt[l]++;});
  for(let l=2;l<16;l++)next[l]=(next[l-1]+cnt[l-1])*2;
  lens.forEach((l,i)=>{if(l)arr[l][next[l]++]=i;}); return arr;
 }
 function dec(t){let u=0;for(let l=1;l<16;l++){u=2*u+get(1);if(t[l][u]!==undefined)return t[l][u];}throw Error("decode fail at "+bit);}
 const fills=Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8);
 const ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];
 const le=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258];
 const ex=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
 const ds=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
 let B;do{B=get(1);const typ=get(2);
 if(typ===0){bit=(bit+7)&~7;const n=get(16),m=get(16);if((n^m)!==65535)throw Error("stored length");for(let j=0;j<n;j++)out[k++]=get(8);continue;}
 let A,D;
 if(typ===1){A=tree(fills);D=tree(Array(32).fill(5));}
 else if(typ===2){const n=get(5)+257,m=get(5)+1,r=get(4)+4,ts=Array(19).fill(0);
  for(let i=0;i<r;i++)ts[ord[i]]=get(3);
  const td=tree(ts),lz=[];
  while(lz.length<n+m){const x=dec(td);
   if(x<16)lz.push(x);
   else {const q=x===16?get(2)+3:x===17?get(3)+3:get(7)+11;
    for(let j=0;j<q;j++)lz.push(x===16?lz[lz.length-1]:0);}}
  A=tree(lz.slice(0,n));D=tree(lz.slice(n));
 } else throw Error("bad block");
 for(;;){let x=dec(A);if(x===256)break;if(x<256)out[k++]=x;else{
  const o=x-257,len=le[o]+get(ex[o]),di=dec(D),d=ds[di]+get(Math.max(0,(di>>1)-1));
  for(let j=0;j<len;j++,k++)out[k]=out[k-d];
 }}
 }while(!B);
 if(k!==N)throw Error("deflate count "+k+" "+N);return out;
}
function readNpz(raw,kind){
 const a=Uint8Array.fromBase64(raw.replace(/[\t\r\n ]/g,""));
 const v=new DataView(a.buffer,a.byteOffset,a.byteLength);
 const text=(x)=>String.fromCharCode(...x);
 let e=a.length-22;while(e>=0&&v.getUint32(e,true)!==0x06054b50)e--;if(e<0)throw Error("ZIP EOCD missing");
 const n=v.getUint16(e+10,true),all={};let p=v.getUint32(e+16,true);
 for(let i=0;i<n;i++){
  if(v.getUint32(p,true)!==0x02014b50)throw Error("bad central dir");
  const met=v.getUint16(p+10,true),c=v.getUint32(p+20,true),l=v.getUint32(p+24,true),fn=v.getUint16(p+28,true),ex=v.getUint16(p+30,true),cm=v.getUint16(p+32,true),of=v.getUint32(p+42,true),nm=text(a.subarray(p+46,p+46+fn));
  p+=46+fn+ex+cm;if(kind&&!kind.includes(nm))continue;
  const s=of+30+v.getUint16(of+26,true)+v.getUint16(of+28,true);
  const x=met===8?rawDeflate(a.subarray(s,s+c),l):a.subarray(s,s+c);
  if(x[0]!==0x93||text(x.subarray(1,6))!=="NUMPY")throw Error("bad NPY");
  const d=new DataView(x.buffer,x.byteOffset,x.byteLength),b=x[6]===1?10:12,hl=b===10?d.getUint16(8,true):d.getUint32(8,true),h=text(x.subarray(b,b+hl));
  const dt=h.match(/'descr': '([^']+)'/)[1],shape=h.match(/'shape': \(([^)]*)\)/)[1].match(/\d+/g).map(Number),data=[];
  const rd={">i8":(i)=>Number(d.getBigInt64(i,false)),"<i8":(i)=>Number(d.getBigInt64(i,true)),"<i4":(i)=>d.getInt32(i,true),"<i2":(i)=>d.getInt16(i,true),"|i1":(i)=>d.getInt8(i)};
  const t=Number(dt.slice(2));
  for(let i=b+hl;i<x.length;i+=t)data.push(rd[dt](i));
  if(data.length!==shape.reduce((aa,bb)=>aa*bb,1))throw Error("bad array size");
  all[nm.slice(0,-4)]={data,shape,dt};
 }return all;
}
function leechSource(){
 const L=24,row=[],oct=[],B='0123456789ABCDEFG';
 const g=[0,2,4,5,6,10,11],gen=Array.from({length:12},(_,s)=>g.reduce((a,t)=>a|(1<<((s+t)%23)),1<<23));
 const c=Array(4096);for(let k=0;k<4096;k++){let v=0;for(let j=0;j<12;j++)if(k>>j&1)v^=gen[j];c[k]=v;let I=[];for(let j=0;j<L;j++)if(v>>j&1)I.push(j);if(I.length===8)oct.push(I);}
 const tod=a=>a.map(x=>B[x+8]).join('');
 for(let i=0;i<L;i++)for(let j=i+1;j<L;j++)for(const s of [-8,8])for(const t of [-8,8]){
   const a=Array(L).fill(0);a[i]=s;a[j]=t;row.push(tod(a));
 }
 for(const I of oct)for(let k=0;k<256;k++){
   let parity=0,a=Array(L).fill(0);for(let j=0;j<8;j++)if(k>>j&1){parity^=1;a[I[j]]=-4;}else a[I[j]]=4;
   if(!parity)row.push(tod(a));
 }
 for(const v of c){
   let a=Array.from({length:L},(_,k)=>(v>>k&1)?2:-2);
   for(let i=0;i<L;i++){a[i]*=-3;row.push(tod(a));a[i]/=-3;}
 }
 row.sort();
 if(row.length!==196560||oct.length!==759||new Set(row).size!==196560)throw Error("Leech wrong");
 return row;
}
function verify(compact,wit){
 const rows=leechSource(), B=compact.added_integer.data, R=compact.fraction_numerators.data, ds=compact.fraction_denominators.data,
 D=compact.deleted_leech_indices.data, O=compact.midpoint_rows.data, E=compact.midpoint_endpoints.data;
 const deleted=new Set(D), dropped=new Set(wit.removedRationalRows);
 const eq=(x,y)=>{if(x!==y)throw Error("invalid: "+x+" != "+y);};eq(B.length/26,9028);eq(R.length/26,104);eq(D.length,4480);eq(O.length,8832);eq(dropped.size,12);eq(wit.additions.length,12);
 const cv=(s,j)=>s.charCodeAt(j)-48-(s.charCodeAt(j)>=65?7:0)-8;
 for(let i=0;i<O.length;i++){
  const a=rows[E[2*i]],b=rows[E[2*i+1]];let g=0;
  if(!deleted.has(E[2*i])||!deleted.has(E[2*i+1]))throw Error("endpoint missing");
  for(let j=0;j<24;j++){const x=cv(a,j),y=cv(b,j);eq(x+y,2*B[26*O[i]+j]);g+=x*y;}
  eq(g,64);
 }
 const old=(g,n,d)=>g<=0n||128n*g*g<=4096n*n*d*d;
 const A=wit.additions.map(r=>r.numerators.map(BigInt)),N=wit.additions.map(r=>BigInt(r.normSquared));
 const res={equator:0,integer:0,rational:0,newPairs:0};let irr;
 for(let i=0;i<A.length;i++){
  const u=A[i],a=N[i];eq(u.reduce((s,x)=>s+x*x,0n),a);
  for(let j=0;j<9028;j++){let ip=0n;for(let k=0;k<26;k++)ip+=u[k]*BigInt(B[j*26+k]);if(!old(ip,a,1n))throw Error("integer pair");res.integer++;}
  for(let j=0;j<104;j++){if(dropped.has(j))continue;let ip=0n;for(let k=0;k<26;k++)ip+=u[k]*BigInt(R[j*26+k]);if(!old(ip,a,BigInt(ds[j])))throw Error("rational pair");res.rational++;}
  for(let j=0;j<rows.length;j++){if(deleted.has(j))continue;let ip=0;for(let k=0;k<24;k++)ip+=Number(u[k])*cv(rows[j],k);if(!Number.isSafeInteger(ip)||!old(BigInt(ip),a,1n))throw Error("shell pair");if(i===0&&j===0)irr=ip;res.equator++;}
  for(let j=0;j<i;j++){const ip=u.reduce((s,x,k)=>s+x*A[j][k],0n);if(ip>0n&&4n*ip*ip>a*N[j])throw Error("new pair");res.newPairs++;}
 }
 const value=128n*N[0];eq(irr,1696);eq(value,46354432n);
 if(!(6808n**2n<value&&6809n**2n>value))throw Error("irrational witness");
 return {...res,count:rows.length-deleted.size+9028+104-dropped.size+A.length,nonIsometry:"1696/sqrt(46354432)"};
}
const supplied=readFileSync(process.argv[2] ?? "d26_certificate.npz");
const witness=JSON.parse(readFileSync(new URL("patch.json",import.meta.url),"utf8"));
if(createHash("sha256").update(supplied).digest("hex")!==witness.sha256)throw Error("source SHA256 mismatch");
console.log(JSON.stringify(verify(readNpz(supplied.toString("base64")),witness)));
