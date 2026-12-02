// node verify.mjs /path/to/d26_certificate.npz
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
const bytes = readFileSync(process.argv[2]);
if (createHash("sha256").update(bytes).digest("hex") !== "35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec") throw Error("input hash");
const result = ((input) => {

const ABC="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
function unzip(s,off=0){
const d=new Uint8Array(3*Math.ceil(s.length/4));let p=0,buf=0,nb=0;for(let i=0;i<s.length;i++){let v=ABC.indexOf(s[i]);if(v<0)continue;buf=(buf<<6)|v;nb+=6;if(nb>=8){nb-=8;d[p++]=(buf>>nb)&255;}}
const a=d.subarray(off,p),v=new DataView(a.buffer,off,p-off);if(v.getUint32(0,true)!==0x04034b50||v.getUint16(8,true)!==8)throw Error("format");
const fn=v.getUint16(26,true),ex=v.getUint16(28,true);const type=String.fromCharCode(...a.subarray(30,30+fn)); const expected=v.getUint32(14,true);
let size=v.getUint32(22,true);
if(size===0xffffffff){const i=30+fn;if(v.getUint16(i,true)!==1)throw Error("ZIP64");size=Number(v.getBigUint64(i+4,true));}
const o=new Uint8Array(size);let pos=0,cur=(30+fn+ex)*8;
function b(n){let j=cur>>3,r=cur&7;cur+=n;return ((a[j]|a[j+1]<<8|a[j+2]<<16)>>>r)&((1<<n)-1);}
function mk(len){const max=Math.max(...len);const num=new Int32Array(max+1),next=new Int32Array(max+1),tab=new Int32Array(1<<max);for(let l of len)if(l)num[l]++;for(let i=1;i<=max;i++)next[i]=(next[i-1]+num[i-1])<<1;for(let i=0;i<len.length;i++){let l=len[i];if(!l)continue;let c=next[l]++,r=0;for(let j=0;j<l;j++)r=(r<<1)|(c>>j&1);for(let k=r;k<tab.length;k+=1<<l)tab[k]=(i<<8)|l;}return [max,tab];}
function get(h){const q=h[1][b(h[0])], n=q&255;if(!n)throw Error("invalid h");cur-=h[0]-n;return q>>8;}
const CL=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15], lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258], db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577];
let last;
do{last=b(1);const t=b(2);if(t===0){cur=(cur+7)&~7;let n=b(16),inv=b(16);if((n^inv)!==65535)throw Error("stored");for(let i=0;i<n;i++)o[pos++]=b(8);continue;}
let h,g;
if(t===1){h=mk(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));g=mk(Array(32).fill(5));}
else if(t===2){let n=b(5)+257,m=b(5)+1,c=b(4)+4,len=Array(19).fill(0),A=[];for(let i=0;i<c;i++)len[CL[i]]=b(3);const f=mk(len);while(A.length<n+m){const u=get(f);if(u<16)A.push(u);else{let q=u===16?b(2)+3:u===17?b(3)+3:b(7)+11;const g=u===16?A.at(-1):0;while(q--)A.push(g);}}h=mk(A.slice(0,n));g=mk(A.slice(n));}
else throw Error("type");
for(;;){const u=get(h);if(u<256){o[pos++]=u;continue;}if(u===256)break;const k=u-257,e=k<8||k===28?0:(k>>2)-1,x=lb[k]+b(e),j=get(g),dd=db[j]+b(j<4?0:(j>>1)-1);for(let i=0;i<x;i++){o[pos]=o[pos-dd];pos++;}}
}while(!last);
if(pos!==size)throw Error("size"+pos+"/"+size);
let c=0xffffffff;const TAB=new Uint32Array(256);for(let i=0;i<256;i++){let x=i;for(let j=0;j<8;j++)x=(x>>>1)^((x&1)?0xedb88320:0);TAB[i]=x;}
for(let x of o)c=(c>>>8)^TAB[(c^x)&255];if(((~c)>>>0)!==expected)throw Error("CRC");
let cs=v.getUint32(18,true);if(cs===0xffffffff)cs=Number(v.getBigUint64(30+fn+12,true));return {type,o,next:off+30+fn+ex+cs,total:p};}
let off=0,parts={};for(let i=0;i<6;i++){let z=unzip(input,off),y=z.o,v=new DataView(y.buffer),hn=v.getUint16(8,true),d=10+hn,h=String.fromCharCode(...y.subarray(10,d)),k=z.type.slice(0,-4);off=z.next;parts[k]=h.includes("'<i2'")?new Int16Array(y.buffer,d):h.includes("'<i4'")?new Int32Array(y.buffer,d):Array.from(new BigInt64Array(y.buffer,d),Number);}
const X=parts.added_integer, M=new Set(parts.midpoint_rows), U=[], B=new Map(), poles=[];
for(let i=0;i<X.length/26;i++){let u=Array.from(X.subarray(26*i,26*i+26));if(!M.has(i)){if(u.slice(0,24).every(t=>!t))poles.push(u.slice(24));continue}let k=u.slice(0,24).join(",");if(!B.has(k)){B.set(k,U.length); U.push(u);}else{let a=U[B.get(k)];if(a[24]!==-u[24]||a[25]!==-u[25])throw Error("not paired");}}
if(U.length!==4416)throw Error();
const dot=(u,v)=>{let t=0;for(let j=0;j<24;j++)t+=u[j]*v[j];return t};
const O=new Int16Array(U.length).fill(-1000),D=new Int16Array(U.length),same=(u,v)=>u[24]*v[24]+u[25]*v[25]!==0;
for(let i=0;i<U.length;i++)for(let j=0;j<i;j++){let u=U[i],v=U[j],h=dot(u,v);if(same(u,v))continue;O[i]=Math.max(O[i],h);O[j]=Math.max(O[j],h);if(h===64){D[i]++;D[j]++;}}

const A=U.map(()=>[]);for(let i=0;i<U.length;i++)if(U[i][24]===U[i][25])for(let j=0;j<U.length;j++)if(U[j][24]!==U[j][25]&&dot(U[i],U[j])===64)A[i].push(j);
let mate=new Int32Array(U.length).fill(-1),seen=new Int32Array(U.length),m=0,qq=0;
function go(u){for(let j of A[u])if(seen[j]!==qq){seen[j]=qq;if(mate[j]<0||go(mate[j])){mate[j]=u;return true}}return false;}
for(let i=0;i<U.length;i++)if(U[i][24]===U[i][25]){++qq;if(go(i))m++;}
const G=Array.from({length:12},(_,s)=>[0,2,4,5,6,10,11].reduce((a,k)=>a|1<<((s+k)%23),1<<23)), S=[];
const r24=()=>new Int8Array(24);const p32=x=>{let w=0;while(x){x&=x-1;w++;}return w;};
for(let i=0;i<24;i++)for(let j=i+1;j<24;j++)for(let a of [-8,8])for(let b of [-8,8]){let v=r24();v[i]=a;v[j]=b;S.push(v);}
for(let u=0;u<4096;u++){let w=0;for(let m=0;m<12;m++)if(u>>m&1)w^=G[m];
 for(let j=0;j<24;j++){let v=Int8Array.from({length:24},(_,i)=>(w>>i&1?2:-2)*(i===j?-3:1));S.push(v);}
 if(p32(w)===8){let I=[];for(let j=0;j<24;j++)if(w>>j&1)I.push(j);for(let s=0;s<256;s++)if(p32(s)%2===0){let v=r24();for(let k=0;k<8;k++)v[I[k]]=s>>k&1?-4:4;S.push(v);}}
}
if(S.length!==196560)throw Error('invalid Leech');S.sort((a,b)=>{for(let i=0;i<24;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;});
const E=parts.midpoint_endpoints;for(let i=0;i<parts.midpoint_rows.length;i++){let x=parts.midpoint_rows[i];let a=S[E[2*i]],b=S[E[2*i+1]];for(let j=0;j<24;j++)if(a[j]+b[j]!==2*X[26*x+j])throw Error("wrong sorting/endpoints "+i+" "+j);}
const del=new Set(parts.deleted_leech_indices), L=S.map((_,i)=>i).filter(i=>!del.has(i));
let eq=U.map(u=>{for(let j of L)if(dot(u,S[j])===64)return j;return -1;});
return {total:U.length,m,left:qq,equatorGuards:eq.filter(i=>i>=0).length,missing:eq.map((x,i)=>x<0?i:-1).filter(i=>i>=0),poles};
})(bytes.toString("base64"));
if(result.total!==4416||result.m!==2208||result.left!==2208||result.equatorGuards!==4416||result.poles.map(x=>x.join(",")).sort().join(";")!=="-8,-8;-8,8;8,-8;8,8")throw Error("certificate mismatch");
console.log(result);
