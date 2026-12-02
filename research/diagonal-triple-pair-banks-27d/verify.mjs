// node verify.mjs /path/to/d27_certificate.npz
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
const bytes = readFileSync(process.argv[2]);
if (createHash("sha256").update(bytes).digest("hex") !== "8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94") throw Error("input hash");
const r = ((input) => {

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

const X=parts.added_integer,M=new Set(parts.midpoint_rows),B=new Map(),U=[],other=[];
const dot=(x,y)=>{let s=0;for(let j=0;j<24;j++)s+=x[j]*y[j];return s;};
for(let i=0;i<X.length/27;i++){let u=Array.from(X.subarray(27*i,27*i+27));if(!M.has(i)){other.push(u);continue}let k=u.slice(0,24).join(",");if(B.has(k)){const v=U[B.get(k)];for(let j=24;j<27;j++)if(v[j]!==-u[j])throw Error("not a pair");}else{if(u.slice(24).reduce((a,b)=>a+b*b,0)!==32)throw Error("tail norm");B.set(k,U.length);U.push(u);}}
if(U.length!==13248||other.length!==300)throw Error("sizes");

const S=[1,3,5,7].flatMap(a=>[1,-1].map(g=>Array.from({length:3},(_,i)=>g*(a>>i&1?1:-1))));
let H=S.map(()=>({hist:{},min:Infinity,w:[],buckets:{}}));
const impossible=(h,y)=>h>=0?(y<0||8*h*h>y*y):(y<0&&8*h*h<y*y);
const Y=S.map(s=>other.map(v=>{const t=v.slice(24).map((x,i)=>x*s[i]),u=t.reduce((a,b)=>a+b,0);return 192-8*Math.max(...t.map(v=>3*v-u));}));
for(let i=0;i<U.length;i++){let g=other.map(v=>dot(U[i],v));for(let k=0;k<S.length;k++){let B=[];for(let j=0;j<g.length;j++)if(impossible(g[j],Y[k][j]))B.push(j);
 let h=H[k];if(B.length===2){let key=B.join(',');h.buckets[key]??=[];h.buckets[key].push(i);}h.hist[B.length]=(h.hist[B.length]||0)+1;if(B.length<h.min){h.min=B.length;h.w=[]}if(B.length===h.min&&h.w.length<12)h.w.push({i,B});}}
const O=other.map(v=>v.join(","));const o=new Set(O);
const eligible = [...new Set(H.flatMap(x => Object.values(x.buckets).flat()))];
if (eligible.length !== 3072) throw Error("candidate union");
for (const i of eligible) {
  const forced = [];
  for (let j=0;j<U.length;j++) if (i!==j && dot(U[i],U[j])>=46) forced.push(j);
  const used = new Set();
  let matches = 0;
  for (const a of forced) if (matches<32 && !used.has(a)) {
    for (const b of forced) if (a!==b && !used.has(b) && dot(U[a],U[b])>=33) {
      used.add(a); used.add(b); matches++; break;
    }
  }
  if (matches!==32) throw Error("missing 32-edge matching for body "+i);
}
return {eligible:eligible.length,S,nonMidAntipodal:other.filter(v=>o.has(v.map(x=>-x).join(","))).length,H};
})(bytes.toString("base64"));
for (const h of r.H) { const s = Object.values(h.buckets).map(v => v.length); if (h.hist[2] !== 3072 || h.min !== 2 || s.length !== 84 || s.filter(x => x===32).length !== 72 || s.filter(x => x===64).length !== 12) throw Error("certificate mismatch"); }
console.log(r.H.map(x => ({min:x.min,hist:x.hist,buckets:Object.keys(x.buckets).length})));
