// node verify.mjs /path/to/v02/d26_certificate.npz /path/to/v01/d27_certificate.npz
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
const [b26,b27]=process.argv.slice(2).map(x=>readFileSync(x));
const h=b=>createHash("sha256").update(b).digest("hex");
if(h(b26)!=="35fd8143cf0c7e6b0146719485e00c86952cbd5e404c7881c5f6b92fa25b21ec"||h(b27)!=="8b704bb49503e3a4f6ad6b567690a7a2a9abfb30600f453313eb0510e6d29a94")throw Error("pinned certificate mismatch");
const r=((in26,in27)=>{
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

function read(input){let off=0,parts={};for(let i=0;i<6;i++){let z=unzip(input,off),y=z.o,v=new DataView(y.buffer),hn=v.getUint16(8,true),d=10+hn,h=String.fromCharCode(...y.subarray(10,d)),k=z.type.slice(0,-4);off=z.next;parts[k]=h.includes("'<i2'")?new Int16Array(y.buffer,d):h.includes("'<i4'")?new Int32Array(y.buffer,d):Array.from(new BigInt64Array(y.buffer,d),x=>{if(x>=2n**45n||x<=-(2n**45n))throw Error("rational range");return Number(x);});}return parts;}
function data(A,d){let X=A.added_integer,E=A.midpoint_endpoints,M=A.midpoint_rows,R=new Set(M),B=new Map(),other=[];for(let k=0;k<M.length;k++){let i=M[k],u=Array.from(X.subarray(d*i,d*i+d)),key=u.slice(0,24).join(","),ends=[E[2*k],E[2*k+1]].sort((x,y)=>x-y);
 if(B.has(key)){let t=B.get(key);if(t.u.slice(24).some((x,j)=>x!==-u[24+j])||ends.join()!==t.ends.join())throw Error("inconsistent pair");}else B.set(key,{u,ends,key,i});}
 for(let i=0;i<X.length/d;i++)if(!R.has(i))other.push({v:Array.from(X.subarray(d*i,d*i+d)),den:1});
 const Q=A.fraction_numerators;for(let i=0;i<Q.length/d;i++)other.push({v:Q.slice(d*i,d*i+d),den:A.fraction_denominators[i]});
 return {B,other,deleted:new Set(A.deleted_leech_indices)};}
const A=data(read(in26),26),B=data(read(in27),27),P=[...A.B.values()],C=[...B.B.values()].filter(x=>!A.B.has(x.key)),overlap=B.B.size-C.length;
const dot=(u,v)=>{let s=0;for(let i=0;i<24;i++)s+=u[i]*v[i];return s;};

const left=P.map((x,i)=>[x,i]).filter(([x])=>x.u[24]*x.u[25]>0).map(([,i])=>i);
const right=P.map((x,i)=>[x,i]).filter(([x])=>x.u[24]*x.u[25]<0).map(([,i])=>i);
const F=left.map(i=>right.filter(j=>dot(P[i].u,P[j].u)===64));
const V=new Int32Array(P.length).fill(-1),seen=new Int32Array(P.length).fill(-1);
function augment(i,tag){for(let j of F[i])if(seen[j]!==tag){seen[j]=tag;if(V[j]<0||augment(V[j],tag)){V[j]=i;return true;}}return false;}
let nn=0;for(let i=0;i<left.length;i++)if(augment(i,i))nn++;
const match=right.filter(j=>V[j]>=0).map(j=>[left[V[j]],j]);
if(nn!==2208)throw Error("missing matching");
let hist={},missing=[];
for(let q of C){let b=P.map(u=>dot(q.u,u.u));let n=0;
 for(let [i,j] of match){let a=64-b[i],z=64-b[j];if(a<0||z<0||a*a+z*z<1024)n++;}
 if(!n){for(let i=0;i<left.length;i++)for(let j of F[i]){let a=64-b[left[i]],z=64-b[j];if(a<0||z<0||a*a+z*z<1024)n++;}if(n)hist.extra=(hist.extra??0)+1;else missing.push(q.i);}
 hist[n]=(hist[n]??0)+1;
}

if(P.some(q=>q.u.slice(0,24).some(x=>Math.abs(x)>8))||C.some(q=>q.u.slice(0,24).some(x=>Math.abs(x)>8)))throw Error("scalar products would require wider arithmetic");
let neg=0,pinned=0,unresolved=[];
const out=new Set(missing);
for(let x of C)if(out.has(x.i)){let zero=[],fail=false;for(let {v,den} of A.other){let f=64*den-dot(x.u,v);if(!Number.isSafeInteger(f))throw Error("guard exactness");if(f<0){fail=true;break;}if(!f&&(v[24]||v[25]))zero.push(v.slice(24));}
if(fail)neg++;else if(zero.some(a=>zero.some(b=>BigInt(a[0])*BigInt(b[1])!==BigInt(a[1])*BigInt(b[0]))))pinned++;else unresolved.push(x.i);}
return {left:left.length,right:right.length,matched:nn,overlap,new:C.length,hist,missing:missing.length,neg,pinned,unresolved};
})(b26.toString("base64"),b27.toString("base64"));
if(r.overlap!==4416||r.new!==8832||r.matched!==2208||r.missing!==128||r.neg!==112||r.pinned!==16||r.unresolved.length)throw Error("scope mismatch");
console.log(r);
