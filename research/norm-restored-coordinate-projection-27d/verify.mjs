import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const payload=readFileSync(process.argv[2]);
assert.equal(createHash('sha256').update(payload).digest('hex'),'3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2');
function certify(raw){

const ABC="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
function unzip(s){
const d=new Uint8Array(3*Math.ceil(s.length/4));let p=0,buf=0,nb=0;for(let i=0;i<s.length;i++){let v=ABC.indexOf(s[i]);if(v<0)continue;buf=(buf<<6)|v;nb+=6;if(nb>=8){nb-=8;d[p++]=(buf>>nb)&255;}}
const a=d.subarray(0,p),v=new DataView(a.buffer);if(v.getUint32(0,true)!==0x04034b50||v.getUint16(8,true)!==8)throw Error("format");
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
return {type,o};}


const z=unzip(raw).o,V=new Int16Array(z.buffer,128),M=[];
const c=(o,j)=>V[o+24+(j+axis)%4];let axis=0;
function dot(a,b){let s=0;for(let i=0;i<24;i++)s+=V[a+i]*V[b+i];return s;}
const bodies=[];for(let i=0;i<223528;i++){const o=28*i;let n=0;for(let j=0;j<4;j++)n+=c(o,j)**2;if(n===32)bodies.push(o);}
for(axis=0;axis<4;axis++){
const A=Array.from({length:6},()=>[]),B=Array.from({length:6},()=>[]),group=(i,sign)=>2*(i-1)+(sign<0?1:0);
for(let o of bodies){const t0=c(o,0),t1=c(o,1),t2=c(o,2),t3=c(o,3),t=[t0,t1,t2,t3];if(t0){const k=t1?1:t2?2:3;A[group(k,t[k])].push(o);}else{const k=!t3?1:!t1?2:3;B[group(k,t[k])].push(o);}}
const stats=[],edges=[],used=new Set();let minDot=96;for(let q=0;q<6;q++){const bb=B[q], lim=3000;let k=0;for(let a of A[q]){if(k===lim)break;for(let j=k;j<bb.length;j++){const b=bb[j], d=dot(a,b);if(d>=42){[bb[k],bb[j]]=[bb[j],bb[k]];edges.push([a/28,b/28]);minDot=Math.min(minDot,d);k++;break;}}}stats.push(k);}
for(let [i,j] of edges){if(used.has(i)||used.has(j))throw Error("reuse");used.add(i);used.add(j);const a=28*i,b=28*j;let t=0;for(let k=1;k<4;k++)t+=c(a,k)*c(b,k);if(dot(a,b)<42||2*16**2<=(64-dot(a,b))**2&&dot(a,b)<64||c(a,0)===0||c(b,0)!==0||t!==16)throw Error("edge");}
M.push({axis,stats,num:edges.length,minDot,max:223528-edges.length,edges});
}
return M;
}
const result=certify(payload.toString('base64'));
for(const row of result){assert.equal(row.num,18000);assert.equal(row.max,205528);const {edges,...summary}=row;console.log(JSON.stringify(summary));}
