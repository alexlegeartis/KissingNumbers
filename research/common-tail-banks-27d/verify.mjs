import assert from "node:assert/strict";

function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a;}
function q(n,d=1n){n=BigInt(n);d=BigInt(d);assert(d!==0n);if(d<0n){d=-d;n=-n;}const g=gcd(n,d);return[n/g,d/g];}
const add=([a,b],[c,d])=>q(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b], mul=([a,b],[c,d])=>q(a*c,b*d), div=([a,b],[c,d])=>q(a*d,b*c);
const lt=([a,b],[c,d])=>a*d<c*b;
const zero=q(0),one=q(1);
function conv(A,B){const z=Array(A.length+B.length-1).fill(zero);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)z[i+j]=add(z[i+j],mul(A[i],B[j]));return z;}
const G=[[one],[zero,one]],n=24;
for(let k=1;k<=6;k++){const t=Array(k+2).fill(zero);
 G[k].forEach((v,j)=>{t[j+1]=add(t[j+1],mul(v,q(2*k+n-2,k+n-2)));});
 G[k-1].forEach((v,j)=>{t[j]=add(t[j],mul(v,q(-k,k+n-2)));});G.push(t);}
const outcomes=[];
for(const [m,s,h,U] of [[2,3,[-1,105,477,419],5753],[3,4,[11,130,234],1228],[4,5,[76,482,442],634]]){
 const H=h.map(v=>q(v)),P=conv(conv(H,H),[q(-1,s),one]);
 let r=P.slice(),a=[];
 for(let j=r.length-1;j>=0;j--){
  a[j]=div(r[j],G[j][j]);
  G[j].forEach((v,k)=>{r[k]=add(r[k],neg(mul(a[j],v)));});
 }
 assert(a.every(v=>!lt(v,zero))&&lt(zero,a[0]));
 assert(r.every(v=>v[0]===0n));
 const f1=P.reduce(add,zero), ratio=div(f1,a[0]);
 assert(lt(ratio,q(U)));
 outcomes.push([m,ratio.map(String).join("/"),m*(U-1)]);
}
assert(15n*15n*3n<26n*26n); // sqrt(3)<26/15
assert(q(1)[0]===1n&&48*14<11504);
console.log(JSON.stringify(outcomes));
