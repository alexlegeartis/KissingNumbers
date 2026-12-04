#!/usr/bin/env node
"use strict";
// Exact certificate for no gain on at most three partial octad supports of
// Carder's 370588 witness, keeping the complete banks and non-octad rays.
const fs=require("node:fs"),a=require("node:assert/strict"),crypto=require("node:crypto");
const raw=fs.readFileSync(process.argv[2]);
a.equal(crypto.createHash("sha256").update(raw).digest("hex"),"6112fac7b6032e7a97b79e4e0aaebfe0b7871210bc02db628a72a867ad8d18f4");
const L=raw.toString().trimEnd().split(/\r?\n/),n=33,F=L.findIndex(s=>s.startsWith("supports ")),G=L.indexOf("sparse");
const bits=x=>Array.from({length:n},(_,i)=>i).filter(i=>(x>>BigInt(i))&1n),mask=q=>q.reduce((z,i)=>z|(1n<<BigInt(i)),0n);
const full=L.slice(F+1,G).filter(s=>/^\d+ [01]$/.test(s)).map(s=>bits(BigInt(s.split(" ")[0])));
const R=L.slice(G+1).filter(Boolean).map(s=>s.trim().split(/\s+/).map(x=>{const [i,v]=x.split("=").map(Number);return [i,v/2];}));
a.equal(full.length,1837);a.equal(R.length,4380);
const groups=new Map(),fixed=[];
for(const r of R){if(r.length!==8||r.some(t=>Math.abs(t[1])!==1)){fixed.push(r);continue;}
const k=mask(r.map(t=>t[0])),neg=mask(r.filter(t=>t[1]<0).map(t=>t[0]));
if(!groups.has(k))groups.set(k,{ns:[],b:1n<<BigInt(groups.size)});
groups.get(k).ns.push(neg);}
a.equal(groups.size,33);
const C=Array.from({length:34},()=>Array(9).fill(0));
for(let i=0;i<=33;i++){C[i][0]=1;for(let j=1;j<=8&&j<=i;j++)C[i][j]=(i?C[i-1][j]+C[i-1][j-1]:0);}
const own=new Uint8Array(C[33][5]);
for(const o of full)for(let i=0;i<4;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<6;k++)for(let l=k+1;l<7;l++)for(let h=l+1;h<8;h++){
const z=C[o[i]][1]+C[o[j]][2]+C[o[k]][3]+C[o[l]][4]+C[o[h]][5];a(!own[z]);own[z]=1;}
const U=[],v=[];
function walk(start){let b=v.length;if(b===8){U.push(v.slice());return;}
const checks=[];for(let i=0;i<b-3;i++)for(let j=i+1;j<b-2;j++)for(let k=j+1;k<b-1;k++)for(let l=k+1;l<b;l++)checks.push(C[v[i]][1]+C[v[j]][2]+C[v[k]][3]+C[v[l]][4]);
for(let x=start;x<=33-8+b;x++)if(!checks.some(y=>own[y+C[x][5]])){v.push(x);walk(x+1);v.pop();}}
walk(0);a.equal(U.length,216);
const pop=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
const par=Array.from({length:256},(_,i)=>pop(BigInt(i))&1);
const D=U.map(q=>{const k=mask(q),g=groups.get(k),oth=Array.from(groups).filter(([x])=>x!==k&&pop(x&k)>4);
const cf=fixed.filter(r=>r.reduce((z,[i,x])=>z+(q.includes(i)?Math.abs(x):0),0)>4);
return {q,k,b:g?.b??0n,old:g?.ns.length??0,B:Array.from({length:256},(_,u)=>{
const N=mask(q.filter((_,i)=>u>>i&1));if(cf.some(r=>r.reduce((z,[i,x])=>z+(!q.includes(i)?0:((N>>BigInt(i)&1n)?-x:x)),0)>4))return null;
let b=0n;for(const [x,g] of oth){const I=x&k,p=pop(I);if(g.ns.some(y=>p-2*pop((N^y)&I)>4))b|=g.b;}return b;
})};});
a.equal(D.reduce((s,z)=>s+z.old,0),2224);
function cub(V){const mat=Array(256).fill(-1),Q=new Set(V),mark=new Uint16Array(256);let at=0;
function go(u){for(let j=0;j<8;j++){const v=u^(1<<j);if(!Q.has(v)||mark[v]===at)continue;mark[v]=at;if(mat[v]===-1||go(mat[v])){mat[v]=u;return true;}}return false;}
let m=0;for(const u of V)if(!par[u]){at++;if(go(u))m++;}return V.length-m;}
const P=(z,m)=>z.B.flatMap((x,u)=>x!==null&&(x&m)===0n?[u]:[]);
for(const z of D)a.equal(cub(P(z,~z.b)),z.old);
const S=D.map(x=>D.map(y=>pop(x.k&y.k)));
function proj(q,I,u){return I.reduce((s,i,j)=>s+((u>>q.indexOf(i)&1)<<j),0);}
function partition(Q,I,V){const W=Array.from({length:1<<I.length},()=>[]);for(const u of V)W[proj(Q.q,I,u)].push(u);return W;}
let pairs=0,hard=0;
for(let i=0;i<D.length;i++)for(let j=0;j<i;j++){
const X=D[i],Y=D[j],s=S[i][j],sum=X.old+Y.old;if(s<5||!sum||sum>=128)continue;
const I=X.q.filter(v=>Y.q.includes(v)),m=~(X.b|Y.b),V=P(X,m),W=P(Y,m);if(cub(V)+cub(W)<=sum)continue;pairs++;
const A=partition(X,I,V),B=partition(Y,I,W),up=A.reduce((z,u,r)=>z+Math.max(cub(u),cub(B[r])),0);if(up<=sum)continue;
hard++;a.equal(s,5);a.equal(sum,96);
let b=-1;for(const [H,J,Q]of [[A,B,Y],[B,A,X]])if(H.every(v=>cub(v)===2)&&J.every(v=>v.length===4&&cub(v)===4)){
const priv=Q.q.filter(x=>!I.includes(x));
const f=v=>v.map(u=>proj(Q.q,priv,u)).sort((a,b)=>a-b).join(",");
for(let k=0;k<5;k++)if(J.every((v,r)=>f(v)===f(J[r^(1<<k)])))b=k;
}a(b>=0);
}
a.equal(hard,2);
function mx(adj){const n=adj.length;let best=0;const mm=new Map(Array.from({length:n},(_,i)=>[1n<<BigInt(i),i]));
function color(P){const U=[],C=[];let k=0;while(P){let Q=P;k++;while(Q){const b=Q&(-Q),i=mm.get(b);Q&=~b;P&=~b;Q&=~adj[i];U.push(i);C.push(k);}}return[U,C];}
function dfs(P,L){const [U,C]=color(P);for(let z=U.length-1;z>=0;z--){if(L+C[z]<=best)return;const i=U[z],child=P&adj[i];if(!child)best=Math.max(best,L+1);else dfs(child,L+1);P&=~(1n<<BigInt(i));}}
dfs((1n<<BigInt(n))-1n,0);return best;}
let triples=0,hardT=0;
for(let i=0;i<D.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
const Q=[D[i],D[j],D[k]],sum=Q.reduce((s,t)=>s+t.old,0);if(!sum||Number(S[i][j]>=5)+Number(S[i][k]>=5)+Number(S[j][k]>=5)<2)continue;
const m=~Q.reduce((z,t)=>z|t.b,0n),V=Q.map(z=>P(z,m));if(V.reduce((s,v)=>s+v.length,0)<=sum||V.reduce((s,v)=>s+cub(v),0)<=sum)continue;triples++;
const I=Q[0].q.filter(x=>Q.every(t=>t.q.includes(x)));
const W=Array.from({length:1<<I.length},()=>[]);for(let t=0;t<3;t++)for(const u of V[t])W[proj(Q[t].q,I,u)].push([t,u]);
const A=Q.map(x=>Q.map(y=>x.q.filter(j=>y.q.includes(j))));function compat(a,b){const [i,u]=a,[j,v]=b;if(i===j)return pop(BigInt(u^v))>=2;const p=A[i][j];return p.length-2*pop(BigInt(proj(Q[i].q,p,u)^proj(Q[j].q,p,v)))<=4;}
const f=U=>mx(U.map((u,j)=>U.reduce((q,v,k)=>q|(j!==k&&compat(u,v)?1n<<BigInt(k):0n),0n)));
if(W.reduce((s,U)=>s+f(U),0)<=sum)continue;hardT++;
let closed=false;for(let j=0;j<I.length;j++)if(W.reduce((s,U,k)=>s+((k>>j&1)?0:f(U.concat(W[k^(1<<j)]))),0)<=sum){closed=true;break;}a(closed);
}
a.equal(triples,416);a.equal(hardT,1);
console.log(JSON.stringify({pass:true,eligibleSupports:D.length,nontrivialPairCandidates:pairs,pairedProjectionCases:hard,triples,pairedCoreCases:hardT},null,2));
