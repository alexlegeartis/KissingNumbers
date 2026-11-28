function packet137(log=console.log){
const A=[[1,1,0,0,0,0,-1,1,-1,0,0,-1],[0,0,1,0,0,0,-1,1,0,1,-1,-1],[0,0,0,1,0,0,-1,-1,1,0,1,-1],[0,0,0,0,1,0,-1,-1,-1,1,0,1],[0,0,0,0,0,1,-1,1,-1,-1,1,0]];
const mod=(a,m)=>((a%m)+m)%m;
const assert=(a,b)=>{if(!a) throw Error(b)};
let C=[new Array(12).fill(0)];
for(const a of A) C=C.flatMap(c=>[0,1,2].map(k=>c.map((x,i)=>mod(x+k*a[i],3))));
const P=[0,3,5,6];
const S=[Array(33).fill(0),...[[0,1],[1,2],[2,0]].map(([r,s])=>Array.from({length:33},(_,i)=>{let k=i%3,j=i/3|0;return (k===r?3:k===s?-3:0)*(j<8?1:-1)}))];
// 12 original positions, first two repeated, sign pattern +++++ ++++ ---.
const at=(i)=>i===0?0:i+1;
const cf=(i)=>i===0?2:1;
function gen(phase,par,min,max,fn) {
 let tc=Array.from({length:11},(_,j)=>[0,1,2].map(c=>{
   let L=[];
   const X=S[phase].slice(3*j,3*j+3);
   for(let a=-12;a<=12;a++)for(let b=-12;b<=12;b++){
     const d=-a-b,f=[a,b,d];
     if(Math.abs(d)>12 || f.some((x,r)=>mod(x-X[r]-2*c,6))) continue;
     const q=cf(j)*(a*a+b*b+d*d);
     if(q>max)continue;
     const h=j===0?0:f.reduce((p,x,r)=>p|(mod((x-X[r])/2,2)<<r),0);
     L.push([q,h,f]);
   }
   return L.sort((a,b)=>a[0]-b[0]);
 }));
 const R=Array(33);let count=0;
 for(let k=0;k<C.length;k++){
   const c=C[k], L=Array.from({length:11},(_,j)=>tc[j][c[at(j)]]), m=Array(12).fill(0);
   for(let j=10;j>=0;j--) m[j]=m[j+1]+L[j][0][0];
   if(m[0]>max)continue;
   function rec(j,v,h){
      if(j===11) {
         if(v>=min && h===par){count++; if(fn) fn(R,k,v)}
         return;
      }
      const x=3*j;
      for(const [q,r,f] of L[j]){
         if(v+q+m[j+1]>max)break;
         R[x]=f[0];R[x+1]=f[1];R[x+2]=f[2];rec(j+1,v+q,h^r);
      }
   }
   rec(0,0,0);
 }
 return count;
}
const norm=x=>x.reduce((s,a,i)=>s+cf(i/3|0)*a*a,0);
const key=x=>String.fromCharCode(...x.map(t=>t+64));
function collect(p,par,min,max){let L=[];gen(p,par,min,max,(x,k,n)=>L.push([x.slice(),k,n]));return L;}
return {C,P,S,norm,key,gen,collect,cf,at};
}
function two137(x,log=console.log){
 const template=x.S.map(a=>a.slice());const A=[0,1,2,3].flatMap(p=>x.collect(p,0,144,144).map(z=>z[0]));
 const stock=new Map(A.map((a,i)=>[x.key(a),i])); const groups=new Map;
 const dot=(a,b)=>a.reduce((n,x,i)=>n+x*b[i],0);
 for(let i=0;i<A.length;i++){
   const a=A[i],h=a.slice(3,9),k=x.key(a.slice(0,3).concat(a.slice(9)));
   if(!groups.has(k))groups.set(k,[144-dot(h,h),[],[]]);
   const e=groups.get(k);e[1].push(h);e[2].push(i);
 }
 const Q=[],H={};for(const [b,L,I] of groups.values())if(b===96&&L.length===2){
   const u=dot(L[0],L[1]);H[u]=(H[u]||0)+1;if(u!==-24)continue;
   const h=L[0].map((x,i)=>-x-L[1][i]);const a=A[I[0]].slice();
   a.splice(3,6,...h);if(dot(h,h)!==48)throw Error("triangle");
   const d=L[0].map((x,i)=>x-h[i]);Q.push([a,d,I]);
 }
 log({byOldPairDot:H,triangleCandidates:Q.length});
 const cache=new Map, hs={}, cand=[],load=new Int32Array(A.length);
 for(const [a,d,I] of Q){
   const k=d.join(',');let D=cache.get(k);
   if(!D){
     for(let p=0;p<4;p++)for(let j=0;j<6;j++)x.S[p][3+j]=template[p][3+j]+d[j];
     D=[0,1,2,3].flatMap(p=>x.collect(p,0,1,143));cache.set(k,D);
   }
   const cut=[];for(const [v,k,n] of D){
     if(dot(a,v)+a[0]*v[0]+a[1]*v[1]+a[2]*v[2]!==-n/2)continue;
     const m=stock.get(x.key(a.map((u,i)=>u+v[i])));if(m!==undefined)cut.push(m);
   }
   hs[cut.length]=(hs[cut.length]||0)+1;
   if(cut.length<=20)cand.push([a,cut,I]);for(const m of cut)load[m]++;
 }
 x.S.splice(0,4,...template);const max=Math.max(...load), touched=load.filter(y=>y).length;log({prices:hs,cache:cache.size,cand:cand.length,max,touched});if(Object.keys(hs).join(',')!=='88,94,96,100,102,105,108,111,132'||max>=88) throw Error('count or charging');return cand;
}
two137(packet137());
