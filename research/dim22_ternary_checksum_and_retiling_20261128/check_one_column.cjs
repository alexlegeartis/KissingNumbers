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
function ordinary137(x,log=console.log,onlyAppend=true){
 const X=x.S.map(a=>a.slice());const C=[0,1,2,3].flatMap(i=>x.collect(i,0,144,144).map(y=>y[0]));const K=new Map(C.map((a,i)=>[x.key(a),i]));
 const col=1;const pos=3*col;const norm=h=>h.reduce((s,v)=>s+v*v,0), dt=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
 const hmap=new Map;for(let a=-9;a<=9;a++)for(let b=-9;b<=9;b++){
  const c=-a-b,n=norm([a,b,c]);if(!hmap.has(n))hmap.set(n,[]);hmap.get(n).push([a,b,c]);
 }
 const cache=new Map, hist={}, best=[], uniq=new Map, hits=[];
 const D=(h,hp)=>{
  const j=h.map((a,i)=>a-hp[i]),k=j.join(',');if(cache.has(k))return cache.get(k);
  for(let p=0;p<4;p++)for(let i=0;i<3;i++) x.S[p][pos+i]=X[p][pos+i]+j[i];
  let L=[0,1,2,3].flatMap(i=>x.collect(i,0,1,143));
  cache.set(k,L);
  return L;
 };
 const all=[];
 for(let id=0;id<C.length;id++){
  const a=C[id],h=a.slice(pos,pos+3),hn=norm(h);if(hn<36)continue; // all undersaturated old body types have H^2>=42.
  for(const hp of hmap.get(hn)||[]){
   if(onlyAppend && dt(h,hp)>hn-72)continue;
   const b=a.slice();b.splice(pos,3,...hp);
   const k=x.key(b);
   if(K.has(k)||uniq.has(k))continue;
   const V=D(h,hp),conf=[];
   for(const [d,_,q] of V){
    let v=2*(b[0]*d[0]+b[1]*d[1]+b[2]*d[2]);
    for(let i=3;i<33;i++)v+=b[i]*d[i];
    if(2*v!==-q)continue;
    const s=K.get(x.key(b.map((w,i)=>w+d[i])));
    if(s!==undefined)conf.push(s);
   }
   const sig=hn+"/"+conf.length;hist[sig]=(hist[sig]||0)+1;
   if(!best[hn]||conf.length<best[hn][0])best[hn]=[conf.length,b,id];
   uniq.set(k,true);
   if(conf.length<=30)all.push([conf,b,id]);
   if(!conf.length)hits.push([b,id]);
  }
 }
 x.S.splice(0,4,...X);
 log({c:C.length,unique:uniq.size,cache:cache.size,hist,best,hits:hits.length,moderate:all.length});
 return {C,all,hits};
}
function replayOrdinary137(x, log=console.log) {
 const output=ordinary137(x,log);
 if(output.C.length!==49896 || output.hits.length!==0 || output.all.length!==0) throw Error("one-column stock or candidate mismatch");
 return true;
}

replayOrdinary137(packet137());
