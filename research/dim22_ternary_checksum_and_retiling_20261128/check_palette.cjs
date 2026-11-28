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
function prove137(x, log=console.log){
 const assert=(p,m)=>{if(!p)throw new Error(m);};
 const orders=x.C.reduce((a,c)=>(a[c.filter(v=>v!==0).length]=(a[c.filter(v=>v!==0).length]||0)+1,a),{});
 assert(JSON.stringify(orders)==='{"0":1,"6":90,"9":140,"12":12}',"ternary enumerator");
 // Local row-parity possibilities at minimal local squared norm:
 // untouched zero {0}, untouched nonzero {3,5,6};
 // shifted zero has span {0,phase}, shifted nonzero unique.
 // The doubled column incurs no row parity. Temporarily relax all shifted
 // labels. The remaining safe support mask list is necessary, not sufficient.
 const survives=[];
 for(let m=0;m<2048;m++){
  const inS=j=>(m>>j)&1;
  const s=Array.from({length:11},(_,j)=>inS(j)*x.cf(j)).reduce((a,b)=>a+b,0);
  let good=true;
  for(const c of x.C){
   let w=0,i=0,un=0,sz=0;
   for(let j=0;j<11;j++) {
    const a=c[x.at(j)];
    if(a){w+=x.cf(j);if(inS(j))i+=x.cf(j);else if(j!==0)un++;}
    else if(inS(j)&&j!==0)sz++;
   }
   // Original, undoubled norm D=(9s+12w-18i)/2.
   if(9*s+12*w-18*i<72&&(un>=2||un===1&&sz>=1)){good=false;break;}
  }
  if(good)survives.push(m);
 }
 assert(survives.join(',')==='0,2046,2047',"support mask wall");
 const fibre=Array.from({length:10},()=>new Int32Array(10)), shell=x.C.filter(c=>!c[0]&&c.filter(Boolean).length===6);
 let w6=[0,0];
 for(const c of x.C)if(c.filter(Boolean).length===6)w6[Number(c[0]!==0)]++;
 for(const c of shell)for(let a=0;a<10;a++)for(let b=0;b<10;b++)if(!c[a+2]&&!c[b+2])fibre[a][b]++;
 for(let a=0;a<10;a++)for(let b=0;b<10;b++)assert(fibre[a][b]===(a===b?24:8),"hexad roots comprise K10");
 assert(w6.join(',')==='60,30',"hexad norm count");
 for(let i=0;i<4;i++){
  const n=x.collect(i,0,144,144).length,d=x.collect(i,0,1,143).length;
  assert(n===(i===0?13416:12160)&&d===0,"literary shell");
 }
 const sym=x.S[1].slice(), pars=x.P;
 const full=x.P.map(p=>[x.collect(1,p,144,144).length,x.collect(1,p,1,143).length]);
 assert(JSON.stringify(full)==='[[12160,0],[11944,12],[0,640],[0,640]]',"full shift depths");
 x.S[1].fill(0,0,3);
 const partial=x.P.map(p=>[x.collect(1,p,144,144).length,x.collect(1,p,1,143).length]);
 assert(JSON.stringify(partial)==='[[0,860],[0,896],[13080,20],[13080,20]]',"partial shift depths");
 x.S[1]=sym;
 log({orders,survives,full,partial,subcode:546+60*243+30*81,paletteMax:13416+3*12160});
}

prove137(packet137());
