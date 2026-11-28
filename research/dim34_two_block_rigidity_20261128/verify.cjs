'use strict';
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto');

function verifyTriality143(base, w) {
 const insist=(ok,s)=>{if(!ok) throw Error(s);}, is=(m,i)=>Math.floor(m/2**i)%2, mask=s=>s.reduce((m,x)=>m+2**x,0);
 const bl=Array.from({length:8},(_,g)=>Array.from({length:4},(_,i)=>2+4*g+i));
 const support=base.full_even_supports.slice();
 insist(base.common_coordinate_scale===425&&base.squared_norm===5780000&&base.maximum_inner_product===2890000,"input scale");
 insist(support.length===2013&&w.octads.length===4&&w.stars.length===7,"input layer counts");
 for(const [i,a,b] of w.octads){insist(support[i]===mask(a),"literal support swap");support[i]=mask(b);}
 const pairs=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)pairs.push([i,j,mask([...bl[i],...bl[j]])]);
 insist(pairs.every(p=>support.includes(p[2])),"28 special old complete octads");
 const both=new Set(pairs.map(p=>p[2])),rest=support.filter(m=>!both.has(m));
 insist(rest.length===1985,"fixed complete stock");
 const stars=[], heads=base.heavy_numerators_over_85.map(r=>r.map(x=>x*base.heavy_multiplier_at_scale425));
 for(const [[c,...l],p] of w.stars)for(let a of [-1,1])for(let m=0;m<16;m++){
   let parity=0;for(let x=m;x;x&=x-1)parity^=1;if(parity!==p)continue;
   const row=Array(34).fill(0);row[c]=a*1700;l.forEach((i,j)=>row[i]=m>>j&1?-850:850);stars.push(row);
 }
 const rare=[...stars,...heads], threshold=2890000, rootOK=(i,j,a,b)=>rare.every(r=>a*r[i]+b*r[j]<=threshold);
 insist(stars.length===112&&heads.length===4,"rare stock");
 let totalRoots=0;const intraroots=Array(8).fill(0), missing=[];
 for(let i=0;i<34;i++)for(let j=i+1;j<34;j++)for(const a of [-1700,1700])for(const b of [-1700,1700]){
  const ri=rootOK(i,j,a,b); if(ri)totalRoots++;
  if(i>=2&&((i-2)>>2)===((j-2)>>2)){if(ri)intraroots[(i-2)>>2]++;else missing.push([i,j]);}
 }
 insist(totalRoots===2152&&intraroots.join(",")==="24,24,24,20,24,24,24,24"&&missing.every(p=>p.join(",")==="14,17"),"intragroup polar roots");
 const F=[[],[],[]]; for(let i=0;i<4;i++)for(const s of [1,-1])F[0].push(Array.from({length:4},(_,j)=>i===j?1700*s:0));
 for(let k=0;k<16;k++){
   const a=Array.from({length:4},(_,i)=>k>>i&1?-850:850);F[1+(a.filter(x=>x<0).length%2)].push(a);
 }
 insist(F.every(q=>q.length===8),"canonical triality");
 const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,1,0],[2,0,1]], reports=[];
 let preserved=0,covered22=0;
 const two=s=>s.flatMap((i,j)=>s.slice(j+1).map(k=>[i,k]));
 for(const [i,j] of pairs){
  const a=bl[i],b=bl[j];
  for(const x of two(a))for(const y of two(b)){
    insist(rest.some(B=>[...x,...y].every(z=>is(B,z))),"literal 2+2 outer coverage");
    covered22++;
  }
  const bad=(u,v)=>rare.some(r=>a.reduce((p,x,t)=>p+r[x]*u[t]+r[b[t]]*v[t],0)>threshold);
  const mismatch=perms.map(p=>{
   const L=new Set(),R=new Set();let n=0, only0=true;
   for(let t=0;t<3;t++)for(let u=0;u<8;u++)for(let v=0;v<8;v++)if(bad(F[t][u],F[p[t]][v])){
    n++;L.add(8*t+u);R.add(8*p[t]+v);only0&&=t===0&&p[t]===0;
   }
   return [n,L.size,R.size,only0];
  });
  const n=mismatch[0][0];preserved+=192-n;
  if(n){
   for(const [m,L,R,only0] of mismatch){
    if(Math.max(L,R)>=n)continue; // impossible if attempting a strict improvement
    insist(m===n&&only0,"unhandled frame permutation");
    insist(L+4>=n||R+4>=n,"loss-charge orientation");
   }
   reports.push([i,j,n,mismatch]);
  }
 }
 insist(preserved===5356&&reports.length===3&&covered22===1008,"total across independent cells");
 insist(131072+2013*128+112+4+2152===391004,"overall literal baseline");

 // The product-sphere LP, exact Fourier coefficients in U_i(u)U_j(v).
 const Z=()=>Array.from({length:7},()=>Array(7).fill(0n)), V=Z(),U=Z(),I=Z();
 U[1][0]=V[0][1]=I[0][0]=1n;
 const plus=(A,B,m=1n)=>A.map((r,i)=>r.map((x,j)=>x+m*B[i][j]));
 const scale=(A,m)=>A.map(r=>r.map(x=>m*x));
 function prod(A,B){const C=Z();for(let i=0;i<=6;i++)for(let j=0;j<=6-i;j++)if(A[i][j])for(let k=0;k<=6-i-j;k++)for(let l=0;l<=6-i-j-k;l++)if(B[k][l])C[i+k][j+l]+=A[i][j]*B[k][l];return C;}
 const s=plus(U,V), q=plus(plus(plus(scale(plus(prod(U,U),prod(V,V)),29n),prod(U,V),66n),s,33n),I,2n);
 const p=prod(prod(plus(s,I,2n),plus(s,I,-1n)),prod(q,q));
 const mono=Z();mono[0][0]=1n;
 for(let n=1;n<=6;n++)for(let k=0;k<n;k++)if(mono[n-1][k]){mono[n][k+1]+=mono[n-1][k];if(k)mono[n][k-1]+=mono[n-1][k];}
 const c=Z();
 for(let n=0;n<=6;n++)for(let m=0;m<=6-n;m++)if(p[n][m])for(let i=0;i<=n;i++)for(let j=0;j<=m;j++)c[i][j]+=p[n][m]*mono[n][i]*mono[m][j]*(1n<<BigInt(6-n-m));
 insist(c[0][0]===47294n&&c.flat().every(x=>x>=0n),"nonnegative product coefficients");
 const d=147456n*64n;
 insist(d>=199n*c[0][0]&&d<200n*c[0][0],"integer LP floor is 199");
 return {old:391004,retainedProductCellRays:preserved,cells:28,covered22,reports,lpNumerator:String(d),lpDenominator:String(c[0][0]),universalLPOnlyGainAfterRemovingAll188:28*199-(5356+188)};
}

const root=process.argv[2]||'.';
const a=fs.readFileSync(path.join(root,'verifications/improved/dim32-35-signed-layers/rotated34/certificate.json'));
const b=fs.readFileSync(path.join(root,'verifications/improved/dim34-octad-switches/witness.json'));
const hash=(algo,v)=>crypto.createHash(algo).update(v).digest('hex');
const gitBlob=v=>hash('sha1',Buffer.concat([Buffer.from('blob '+v.length+'\0'),v]));
if(hash('sha256',a)!=='36a9017be6de898d16bdfdad1b686db1d991a9be8a77a804134d770794a5f7ea'||gitBlob(b)!=='3c7b7771e3b00858916f22c0103b96feb2c16acd')throw Error('source pin');
console.log(JSON.stringify(verifyTriality143(JSON.parse(a),JSON.parse(b))));
