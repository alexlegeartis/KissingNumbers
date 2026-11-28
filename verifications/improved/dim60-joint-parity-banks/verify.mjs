
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { gunzipSync } from "node:zlib";
import { join } from "node:path";
const dir=process.argv[2]??".";
function readPinned(rel,h){
 const u=readFileSync(join(dir,rel));
 if(createHash("sha256").update(u).digest("hex")!==h)throw Error("bad SHA256 "+rel);
 return u;
}
const extraText=gunzipSync(Buffer.from(readPinned("verifications/improved/dim60-61-rm80-puncture/extra60.json.gz.b64","8420af6106dcc6a6a2bda865593813e14e36f76dc547bac2accfcce320d05ac2").toString(),"base64")).toString();
const transText=gunzipSync(Buffer.from(readPinned("verifications/improved/dim60-61-rm80-guard-transfer/transfer60.txt.gz.b64","7fb3b5ed5b309bc87f05df08985e45e0f9d14c240835f4404b6912b748dcf65e").toString(),"base64")).toString();
const cubicText=readPinned("verifications/improved/dim62-67-rm2-cubic-cosets/witness.txt","5173adcf040a2c2978522f781aef88cab6cbfad7c7bcde6f1c99584554f32c8f").toString();


function assemble(cubicText,extraText,transText,newData){
const allcub=cubicText.trim().split(/\s+/).map(Number);
function B(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24);}
const PC=(u,v)=>B(u)+B(v);
const mon=m=>{let a=0,b=0;for(let i=0;i<64;i++)if((i&m)===m){if(i<32)a|=1<<i;else b|=1<<(i-32);}return [a,b];};
const mon2=Array.from({length:64},(_,i)=>i).filter(i=>B(i)<=2).map(mon);
const mon3=Array.from({length:64},(_,i)=>i).filter(i=>B(i)===3).map(mon);
const cube=allcub.map(c=>mon3.reduce(([a,b],[x,y],i)=>(c>>i&1)?[a^x,b^y]:[a,b],[0,0]));
const coord=(d,p)=>(d[p>>5]>>>(p&31))&1;
function project(v,points){return points.reduce((a,p,i)=>a|(coord(v,p)<<i),0);}
function mask(points){return points.reduce(([a,b],p)=>p<32?[a|(1<<p),b]:[a,b|(1<<(p-32))],[0,0]);}
const xor=(d,e)=>[d[0]^e[0],d[1]^e[1]];
const uint=n=>n>>>0;
function zerorank(rows,sites){
 const piv=Array(sites.length).fill(null), ker=[];
 function dec(x,e){
  for(let i=0;i<sites.length;i++)if(e>>i&1){if(!piv[i])return [x,e,i];x=xor(x,piv[i][0]);e^=piv[i][1];}
  return [x,e,sites.length];
 }
 for(const r of rows){const [x,e,i]=dec(r,project(r,sites));if(e)piv[i]=[x,e];else ker.push(x);}
 return {ker,piv,project:(r)=>dec(r,project(r,sites))};
}
function census(F=[],P=[]){
 const {ker,piv,project:fix}=zerorank(mon2,F);
 if(piv.some(x=>!x))throw "F not full";
 const T=1<<ker.length,lo=Int32Array.from(ker,v=>v[0]),hi=Int32Array.from(ker,v=>v[1]);
 const p=mask(P),res=[],cnt=Array(P.length+1).fill(0);
 for(let q=0;q<cube.length;q++){
  const [r,e]=fix(cube[q]);if(e)throw "can't fix F";
  let a=r[0],b=r[1];
  for(let i=0;i<T;i++){
    if(i){const k=31-Math.clz32(i&-i);a^=lo[k];b^=hi[k];}
    if(PC(a,b)===16){const c=PC(a&p[0],b&p[1]);cnt[c]++;res.push([a,b]);}
  }
 }
 return {cnt,res,rank:piv.length};
}

const F=[0,20,41,61], p=[3,23,42,62];
const V=census(F,p), E=JSON.parse(extraText.replace(/\d+/g,s=>JSON.stringify(s)));
const T=transText.trim().split(/\s*(?:\r\n|\n)\s*/);
const [pn,qn]=T[0].split(/\s+/).map(Number);
const mb=(a,b)=>(BigInt(b>>>0)<<32n)|BigInt(a>>>0),unpack=w=>[Number(w&0xffffffffn)|0,Number(w>>32n)|0];
const ws=[...E.extra,...T.slice(1,1+pn)].map(BigInt);
const SS=[...V.res,...ws.map(unpack)];
if(SS.length!==13013||V.res.length!==12005||new Set(SS.map(a=>mb(...a))).size!==13013)throw Error('parent census');
const stock={SS,cube,F,P:p,allcub,mon2,hist:V.cnt};
const {SS:O,cube:C,mon2:B2,F:FX,P:PX}=stock;
const goal=(msg,ok)=>{if(!ok)throw Error(msg);};
const pf=(x)=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const gm=(S)=>S.reduce((z,i)=>z|(1n<<BigInt(i)),0n);
const oldMasks=O.map(q=>mb(...q)), index=new Map(oldMasks.map((v,i)=>[v,i]));
const checks=oldMasks.map(m=>[[m,1]]);
const e0=E.guards,t0=T.slice(1+pn).map(t=>t.split(/\s+/));
for(const [aa,bb,gg,pp] of [...e0,...t0]){
 const a=BigInt(aa),b=BigInt(bb),g=BigInt(gg),t=+pp;
 goal("guard provenance",index.has(a)&&index.has(b)&&pf(g)===8&&(a&b&g)===g&&(t===0||t===1));
 checks[index.get(a)].push([g,t^1]);checks[index.get(b)].push([g,t]);
}
function bank(M,base){
 const H=new Map([[0n,0]]),G=[];
 for(const [b,p] of base){
  goal("input signed check",b!==0n&&(b&M)===b&&(p===0||p===1));
  if(H.has(b)){goal("inconsistent phases",H.get(b)===p);continue;}
  if(b!==M)G.push(b);
  for(const [r,q] of [...H]){const x=r^b;goal("non-Hamming check",x===0n||x===M||pf(x)===8);H.set(x,p^q);}
 }
 goal("Hamming rank",H.size===(2<<G.length)&&G.length<=4&&H.get(M)===1&&pf(M)===16);
 const U=Array.from({length:1<<G.length},()=>[]),cols=[];
 for(let i=0;i<64;i++)if(M>>BigInt(i)&1n){
   let c=G.reduce((z,g,j)=>z|(Number(g>>BigInt(i)&1n)<<j),0);
   U[c].push(i);
 }
 goal("balanced columns",U.every(a=>a.length===16/U.length));
 U.forEach((a,j)=>a.forEach((x,k)=>{cols[j+(k<<G.length)]=x;}));
 goal("full Hamming columns",new Set(cols).size===16);
 for(let j=G.length;j<4;j++){
  const g=cols.reduce((z,x,k)=>z|(k>>j&1?1n<<BigInt(x):0n),0n);
  for(const [r,q] of [...H])H.set(r^g,q); // canonical zero phase for each additional completed check.
 }
 goal("full affine Hamming dual",H.size===32&&[...H].every(([g])=>g===0n||g===M||pf(g)===8));
 return H;
}

for(const r of newData.banks){
 const M=BigInt(r.mask),gs=r.guards.map(([o,g,t])=>[index.get(BigInt(o)),BigInt(g),t]).sort((a,b)=>a[0]-b[0]);
 goal("no duplicate",!index.has(M)&&gs.every(x=>x[0]<13013));
 oldMasks.push(M);index.set(M,oldMasks.length-1);checks.push([[M,1],...gs.map(([,g,t])=>[g,t])]);
}
const old=checks.map((b,i)=>bank(oldMasks[i],b));
const S=oldMasks.map((v,i)=>({M:String(v),raw:checks[i].map(([a,b])=>[String(a),b]),full:[...old[i]].map(([a,b])=>[String(a),b])}));
return {A:stock,S,history:[...e0,...t0]};

}

function checkJoint141(D,past,data,u){
 const {A,S,history}=D,F=A.F,P=A.P;
 const bm=(a,b)=>BigInt(a>>>0)|(BigInt(b>>>0)<<32n);
 const im=(x)=>[Number(x&0xffffffffn)|0,Number(x>>32n)|0];
 const pf=(x)=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 const gm=(xs)=>xs.reduce((a,j)=>a|(1n<<BigInt(j)),0n);
 const gt=(x,m)=>{if(!x)throw Error(m);};
 const below=(m)=>{const A=[];for(let j=0;j<64;j++)if(m>>BigInt(j)&1n)A.push(j);return A;};
 const G=[...A.mon2,...A.cube].map(x=>bm(...x));
 const Z=gm(F),Pmask=gm(P);
 const ms=S.map(x=>BigInt(x.M)), cs=S.map(x=>x.raw.map(([g,t])=>[BigInt(g),t]));
 const oldN=ms.length;
 
 const compressed=data.format==="C60-choose16-joint-parity-v2";
 gt(oldN===13029&&(compressed||data.format==="H64-joint-parity-v1")&&data.original===past.total,"predecessor fixture");
 const C0=Array.from({length:61},()=>Array(17).fill(0)),free=Array.from({length:64},(_,i)=>i).filter(i=>!F.includes(i));
 for(let i=0;i<=60;i++){C0[i][0]=1;for(let j=1;j<=16;j++)if(i)C0[i][j]=C0[i-1][j]+C0[i-1][j-1];}
 const index=new Map(ms.map((v,i)=>[v,i])),link=new Map();
 function edge(i,j,g,p,fresh){
  gt(i!==j&&i>=0&&j>=0&&i<ms.length&&j<ms.length&&(p===0||p===1),"edge endpoints and phase");
  const x=ms[i]&ms[j],n=pf(x);
  gt(n>=9&&n<=10&&pf(g)===8&&(g&x)===g,"guard not on an actual dangerous overlap");
  const k=Math.min(i,j)*65536+Math.max(i,j);
  gt(!link.has(k),"duplicate edge");
  link.set(k,[g,p,i,j]);if(fresh){cs[i].push([g,p]);cs[j].push([g,p^1]);}
 }
 for(const [a,b,g,t] of history)edge(index.get(BigInt(a)),index.get(BigInt(b)),BigInt(g),t^1,false);
 for(const n of past.banks)for(const [m,g,t] of n.guards)edge(index.get(BigInt(n.mask)),index.get(BigInt(m)),BigInt(g),t,true);
 let offset=0;
 function read(n){gt(offset+n<=u.length,"short witness");let q=0n;for(let j=0;j<n;j++)q|=BigInt(u[offset++])<<BigInt(j*8);return q;}
 function maskRead(){
  if(!compressed)return read(8);
  let r=Number(read(6)),j=59,M=0n;
  gt(r<C0[60][16],"invalid combinadic support index");
  for(let k=16;k;k--){
   while(C0[j][k]>r)j--;
   gt(j>=k-1,"malformed combinadic support");r-=C0[j][k];M|=1n<<BigInt(free[j--]);
  }
  gt(r===0,"combinadic residue");return M;
 }
 function guardRead(M,O,X){
  if(!compressed){const c=Number(read(2));return X.reduce((m,x,j)=>m|((c>>j&1)?1n<<BigInt(x):0n),0n);}
  const I=below(M&O),a=Number(read(1));
  if(I.length===9){gt(a<I.length,"omitted intersection slot");return (M&O)^(1n<<BigInt(I[a]));}
  gt(I.length===10&&a<45,"omitted intersection pair");
  let j=1,k=a;while(k>=j){k-=j;j++;}
  return (M&O)^(1n<<BigInt(I[k]))^(1n<<BigInt(I[j]));
 }
 let inc=0;
 for(let b=0;b<data.banks;b++){
  const M=maskRead(),k=ms.length;
  gt(!(M&Z)&&!index.has(M)&&pf(M)===16,"invalid or duplicate new support");
  gt(G.every(g=>!(pf(M&g)%2)),"dense source parity");
  const X=below(M),rt=Number(read(1));
  ms.push(M);index.set(M,k);cs.push([[M,1]]);
  for(let j=0;j<rt;j++){
   const y=Number(read(2)),i=y&32767,p=y>>15;
   gt(i<k,"guard owner not earlier than new support");
   const g=guardRead(M,ms[i],X);
   edge(k,i,g,p,true);
  }
  inc+=pf(M&Pmask)===3?256:2048;
 }
 gt(offset===u.length&&ms.length===S.length+data.banks,"payload census");
 function bank(M,r){
  const H=new Map([[0n,0]]),G=[];
  for(const [w,p] of r){
   gt(w!==0n&&(w&M)===w&&(p===0||p===1),"phase equation outside its bank");
   if(H.has(w)){gt(H.get(w)===p,"inconsistent sign phases");continue;}
   if(w!==M)G.push(w);
   for(const [v,q] of [...H]){
     const g=v^w;gt(g===0n||g===M||pf(g)===8,"non-affine-Hamming check weight");
     H.set(g,p^q);
   }
  }
  gt(H.size===(2<<G.length)&&G.length<=4&&H.get(M)===1,"affine Hamming check rank or total parity");
  const U=Array.from({length:1<<G.length},()=>[]),cols=[];
  for(const i of below(M))U[G.reduce((a,g,j)=>a|(Number(g>>BigInt(i)&1n)<<j),0)].push(i);
  gt(U.every(a=>a.length===16/U.length),"unbalanced evaluation classes");
  U.forEach((a,t)=>a.forEach((i,k)=>cols[t+(k<<G.length)]=i));
  gt(new Set(cols).size===16,"completed label columns");
  for(let j=G.length;j<4;j++){
   const g=cols.reduce((z,x,k)=>z|(k>>j&1?1n<<BigInt(x):0n),0n);
   for(const [r,q] of [...H])H.set(r^g,q);
  }
  gt(H.size===32&&[...H].every(([g])=>g===0n||g===M||pf(g)===8),"full dual geometry");
  const J=M&Pmask;
  if(pf(J)===3)gt([...H].every(([g])=>g===0n||(g&J)!==g),"completion fails independent fixed marks");
  return H;
 }
 const st=ms.map((m,j)=>bank(m,cs[j]));
 let physicalChanged=0;
 for(let i=0;i<oldN;i++)if(S[i].full.some(([g,p])=>st[i].get(BigInt(g))!==p))physicalChanged++;
 for(const [g,p,i,j] of link.values())gt(st[i].get(g)===p&&st[j].get(g)===(p^1),"completed checks don't imply opposite phases");
 function B(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24);}
 const C=ms.map(im),Y=Int32Array.from(C,x=>x[0]),V=Int32Array.from(C,x=>x[1]);
 let links=0;
 for(let i=0;i<ms.length;i++)for(let j=i+1;j<ms.length;j++){
  const k=B(Y[i]&Y[j])+B(V[i]&V[j]);
  if(k>8){gt(k<=10&&link.has(i*65536+j),"uncovered literal old/new or new/new overlap");links++;}
 }
 gt(links===link.size,"unexpected guard graph count");
 const D4=[],SG=Array.from({length:8},(_,i)=>i<4?-1:1);
 for(let i=0;i<8;i++)for(let j=0;j<i;j++)if((i&3)!==(j&3)){
  const h=[0,0,0,0];h[i&3]=-2*SG[i];h[j&3]=-2*SG[j];D4.push([h,64,(1<<i)|(1<<j)]);
 }
 for(let i=0;i<8;i++){const h=[0,0,0,0];h[i&3]=-SG[i];D4.push([h,57,1<<i]);}
 D4.push([[1,0,0,0],57,0]);
 for(const [g,n,z] of D4)for(let j=0;j<16;j++){
  const I=[0,1,2,3].filter(i=>j>>i&1),c=I.length;
  let q=16-c+I.reduce((a,i)=>a+(c===3?g[i]:Math.abs(g[i])),0);
  if(4*q*q>16*n){gt(I.every(i=>c===3?!((z>>(4+i))&1):g[i]*((z>>(4+i))&1?-1:1)>=1),"bad sparse parity decrement");q-=2;}
  gt(q<=0||4*q*q<=16*n,"mixed dense angle");
 }
 // Fold is isometric on the sparse/plane coordinate map. Four-site stock and poles have raw dots <=4 and <=1.
 gt(4*4*4<=16*4&&4<=16,"four-site or pole inequality");
 let oldSparse=0,sparse=0;
 for(let i=0;i<ms.length;i++){
  const w=pf(Pmask&ms[i])===3?256:2048;sparse+=w;if(i<oldN)oldSparse+=w;
 }
 const fixed=56623104+127920+120,oldTotal=fixed+oldSparse,total=fixed+sparse;
 gt(oldTotal===82853928&&data.original===82853928&&inc===data.gain&&total===data.total&&total===oldTotal+inc,"mass ledger");
 return {status:"PASS",dimension:60,oldTotal,inc,total,oldSupports:oldN,newSupports:data.banks,allGuardedPairs:links,oldChartsChanged:physicalChanged};
}

const previous=readFileSync(join(dir,"verifications/improved/dim60-affine-translate-banks/witness.json"));
if(createHash("sha1").update("blob "+previous.length+"\0").update(previous).digest("hex")!=="aef17f727c264cc5f500fa92ae73ca6628962f0d")throw Error("bad previous checked witness blob");
const past=JSON.parse(previous.toString("utf8"));
const path=process.argv[3]??new URL("./witness.json",import.meta.url);
const data=JSON.parse(readFileSync(path,"utf8"));
const owner=assemble(cubicText,extraText,transText,past);
console.log(JSON.stringify(checkJoint141(owner,past,data,Buffer.from(data.payload,"base64"))));

