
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
const jfile=process.argv[3]??new URL("./witness.json",import.meta.url);
const newData=JSON.parse(readFileSync(jfile,"utf8"));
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
const old=checks.map((b,i)=>bank(oldMasks[i],b));
const Gens=[...B2,...C].map(q=>mb(...q));
const D=[],SZ=[...FX,...PX],sg=SZ.map((_,i)=>i<4?-1:1);
for(let i=0;i<8;i++)for(let j=0;j<i;j++)if((i&3)!==(j&3)){
 const h=[0,0,0,0];h[i&3]=-2*sg[i];h[j&3]=-2*sg[j];
 D.push([h,64,(1<<i)|(1<<j)]);
}
for(let j=0;j<8;j++){
 const h=[0,0,0,0];h[j&3]=-sg[j];D.push([h,57,1<<j]);
}
D.push([[1,0,0,0],57,0]);
const used=new Set(),d16=4*16,H40=gm(FX);let inc=0,paid=0;
for(const item of newData.banks){
 const M=BigInt(item.mask);
 goal("canonical new mask",pf(M)===16&&!(M&H40)&&!index.has(M)&&!used.has(M));
 for(const z of used)goal("new-new independent supports",pf(z&M)<=8);
 used.add(M);
 goal("marked-source parity",Gens.every(r=>!(pf(r&M)%2)));
 const J=PX.map((x,i)=>i).filter(i=>M>>BigInt(PX[i])&1n),c=J.length;
 goal("mark count",c===item.markCount);
 const G=new Map(item.guards.map(([o,g,t])=>[BigInt(o),[BigInt(g),t]])),R=[[M,1]];
 goal("no duplicated old guard owner",G.size===item.guards.length);
 let qq=0;
 for(const w of oldMasks){
  const o=w&M,k=pf(o);
  if(k<=8){goal("unneeded guard",!G.has(w));continue;}
  goal("every dangerous old overlap guarded",k<=10&&G.has(w));
  const [g,t]=G.get(w);
  goal("literal old/new opposite phase",pf(g)===8&&(g&o)===g&&old[index.get(w)].get(g)===(t^1));
  R.push([g,t]);
  qq++;
 }
 goal("no fictitious guard",qq===G.size);
 const H=bank(M,R);
 if(c===3){const t=gm(J.map(i=>PX[i]));goal("independence of fixed marked signs",[...H].every(([g])=>g===0n||(g&t)!==g));}
 for(const [h,n,label] of D){
  let q=16-c+J.reduce((s,k)=>s+(c===3?h[k]:Math.abs(h[k])),0);
  if(4*q*q>16*n){
   goal("mixed parity mismatch is weighted properly",J.every(k=>c===3?!((label>>(4+k))&1):h[k]*((label>>(4+k))&1?-1:1)>=1));
   q-=2;
  }
  goal("all old dense tags",q<=0||4*q*q<=16*n);
 }
 inc+=c===3?256:2048;paid+=qq;
}
const oldTotal=82821160,total=oldTotal+inc;
goal("ledger",newData.original===oldTotal&&newData.gain===inc&&newData.total===total);
console.log(JSON.stringify({status:"PASS",dimension:60,oldTotal,inc,total,newBanks:used.size,guardedCrossPairs:paid}));
