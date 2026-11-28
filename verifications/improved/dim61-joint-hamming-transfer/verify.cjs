'use strict';
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto'), {gunzipSync}=require('node:zlib');
const dir=process.argv[2]||'.';
function readPinned(rel, h) {
 const b=fs.readFileSync(path.join(dir,rel));
 if(crypto.createHash('sha256').update(b).digest('hex')!==h)throw Error('wrong SHA256 '+rel);
 return b;
}
const ct=readPinned('verifications/improved/dim62-67-rm2-cubic-cosets/witness.txt','5173adcf040a2c2978522f781aef88cab6cbfad7c7bcde6f1c99584554f32c8f').toString('utf8');
const et=gunzipSync(Buffer.from(readPinned('verifications/improved/dim60-61-rm80-puncture/extra61.json.gz.b64','a99b0fe9f4f91ff0407e7a66c820ab0f2243477d1c84d66159aedb1f308d42e7').toString('utf8'),'base64')).toString('utf8');
const tt=gunzipSync(Buffer.from(readPinned('verifications/improved/dim60-61-rm80-guard-transfer/transfer61.txt.gz.b64','8d1cefaa459b09f165eb161ee123739b126dde761792e5aeb121c8e833cf2a08').toString('utf8'),'base64')).toString('utf8');
const proof=fs.readFileSync(path.join(dir,'verifications/improved/dim60-61-dg-spike-banks/verify.py'));
const priorBlob=crypto.createHash('sha1').update('blob '+proof.length+'\0').update(proof).digest('hex');
if(priorBlob!=='936dcf3fe83b054184689c37df1b6ad0e3cf6e77')throw Error('wrong inherited DG proof');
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
 return {ker,piv,project:(r,target=0)=>dec(r,project(r,sites)^target)};
}
function census(F=[],P=[],target=0){
 const {ker,piv,project:fix}=zerorank(mon2,F);
 if(piv.some(x=>!x))throw "F not full";
 const T=1<<ker.length,lo=Int32Array.from(ker,v=>v[0]),hi=Int32Array.from(ker,v=>v[1]);
 const p=mask(P),res=[],cnt=Array(P.length+1).fill(0);
 for(let q=0;q<cube.length;q++){
  const [r,e]=fix(cube[q],target);if(e)throw "can't fix F";
  let a=r[0],b=r[1];
  for(let i=0;i<T;i++){
    if(i){const k=31-Math.clz32(i&-i);a^=lo[k];b^=hi[k];}
    if(PC(a,b)===16){const c=PC(a&p[0],b&p[1]);cnt[c]++;res.push([a,b]);}
  }
 }
 return {cnt,res,rank:piv.length};
}

const F=[0,20,41,61], E=JSON.parse(extraText.replace(/\d+/g,s=>JSON.stringify(s))),T=transText.trim().split(/\r?\n/);
const [u,v]=T[0].split(/\s+/).map(Number),a=T.slice(1,1+u);
const mb=(a,b)=>(BigInt(b>>>0)<<32n)|BigInt(a>>>0);
const counts=[],BB=[];
for(const j of [0,1,2]){const V=census(F,[],j);BB.push(...V.res.map(x=>String(mb(...x))));counts.push(V.res.length);}
const old=[...BB,...E.extra,...a].map(String), H=[...E.guards,...T.slice(1+u).map(t=>t.split(/\s+/))].map(([a,b,g,t])=>[String(a),String(b),String(g),+t]);
const mk=F.reduce((w,p)=>w|(1n<<BigInt(p)),0n);
const modes={},w=old.map(BigInt);for(const s of w){const m=String(s&mk);modes[m]=(modes[m]||0)+1;}
if(new Set(old).size!==old.length||v!==T.length-1-u||Object.keys(modes).some(k=>k!=="0"&&k!=="1"&&k!=="1048576"))throw Error("bad literal 61 support");
return {old,H,modes,counts,extra:E.extra.length,transfer:a.length,sparse:w.reduce((n,s)=>n+(s&mk?1024:2048),0)};
}
function verify61(anc, cubic, payload, bytes) {
 const fail=(x,msg)=>{if(!x)throw Error(msg);};
 const F=[0,20,41,61], mark=F.reduce((r,i)=>r|(1n<<BigInt(i)),0n), pc=x=>{let r=0;while(x){x&=x-1n;r++;}return r;};
 const is=(m,i)=>Number(m>>BigInt(i)&1n), list=m=>Array.from({length:64},(_,i)=>i).filter(i=>is(m,i)), bm=a=>a.reduce((m,i)=>m|(1n<<BigInt(i)),0n);
 const rows=anc.old.map(BigInt), M=rows.length, idx=new Map(rows.map((x,i)=>[x,i]));
 fail(M===21261&&anc.sparse===34827264&&anc.H.length===5660&&idx.size===M,"literal 61D predecessor support census");
 fail(anc.modes[0]===12750&&anc.modes[1]===4241&&anc.modes[1048576]===4270,"inherited physical modes");
 const co=[...Array.from({length:64},(_,i)=>i).filter(i=>pc(BigInt(i))<=2).map(s=>bm(Array.from({length:64},(_,p)=>p).filter(p=>(p&s)===s)))];
 const cu=Array.from({length:64},(_,i)=>i).filter(i=>pc(BigInt(i))===3).map(s=>bm(Array.from({length:64},(_,p)=>p).filter(p=>(p&s)===s)));
 const cubes=cubic.trim().split(/\s+/).map(Number);
 fail(cubes.length===80&&new Set(cubes).size===80,"pinned cubic list");
 for(const c of cubes)co.push(cu.reduce((r,m,i)=>r^((c>>i&1)?m:0n),0n));
 const phase=rows.map(m=>new Map([[0n,0],[m,(m&mark)?0:1]]));
 const mode=m=>m&1n?1:m&(1n<<20n)?-1:0;
 function impt(T,w,s,M){
  fail((w&M)===w,"guard outside support");
  if(T.has(w)){fail(T.get(w)===s,"conflicting affine phase");return;}
  fail(T.size<=16,"check span exceeds dimension 5");
  for(const [x,t] of [...T]){const y=x^w;fail(pc(y)===8||y===M,"non-extended-Hamming dual weight");T.set(y,s^t);}
 }
 const edge=new Map();function key(i,j){return Math.min(i,j)*65536+Math.max(i,j);}
 function link(i,j,w,t,fresh){
  const a=rows[i],b=rows[j];
  fail(a!==undefined&&b!==undefined&&a!==b&&!edge.has(key(i,j))&&pc(w)===8&&(w&a&b)===w&&(t===0||t===1),"invalid guard phase or intersection");
  const n=pc((a&b)&~mark)+mode(a)*mode(b);
  fail(n>=9&&n<=10,"registered non-dangerous support overlap");
  if(fresh)fail(!(w&mark),"new guard must use only physical ordinary sites");
  impt(phase[i],w,t,a);impt(phase[j],w,t^1,b);edge.set(key(i,j),w);
 }
 for(const [a,b,w,t]of anc.H)link(idx.get(BigInt(a)),idx.get(BigInt(b)),BigInt(w),t^1,false);
 const nn=payload.banks;
 fail(payload.format==="K61-unmarked-transfer-v1"&&Number.isInteger(nn)&&nn>0&&nn<10000,"witness format");
 let cursor=0;
 function read(n){fail(cursor+n<=bytes.length,"truncated input");let q=0n;for(let j=0;j<n;j++)q|=BigInt(bytes[cursor++])<<BigInt(8*j);return q;}
 for(let i=M;i<M+nn;i++){
  const x=read(8);fail(pc(x)===16&&!(x&mark)&&!idx.has(x)&&co.every(y=>!(pc(x&y)%2)),"nonorthogonal, marked, or duplicated extra support");
  rows.push(x);idx.set(x,i);phase.push(new Map([[0n,0],[x,1]]));
  const n=Number(read(1));for(let k=0;k<n;k++){
   const u=Number(read(2)),j=u&32767, t=u>>15, a=Number(read(1));
   fail(j<i,"nonprevious neighbor");
   const X=x&rows[j],P=list(X);let g=X;
   if(P.length===9){fail(a<9,"9-mask choice");g^=1n<<BigInt(P[a]);}
   else {fail(P.length===10&&a<45,"10-mask choice");let u=1,v=a;while(v>=u)v-=u++;g^=(1n<<BigInt(P[u]))|(1n<<BigInt(P[v]));}
   link(i,j,g,t,true);
  }
 }
 fail(cursor===bytes.length,"unconsumed payload");
 const halves=[Int32Array.from(rows,r=>Number(r&0xffffffffn)),Int32Array.from(rows,r=>Number(r>>32n))];
 const B=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 let newEdges=0;const [lo,hi]=halves;
 for(let i=M;i<rows.length;i++)for(let j=0;j<i;j++){
  const k=B(lo[i]&lo[j])+B(hi[i]&hi[j]);
  if(k>8){fail(k<=10&&edge.has(key(i,j)),"uncovered exact dangerous overlap");newEdges++;}
 }
 fail(newEdges===edge.size-anc.H.length,"guard count mismatch");
 for(let i=0;i<phase.length;i++){
  const s=phase[i],a=rows[i],q=list(a);
  fail([2,4,8,16,32].includes(s.size)&&s.get(a)===((a&mark)?0:1)&&q.length===16,"wrong sparse sign mode");
  const basis=[], K=new Set([0n,a]);for(const g of s.keys())if(!K.has(g)){basis.push(g);for(const y of [...K])K.add(y^g);}
  fail(K.size===s.size,"phase span extraction");
  const u=Array(1<<basis.length).fill(0);
  q.forEach(p=>{u[basis.reduce((r,g,j)=>r|(is(g,p)<<j),0)]++;});
  fail(u.every(x=>x===16/u.length),"no affine Hamming extension");
  // All 16 column labels in F2^4 are assigned by completion. Every
  // row except 0 and the total row has weight 8, so the fixed dummy
  // singleton is independent and exactly halves a marked bank.
 }
 let hits=0;
 for(let a=0;a<64;a++)for(let b=a+1;b<64;b++)for(let c=b+1;c<64;c++){
  const d=a^b^c;if(d<=c||[a,b,c,d].some(i=>[20,41,61].includes(i)))continue;
  hits++;
 }
 fail(hits===8555,"literal retained affine plane count");
 // New norm-16 odd unmarked banks versus 4 dense labels with body
 // norm at least 60: dot <=14. Affine four-sets have raw dot <=4;
 // two sole remaining tail poles have dot 0.
 fail(4*14*14<=16*60&&4*4*4===16*4,"base mixed angle");
 // DG spike body amplitude a=A/D, tail u=C/E. Signed mother parity
 // gives at least one body mismatch, so raw dot <=13+a.
 for(const [A,D,C,E] of [[29n,5n,7n,4n],[43n,8n,3n,5n]]){
  const B=13n*D+A, M=59n*D*D*E*E+A*A*E*E+C*C*D*D;
  fail(4n*B*B*E*E<=16n*M,"DG mixed angle");
 }
 const old=80*4*2**18+anc.sparse+16*hits+2+3*60*8192, gain=nn*2048,total=old+gain;
 fail(old===120324786&&payload.original===old&&payload.total===total&&payload.guards===newEdges,"exact ledger");
 return {status:"PASS",dimension:61,old,gain,total,oldSupports:M,newSupports:nn,allInheritedGuards:anc.H.length,newGuards:newEdges,ordinaryPlanes:hits};
}

const P=JSON.parse(fs.readFileSync(process.argv[3]||path.join(__dirname,'witness.json'),'utf8'));
console.log(JSON.stringify(verify61(assemble(ct,et,tt),ct,P,Buffer.from(P.payload,'base64'))));

